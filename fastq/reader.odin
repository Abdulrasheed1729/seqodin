package fastq

import "core:bufio"
import "core:bytes"
import "core:io"
import "core:slice"
import "core:mem"
import "core:strings"

/////////////////////////////  NOTE //////////////////////////////////
/*
    A FASTQ record has four parts:

    // header, always starts with '@'
    @read1 optional comment

    // sequence (may wrap over several lines)
    GATTTGGGGTTCAAAGCAGTATCGATC

    // separator, optionally followed by the header again
    +

    // quality, same length as the sequence
    !''*((((***+))%%%++)(%%%%).

    NB: '@' is a valid quality character (Phred 31), so a quality line can
        start with '@'. The end of a record is therefore found by reading
        quality until it is as long as the sequence, not by peeking for '@'.

    TODOs:
        - [ ] unit tests for both FASTA and FASTQ packages
        - [ ] zipped file support?
        - [ ] add better readme
        - [ ] add doc comments to all functions.  The code is self documenting?
*/
///////////////////////////// END OF NOTE ////////////////////////////


//////////////////////////// STRUCTS ////////////////////////////////

// A single read from a FASTQ file.
Fastq_Record :: struct {
    header:     []byte,
    sequence:   []byte,
    quality:    []byte,
}

// A data structure used for reading reads from a FASTQ file.
Fastq_Reader :: struct {
    r:                      bufio.Reader,
    line_count:             int,

    raw_buffer:             [dynamic]byte,
    header_buffer:          [dynamic]byte,
    sequence_buffer:        [dynamic]byte,
    quality_buffer:         [dynamic]byte,

    reuse_buffer:           bool,

    sr:                     strings.Reader,

    // Set and used by the iterator. Query using fastq_iterator_last_error
    last_iterator_error:    Error,
}

Fastq_Reader_Error_Kind :: enum {
    Invalid_Header,
    No_Sequence,
    Blank_Line,
    Missing_Separator,
    Truncated_Quality,
    Quality_Length_Mismatch,
}

@(rodata)
reader_error_kind_string := [Fastq_Reader_Error_Kind]string{
    .Invalid_Header          = "header string not prefixed with '@'",
    .No_Sequence             = "header with no sequence",
    .Blank_Line              = "blank lines are not allowed inside a FASTQ record",
    .Missing_Separator       = "record missing '+' separator line",
    .Truncated_Quality       = "quality string shorter than sequence",
    .Quality_Length_Mismatch = "quality string longer than sequence",
}

Fastq_Reader_Error :: struct {
    kind:           Fastq_Reader_Error_Kind,
    line:           int,
}

Error :: union {
    Fastq_Reader_Error,
    io.Error,
    mem.Allocator_Error,
}


DEFAULT_HEADER_BUFFER_CAPACITY :: 256           // 256 B
DEFAULT_SEQUENCE_BUFFER_CAPACITY :: 1 << 16     // 64 KiB

//////////////////////////// END OF STRUCTS ////////////////////////////////


/////////////////////////// READER PROCEDURES //////////////////////////////

reader_init :: proc(reader: ^Fastq_Reader, r: io.Reader, buffer_allocator := context.allocator) {
    reader.raw_buffer.allocator      = buffer_allocator
    reader.header_buffer.allocator   = buffer_allocator
    reader.sequence_buffer.allocator = buffer_allocator
    reader.quality_buffer.allocator  = buffer_allocator

    reserve(&reader.header_buffer,   DEFAULT_HEADER_BUFFER_CAPACITY)
    reserve(&reader.sequence_buffer, DEFAULT_SEQUENCE_BUFFER_CAPACITY)
    reserve(&reader.quality_buffer,  DEFAULT_SEQUENCE_BUFFER_CAPACITY)
    bufio.reader_init(&reader.r, r, allocator = buffer_allocator)
}

reader_init_with_string :: proc(reader: ^Fastq_Reader, s: string, buffer_allocator := context.allocator) {
    strings.reader_init(&reader.sr, s)
    r, _ := io.to_reader(strings.reader_to_stream(&reader.sr))
    reader_init(reader, r, buffer_allocator)
}

// destroys a Fastq_Reader
reader_destroy :: proc(r: ^Fastq_Reader) {
    delete(r.raw_buffer)
    delete(r.header_buffer)
    delete(r.sequence_buffer)
    delete(r.quality_buffer)
    bufio.reader_destroy(&r.r)
    r^ = {}
}

iterator_next :: proc(r: ^Fastq_Reader, allocator := context.allocator) -> (record: Fastq_Record, err: Error, more: bool) {
    record, r.last_iterator_error = read(r, allocator)
    return record, r.last_iterator_error, r.last_iterator_error == nil
}

iterator_last_error :: proc(r: Fastq_Reader) -> (err: Error) {
    return r.last_iterator_error
}

@(require_results)
read :: proc(r: ^Fastq_Reader, allocator := context.allocator) -> (record: Fastq_Record, err: Error) {
    return _read_fastq_record(r, allocator)
}

// Reads every remaining record. Records are always owned, regardless of
// reuse_buffer. On error, the records read so far are still returned;
// free the result with fastq_records_destroy either way.
@(require_results)
read_all :: proc(r: ^Fastq_Reader, allocator := context.allocator) -> (records: []Fastq_Record, err: Error) {
    saved := r.reuse_buffer
    r.reuse_buffer = false
    defer r.reuse_buffer = saved

    list := make([dynamic]Fastq_Record, allocator)
    for {
        record, rerr := _read_fastq_record(r, allocator)
        if is_io_error(rerr, .EOF) { break }
        if rerr != nil {
            err = rerr
            break
        }
        if _, aerr := append(&list, record); aerr != nil {
            fastq_record_destroy(record, allocator)
            err = aerr
            break
        }
    }
    return list[:], err
}

fastq_record_destroy :: proc(rec: Fastq_Record, allocator := context.allocator) {
    delete(rec.header, allocator)
    delete(rec.sequence, allocator)
    delete(rec.quality, allocator)
}

fastq_records_destroy :: proc(records: []Fastq_Record, allocator := context.allocator) {
    for rec in records {
        fastq_record_destroy(rec, allocator)
    }
    delete(records, allocator)
}


// is_io_error checks whether an Error is a specific io.Error kind
@(require_results)
is_io_error :: proc(err: Error, io_err: io.Error) -> bool {
	if v, ok := err.(io.Error); ok {
		return v == io_err
	}
	return false
}


///////////////////// PRIVATE PROCEDURES ///////////////////////

@(private, require_results)
_read_fastq_record :: proc(r: ^Fastq_Reader, allocator := context.allocator) -> (Fastq_Record, Error) {

    @(require_results)
    read_line :: proc(r: ^Fastq_Reader) -> (line: []byte, err: io.Error) {
        line, err = bufio.reader_read_slice(&r.r, '\n')
        if err == .Buffer_Full {
            clear(&r.raw_buffer)
            append(&r.raw_buffer, ..line)
            for err == .Buffer_Full {
                line, err = bufio.reader_read_slice(&r.r, '\n')
                append(&r.raw_buffer, ..line)
            }
            line = r.raw_buffer[:]
        }
        if len(line) > 0 && err == .EOF {
            err = nil
        }
        if err == nil {
            r.line_count += 1
        }

        return bytes.trim_space(line), err
    }

    clear(&r.header_buffer)
    clear(&r.sequence_buffer)
    clear(&r.quality_buffer)

    line: []byte
    err:  io.Error
    for {
        line, err = read_line(r)
        if err != nil { return {}, err }
        if len(line) > 0 { break }
    }
    if line[0] != '@' {
        return {}, Fastq_Reader_Error{kind = .Invalid_Header, line = r.line_count}
    }
    append(&r.header_buffer, ..line[1:])
    header_line := r.line_count

    for {
        next, peek_err := bufio.reader_peek(&r.r, 1)
        if peek_err == .EOF {
            return {}, Fastq_Reader_Error{kind = .Missing_Separator, line = header_line}
        }
        if peek_err != nil { return {}, peek_err }

        if next[0] == '+' { break }
        if next[0] == '@' {
            return {}, Fastq_Reader_Error{kind = .Missing_Separator, line = header_line}
        }

        line, err = read_line(r)
        if err != nil && err != .EOF { return {}, err }
        if len(line) == 0 {
            // TODO(abdulrasheed): still thinking of removing this, because
            // kseq.h skipperd blank lines. Anyway, let's assume our FASTQ files
            // are perfect for now.
            //
            // \__("")__/
            return {}, Fastq_Reader_Error{kind = .Blank_Line, line = r.line_count}
        }
        append(&r.sequence_buffer, ..line)
        if err == .EOF {
            return {}, Fastq_Reader_Error{kind = .Missing_Separator, line = header_line}
        }
    }

    if len(r.sequence_buffer) == 0 {
        return {}, Fastq_Reader_Error{kind = .No_Sequence, line = header_line}
    }

    // + line
    line, err = read_line(r)
    if err != nil && err != .EOF { return {}, err }

    // quality lines
    for len(r.quality_buffer) < len(r.sequence_buffer) {
        line, err = read_line(r)
        if err == .EOF {
            return {}, Fastq_Reader_Error{kind = .Truncated_Quality, line = r.line_count}
        }
        if err != nil { return {}, err }
        if len(line) == 0 {
            return {}, Fastq_Reader_Error{kind = .Truncated_Quality, line = r.line_count}
        }
        append(&r.quality_buffer, ..line)
    }
    if len(r.quality_buffer) != len(r.sequence_buffer) {
        return {}, Fastq_Reader_Error{kind = .Quality_Length_Mismatch, line = r.line_count}
    }

    if r.reuse_buffer {
        return Fastq_Record{
            header   = r.header_buffer[:],
            sequence = r.sequence_buffer[:],
            quality  = r.quality_buffer[:],
        }, nil
    }

    header, h_err := slice.clone(r.header_buffer[:], allocator)
    if h_err != nil { return {}, h_err }

    sequence, s_err := slice.clone(r.sequence_buffer[:], allocator)
    if s_err != nil {
        delete(header, allocator)
        return {}, s_err
    }

    quality, q_err := slice.clone(r.quality_buffer[:], allocator)
    if q_err != nil {
        delete(header, allocator)
        delete(sequence, allocator)
        return {}, q_err
    }

    return Fastq_Record{header = header, sequence = sequence, quality = quality}, nil
}

// Now I need to write unit tests...