package seqodin

import "core:fmt"
import "core:io"
import "core:bufio"
import "core:strings"
import "core:os"
import "core:bytes"
import "core:mem"
import "core:slice"

/////////////////////////////  NOTE //////////////////////////////////
/*
    According to the NCBI specs, a FASTA file looks like the following:

    // An identifier alwayas starts with ">"
    >P01013 GENE X PROTEIN (OVALBUMIN-RELATED)

    // Followed by the sequence
    QIKDLLVSSSTDLDTTLVLVNAIYFKGMWKTAFNAEDTREMPFHVTKQESKPVQMMCMNNSFNVATLPAE
    KMKILELPFASGDLSMLVLLPDEVSDLERIEKTINFEKLTEWTNPNTMEKRRVKVYLPQMKIEEKYNLTS
    VLMALGMTDLFIPSANLTGISSAESLKISQAVHGAFMELSEDGIEMAGSTGVIEDIKHSPESEQFRADHP
    FLFLIKHNPTNTIVYFGRYWSP

    NB: A FASTA file may contain more that one sequence, blank lines are not allowed
        in between sequences.
*/
///////////////////////////// END OF NOTE ////////////////////////////


//////////////////////////// STRUCTS ////////////////////////////////

Fasta_Writer :: struct {
    w: io.Writer,
}

// Data structure representing a single genome sequence input in a FASTA file.
Fasta_Record :: struct {
    header:     []byte,
    sequence:   []byte,
}

// A data structure used for reading genome sequences form a FASTA file.
Fasta_Reader :: struct {
    r:                      bufio.Reader,
    line_count:             int, // TODO(abdulrasheed): is this necessary?

    raw_buffer:             [dynamic]byte,
    sequence_buffer:        [dynamic]byte,
    header_buffer:          [dynamic]byte,

    reuse_buffer:           bool,

    sr:                     strings.Reader,

    // Set and used by the iterator. Query using `iterator_last_error`
	last_iterator_error: Error,
}

Fasta_Reader_Error_Kind :: enum {
    // Empty_File,
    Invalid_Header,
    No_Sequence,
    Blank_Line, // TODO(abdulrasheed): some real life fasta files do have blanklines?
}

@(rodata)
fasta_reader_error_kind_string := [Fasta_Reader_Error_Kind]string{
    // .Empty_File = "empty fasta file",
    .Invalid_Header = "header string not prefixed with '>'",
    .No_Sequence = "header with no sequence",
    .Blank_Line = "blank lines are not allowed in the middle of FASTA input",
}

Fasta_Reader_Error :: struct {
    kind:           Fasta_Reader_Error_Kind,
    line:           int,
}

Error :: union {
    Fasta_Reader_Error,
    io.Error,
    mem.Allocator_Error,
}

DEFAULT_HEADER_BUFFER_CAPACITY :: 256           // 256 B
DEFAULT_SEQUENCE_BUFFER_CAPACITY :: 1 << 16     // 64 KiB

//////////////////////////// END OF STRUCTS ////////////////////////////////


/////////////////////////// READER PROCEDURES //////////////////////////////

fasta_writer_init ::  proc(writer: ^Fasta_Writer, w: io.Writer) {
    writer.w = w
}

fasta_write :: proc(w: ^Fasta_Writer, record: Fasta_Record) -> io.Error {
    if _is_fasta_records_equal(record, {}) {
        return .Empty
    }

    io.write_byte(w.w, '>') or_return

    io.write_slice(w.w, record.header) or_return

    io.write_byte(w.w, '\n') or_return

    io.write_slice(w.w, record.sequence) or_return

    return io.write_byte(w.w, '\n')

}

fasta_write_all :: proc(w: ^Fasta_Writer, records: []Fasta_Record) -> io.Error {
    for record in records {
        fasta_write(w, record) or_return
    }

    return fasta_writer_flush(w)
}

fasta_writer_flush :: proc(w: ^Fasta_Writer) -> io.Error {
    err := io.flush(auto_cast w.w)
    return nil if err == .Unsupported else err
}


fasta_reader_init :: proc(reader: ^Fasta_Reader, r: io.Reader, buffer_allocator := context.allocator) {
    reader.raw_buffer.allocator = buffer_allocator
    reader.sequence_buffer.allocator = buffer_allocator
    reader.header_buffer.allocator = buffer_allocator

    reserve(&reader.sequence_buffer, DEFAULT_SEQUENCE_BUFFER_CAPACITY)
    reserve(&reader.header_buffer, DEFAULT_HEADER_BUFFER_CAPACITY)
    bufio.reader_init(&reader.r, r, allocator = buffer_allocator)
}

fasta_reader_init_with_string :: proc(reader: ^Fasta_Reader, s: string, buffer_allocator := context.allocator) {
	strings.reader_init(&reader.sr, s)
	r, _ := io.to_reader(strings.reader_to_stream(&reader.sr))
	fasta_reader_init(reader, r, buffer_allocator)
}

// destroys a Fasta_Reader
fasta_reader_destroy :: proc(r: ^Fasta_Reader) {
	delete(r.raw_buffer)
	delete(r.sequence_buffer)
	delete(r.header_buffer)
	bufio.reader_destroy(&r.r)
    r^ = {}
}

iterator_next :: proc(r: ^Fasta_Reader) -> (record: Fasta_Record, err: Error, more: bool) {
    record, r.last_iterator_error = read(r)
    return record, r.last_iterator_error, r.last_iterator_error == nil
}

iterator_last_error :: proc(r: Fasta_Reader) -> (err: Error) {
    return r.last_iterator_error
}

// Reads every remaining record. Records are always owned, regardless of
// reuse_buffer. On error, the records read so far are still returned;
// free the result with fasta_records_destroy either way.
@(require_results)
read_all :: proc(r: ^Fasta_Reader, allocator := context.allocator) -> (records: []Fasta_Record, err: Error) {
	saved := r.reuse_buffer
	r.reuse_buffer = false
	defer r.reuse_buffer = saved

	list := make([dynamic]Fasta_Record, allocator)
	for {
		record, rerr := _read_fasta_record(r, allocator)
		if is_io_error(rerr, .EOF) { break }
		if rerr != nil {
			err = rerr
			break
		}
		if _, aerr := append(&list, record); aerr != nil {
			fasta_record_destroy(record, allocator)
			err = aerr
			break
		}
	}
	return list[:], err
}


fasta_record_destroy :: proc(rec: Fasta_Record, allocator := context.allocator) {
	delete(rec.header, allocator)
	delete(rec.sequence, allocator)
}

fasta_records_destroy :: proc(records: []Fasta_Record, allocator := context.allocator) {
	for rec in records {
		fasta_record_destroy(rec, allocator)
	}
	delete(records, allocator)
}

// Returned slices alias the reader's buffers and are valid until the next call.
@(require_results)
read :: proc(r: ^Fasta_Reader, allocator := context.allocator) -> (record: Fasta_Record, err: Error) {
    return _read_fasta_record(r, allocator)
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

@(private)
_is_fasta_records_equal ::proc(a, b: Fasta_Record) -> bool {
    return bytes.equal(a.header, b.header) && bytes.equal(a.sequence, b.sequence)
}

// Returned slices alias the reader's buffers and are valid until the next call.
@(private, require_results)
_read_fasta_record :: proc(r: ^Fasta_Reader, allocator := context.allocator) -> (Fasta_Record, Error) {

    @(require_results)
    read_line :: proc(r: ^Fasta_Reader) -> (line: []byte, err: io.Error) {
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

	line: []byte
	err:  io.Error
	for {
		line, err = read_line(r)
		if err != nil { return {}, err }
		if len(line) > 0 { break }
	}
	if line[0] != '>' {
		return {}, Fasta_Reader_Error{kind = .Invalid_Header, line = r.line_count}
	}
	append(&r.header_buffer, ..line[1:])
	header_line := r.line_count

	blank_at := 0
	for {
		next, peek_err := bufio.reader_peek(&r.r, 1)

		if peek_err == .EOF { break }

		if peek_err != nil  { return {}, peek_err }

		if next[0] == '>'   { break }

		line, err = read_line(r)
		if err != nil && err != .EOF { return {}, err }

		if len(line) == 0 {
			if blank_at == 0 { blank_at = r.line_count }
			if err == .EOF { break }
			continue
		}

		if blank_at != 0 {
			return {}, Fasta_Reader_Error{kind = .Blank_Line, line = blank_at}
		}

		append(&r.sequence_buffer, ..line)

		if err == .EOF { break }
	}

	if len(r.sequence_buffer) == 0 {
		return {}, Fasta_Reader_Error{kind = .No_Sequence, line = header_line}
	}

	if r.reuse_buffer {
	   return Fasta_Record{header = r.header_buffer[:], sequence = r.sequence_buffer[:]}, nil
	}

	header, h_err := slice.clone(r.header_buffer[:], allocator)
	if h_err != nil { return {}, h_err }

	sequence, s_err := slice.clone(r.sequence_buffer[:], allocator)
	if s_err != nil {
		delete(header, allocator)
		return {}, s_err
	}

	return Fasta_Record{header = header, sequence = sequence}, nil
}

/////////////////////////// PROCEDURES END //////////////////////////////



////////////////////////// USAGE EXAMPLES /////////////////////////////

iterate_genome_from_string :: proc(filename: string) {
    r: Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta_reader_destroy(&r)

    genome_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_data)

    if genome_err == nil {
		fasta_reader_init_with_string(&r, string(genome_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in iterator_next(&r) {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := iterator_last_error(r); err != nil && !is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

iterate_genome_from_stream :: proc(filename: string) {
    r: Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta_reader_destroy(&r)

    genome_data_handle, genome_err := os.open(filename)
    defer os.close(genome_data_handle)

    if genome_err == nil {
		fasta_reader_init(&r, os.to_stream(genome_data_handle))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in iterator_next(&r) {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := iterator_last_error(r); err != nil && !is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

read_genome_from_string :: proc(filename: string) {
    r: Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta_reader_destroy(&r)

    genome_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_data)

    if genome_err == nil {
		fasta_reader_init_with_string(&r, string(genome_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	records, err := read_all(&r)
	for record in records {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	fasta_records_destroy(records)
}


DENGUE_FASTA_FILE :: "data/dengue_ref_sequences.fasta"
MULTI_RECORD_FASTA_FILE :: "data/sample_multi_record.fa"

main :: proc() {

    when ODIN_DEBUG {
        track: mem.Tracking_Allocator
    	mem.tracking_allocator_init(&track, context.allocator)
    	context.allocator = mem.tracking_allocator(&track)

    	defer {
    		for _, entry in track.allocation_map {
    			fmt.eprintf("%v leaked %v bytes\n", entry.location, entry.size)
    		}

    		for entry in track.bad_free_array {
    			fmt.eprintf("%v bad free\n", entry.location)
    		}

    		mem.tracking_allocator_destroy(&track)
    	}
	}

    // Dengue virus examples
    {
        iterate_genome_from_string(DENGUE_FASTA_FILE)
        iterate_genome_from_stream(DENGUE_FASTA_FILE)
        read_genome_from_string(DENGUE_FASTA_FILE)
    }

    {
        iterate_genome_from_string(MULTI_RECORD_FASTA_FILE)
        iterate_genome_from_stream(MULTI_RECORD_FASTA_FILE)
        read_genome_from_string(MULTI_RECORD_FASTA_FILE)
    }

}