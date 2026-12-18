package fasta

import "core:io"
import "core:bufio"
import "core:strings"
import "core:bytes"
import "core:mem"
import "core:slice"
import "core:compress/gzip"
import "vendor:zlib"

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

Gz_Stream :: struct {
	file: zlib.gzFile,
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

    gz:              		Gz_Stream,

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
reader_error_kind_string := [Fasta_Reader_Error_Kind]string{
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

reader_init :: proc(reader: ^Fasta_Reader, r: io.Reader, buffer_allocator := context.allocator) {
    reader.raw_buffer.allocator = buffer_allocator
    reader.sequence_buffer.allocator = buffer_allocator
    reader.header_buffer.allocator = buffer_allocator

    reserve(&reader.sequence_buffer, DEFAULT_SEQUENCE_BUFFER_CAPACITY)
    reserve(&reader.header_buffer, DEFAULT_HEADER_BUFFER_CAPACITY)
    bufio.reader_init(&reader.r, r, allocator = buffer_allocator)
}

reader_init_with_string :: proc(reader: ^Fasta_Reader, s: string, buffer_allocator := context.allocator) {
	strings.reader_init(&reader.sr, s)
	r, _ := io.to_reader(strings.reader_to_stream(&reader.sr))
	reader_init(reader, r, buffer_allocator)
}

reader_init_with_gz_file :: proc(reader: ^Fasta_Reader, file: zlib.gzFile, buffer_allocator := context.allocator) {
	reader.gz = {file}
	stream := io.Stream{procedure = _gz_stream_proc, data = &reader.gz}
	r, _ := io.to_reader(stream)
	reader_init(reader, r, buffer_allocator)
}

// opens `path` (gzip-compressed or plain FASTA) and owns the file handle.
@(require_results)
reader_init_with_gz :: proc(reader: ^Fasta_Reader, path: string, buffer_allocator := context.allocator) -> (ok: bool) {
	cpath := strings.clone_to_cstring(path, context.temp_allocator)
	file := zlib.gzopen64(cpath, "rb")
	if file == nil { return false }
	zlib.gzbuffer(file, 128 * 1024)
	reader_init_with_gz_file(reader, file, buffer_allocator = buffer_allocator)
	return true
}

// destroys a Fasta_Reader
reader_destroy :: proc(r: ^Fasta_Reader) {
	delete(r.raw_buffer)
	delete(r.sequence_buffer)
	delete(r.header_buffer)
	bufio.reader_destroy(&r.r)
	if r.gz.file != nil {
		zlib.gzclose(r.gz.file)
	}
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


// Returned slices alias the reader's buffers and are valid until the next call.
@(private, require_results)
_read_fasta_record :: proc(r: ^Fasta_Reader, allocator := context.allocator) -> (Fasta_Record, Error) {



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
