package fasta

import "core:bytes"
import "core:c"
import "core:io"
import "core:bufio"
import "vendor:zlib"


@(private="package")
_is_fasta_records_equal ::proc(a, b: Fasta_Record) -> bool {
    return bytes.equal(a.header, b.header) && bytes.equal(a.sequence, b.sequence)
}

@(private="package", require_results)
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

@(private="package")
_gz_stream_proc :: proc(data: rawptr, mode: io.Stream_Mode, p: []byte, offset: i64, whence: io.Seek_From) -> (n: i64, err: io.Error) {
	gz := (^Gz_Stream)(data)
	#partial switch mode {
	case .Read:
		if len(p) == 0 { return 0, nil }
		got := zlib.gzread(gz.file, raw_data(p), c.uint(len(p)))
		if got < 0  { return 0, .Unknown }
		if got == 0 { return 0, .EOF }
		return i64(got), nil
	case .Close:
		zlib.gzclose(gz.file)
		gz.file = nil
		return 0, nil
	case .Query:
		return io.query_utility({.Read, .Close, .Query})
	}
	return 0, .Empty
}