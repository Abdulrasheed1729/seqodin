package fasta

import "core:bytes"
import "core:io"
import "core:bufio"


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