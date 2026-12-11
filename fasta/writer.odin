package fasta

import "core:io"

Fasta_Writer :: struct {
    w: io.Writer,
}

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
