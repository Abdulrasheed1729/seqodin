package fastq

import "core:io"


Fastq_Writer :: struct {
    w: io.Writer,
}


writer_init :: proc(writer: ^Fastq_Writer, w: io.Writer) {
    writer.w = w
}

write :: proc(w: ^Fastq_Writer, record: Fastq_Record) -> io.Error {
    if len(record.sequence) == 0 {
        return .Empty
    }
    if len(record.quality) != len(record.sequence) {
        return .Invalid_Write
    }

    io.write_byte(w.w, '@') or_return
    io.write_slice(w.w, record.header) or_return
    io.write_string(w.w, "\n") or_return
    io.write_slice(w.w, record.sequence) or_return
    io.write_string(w.w, "\n+\n") or_return
    io.write_slice(w.w, record.quality) or_return
    return io.write_byte(w.w, '\n')
}

write_all :: proc(w: ^Fastq_Writer, records: []Fastq_Record) -> io.Error {
    for record in records {
        write(w, record) or_return
    }
    return writer_flush(w)
}

writer_flush :: proc(w: ^Fastq_Writer) -> io.Error {
    err := io.flush(auto_cast w.w)
    return nil if err == .Unsupported else err
}
