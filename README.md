# Seqodin

Seqodin is a small [Odin](https://odin-lang.org/) library for reading and writing FASTA and FASTQ sequence files.

The API for this is almost similar to the Odin core library: "core:encoding/csv" buffered reader/writer APIs.

## Examples

```odin
iterate_genome_from_stream :: proc(filename: string) {
    r: fastq.Fastq_Reader
    r.reuse_buffer = true // without this you have to call fastq_record_destroy(record)
    defer fastq.reader_destroy(&r)

    genome_reads_data_handle, genome_err := os.open(filename)
    defer os.close(genome_reads_data_handle)

    if genome_err == nil {
		fastq.reader_init(&r, os.to_stream(genome_reads_data_handle))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in fastq.iterator_next(&r) {
		//	record is a type of the struct fastq.Fastq_Record{
		//		header: 	[]byte
		//		sequence: []byte
		//		quality: 	[]byte
		//	}
		// 
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fastq.iterator_last_error(r); err != nil && !fastq.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}
```
For a full example, see [fasta/example](fasta/example/fasta_example.odin), and [fastq/example](fastq/example/fastq_example.odin).

## TODOs
  - [ ] add unit tests for both FASTA and FASTQ packages
  - [ ] zipped file support?
  - [ ] add better readme
  - [ ] add doc comments to all functions.  The code is self documenting?
  - [ ] benchmarking against [kseq.h](https://github.com/lh3/seqtk/blob/master/kseq.h) and other tools.
  - [ ] try parsing the human genome?
