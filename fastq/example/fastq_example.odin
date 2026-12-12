package fastq_example

import "core:fmt"
import "core:os"
import "core:mem"

import fastq ".."



////////////////////////// USAGE EXAMPLES /////////////////////////////

iterate_genome_from_string :: proc(filename: string) {
    r: fastq.Fastq_Reader
    r.reuse_buffer = true // without this you have to call fastq_record_destroy(record)
    defer fastq.reader_destroy(&r)

    genome_reads_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_reads_data)

    if genome_err == nil {
		fastq.reader_init_with_string(&r, string(genome_reads_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in fastq.iterator_next(&r) {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fastq.iterator_last_error(r); err != nil && !fastq.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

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
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fastq.iterator_last_error(r); err != nil && !fastq.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

read_genome_from_string :: proc(filename: string) {
    r: fastq.Fastq_Reader
    r.reuse_buffer = true // without this you have to call fastq_record_destroy(record)
    defer fastq.reader_destroy(&r)

    genome_reads_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_reads_data)

    if genome_err == nil {
		fastq.reader_init_with_string(&r, string(genome_reads_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	records, err := fastq.read_all(&r)
	for record in records {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	fastq.fastq_records_destroy(records)
}


FASTQ_FILE :: "../../data/left.fq"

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


    iterate_genome_from_string(FASTQ_FILE)
    iterate_genome_from_stream(FASTQ_FILE)
    read_genome_from_string(FASTQ_FILE)

}
