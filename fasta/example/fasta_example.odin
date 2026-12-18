package fasta_example

import "core:fmt"
import "core:os"
import "core:mem"
import "core:compress/gzip"
import "vendor:zlib"

import fasta ".."



////////////////////////// USAGE EXAMPLES /////////////////////////////

iterate_genome_from_string :: proc(filename: string) {
    r: fasta.Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta.reader_destroy(&r)

    genome_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_data)

    if genome_err == nil {
		fasta.reader_init_with_string(&r, string(genome_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in fasta.iterator_next(&r) {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fasta.iterator_last_error(r); err != nil && !fasta.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

iterate_genome_from_stream :: proc(filename: string) {
    r: fasta.Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta.reader_destroy(&r)

    genome_data_handle, genome_err := os.open(filename)
    defer os.close(genome_data_handle)

    if genome_err == nil {
		fasta.reader_init(&r, os.to_stream(genome_data_handle))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	for record in fasta.iterator_next(&r) {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fasta.iterator_last_error(r); err != nil && !fasta.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

iterate_genome_from_gz_stream :: proc(filename: string) {
    r: fasta.Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta.reader_destroy(&r)

	if !fasta.reader_init_with_gz(&r, filename) {
		fmt.eprintfln("Unable to open file: %v.", filename)
		return
	}

	for record in fasta.iterator_next(&r) {
       // fmt.printfln("Header: %s", string(record.header))
       // fmt.printfln("Sequence: %s", string(record.sequence))
	}

	if err := fasta.iterator_last_error(r); err != nil && !fasta.is_io_error(err, .EOF) {
		fmt.eprintfln("CSV error: %v", err)
	}

}

read_genome_from_string :: proc(filename: string) {
    r: fasta.Fasta_Reader
    r.reuse_buffer = true // without this you have to call fasta_record_destroy(record)
    defer fasta.reader_destroy(&r)

    genome_data, genome_err := os.read_entire_file(filename, context.allocator)
    defer delete(genome_data)

    if genome_err == nil {
		fasta.reader_init_with_string(&r, string(genome_data))
	} else {
		fmt.eprintfln("Unable to open file: %v. Error: %v", filename, genome_err)
		return
	}

	records, err := fasta.read_all(&r)
	for record in records {
	   fmt.printfln("Header: %s", string(record.header))
	   fmt.printfln("Sequence: %s", string(record.sequence))
	}

	fasta.fasta_records_destroy(records)
}


DENGUE_FASTA_FILE :: "../../data/dengue_ref_sequences.fasta"
MULTI_RECORD_FASTA_FILE :: "../../data/sample_multi_record.fa"
MALARIA_COMPRESSED_FASTA_FILE :: "../../data/malaria_unmasked.fa.bgz"
HUMAN_COMPRESSED_FASTA_FILE :: "../../data/human_hardmasked.fa.bgz"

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
    // {
    //     iterate_genome_from_string(DENGUE_FASTA_FILE)
    //     iterate_genome_from_stream(DENGUE_FASTA_FILE)
    //     read_genome_from_string(DENGUE_FASTA_FILE)
    // }

    // {
    //     iterate_genome_from_string(MULTI_RECORD_FASTA_FILE)
    //     iterate_genome_from_stream(MULTI_RECORD_FASTA_FILE)
    //     read_genome_from_string(MULTI_RECORD_FASTA_FILE)
    // }

    {
        // iterate_genome_from_gz_stream(MALARIA_COMPRESSED_FASTA_FILE)
        // HUMAN GENOME
        iterate_genome_from_gz_stream(HUMAN_COMPRESSED_FASTA_FILE)
    }

}
