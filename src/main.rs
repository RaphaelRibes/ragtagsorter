use bio::io::fasta;
use std::io::{BufReader, BufWriter, Write}; // Added BufWriter and Write
use std::fs::File;
use std::env;
use std::process::exit;

use flate2::write::GzEncoder;
use flate2::read::GzDecoder;
use flate2::Compression;

fn main() {
    let args: Vec<String> = env::args().collect();

    // Check for the -u option
    let uncompressed_output = args.contains(&"-u".to_string());

    let expected_args = if uncompressed_output { 4 } else { 3 };

    if args.len() != expected_args {
        eprintln!("Usage: {} <input_fasta.gz> <output_dir> [-u]", args[0]);
        exit(1);
    }

    let input_gz_file = &args[1];
    let output_base_dir = &args[2];

    let out_dir = format!("{}/sorted", output_base_dir);

    if std::path::Path::new(&out_dir).exists() {
        println!("Directory {} already exists. Removing it...", out_dir);
        if let Err(e) = std::fs::remove_dir_all(&out_dir) {
            eprintln!("Error when removing directory {}: {}", out_dir, e);
            exit(1);
        }
    }

    if let Err(e) = std::fs::create_dir_all(&out_dir) {
        eprintln!("Error creating directory {}: {}", out_dir, e);
        exit(1);
    }

    println!("Processing records from {}...", input_gz_file);

    let reader = get_reader(input_gz_file);

    // Determine output file extensions based on compression choice
    let file_extension = if uncompressed_output { "fa" } else { "fa.gz" };

    let ptg_path = format!("{}/Unknown.{}", out_dir, file_extension);
    let ptg_file = File::create(&ptg_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}: {}", ptg_path, e);
        exit(1);
    });

    let truncat_path = format!("{}/M.truncatula.{}", out_dir, file_extension);
    let truncat_file = File::create(&truncat_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}: {}", truncat_path, e);
        exit(1);
    });

    // Conditionally create writers based on compression
    let mut ptg_writer: fasta::Writer<Box<dyn Write>> = if uncompressed_output {
        fasta::Writer::new(Box::new(BufWriter::new(ptg_file)))
    } else {
        fasta::Writer::new(Box::new(GzEncoder::new(ptg_file, Compression::default())))
    };

    let mut truncat_writer: fasta::Writer<Box<dyn Write>> = if uncompressed_output {
        fasta::Writer::new(Box::new(BufWriter::new(truncat_file)))
    } else {
        fasta::Writer::new(Box::new(GzEncoder::new(truncat_file, Compression::default())))
    };

    let mut n_records = 0;

    for record in reader.records() {
        n_records += 1;
        match record {
            Ok(rec) => {
                let rec_id = rec.id().to_string();

                if rec_id.starts_with("ptg") {
                    ptg_writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", ptg_path, rec.id(), e);
                        exit(1);
                    });
                } else {
                    truncat_writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", truncat_path, rec.id(), e);
                        exit(1);
                    });
                }
            }
            Err(e) => eprintln!("Error reading record: {}", e),
        }
    }
    println!("Processed {} records. Output files are in {}", n_records, out_dir);
}

fn get_reader(input_gz_file: &str) -> fasta::Reader<BufReader<GzDecoder<File>>> {
    // Open the Gzipped input file
    let input_file = File::open(input_gz_file).unwrap_or_else(|e| {
        eprintln!("Error opening input file {}: {}", input_gz_file, e);
        exit(1);
    });

    // Wrap the file reader in a GzDecoder, then a BufReader for efficiency
    let gz_decoder = GzDecoder::new(input_file);
    let reader = fasta::Reader::new(gz_decoder);
    reader
}