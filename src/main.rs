use bio::io::fasta;

use std::io::BufReader; // Added BufReader for efficiency
use std::fs::{create_dir_all, File};
use std::env;

use flate2::write::GzEncoder;
use flate2::read::GzDecoder;   // Import GzDecoder for reading .gz files
use flate2::Compression;

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 {
        eprintln!("Usage: {} <input_fasta.gz> <output_dir>", args[0]);
        std::process::exit(1);
    }

    let input_gz_file = &args[1];
    let output_base_dir = &args[2];

    let out_dir = format!("{}/sorted", output_base_dir);
    
    if std::path::Path::new(&out_dir).exists() {
        eprintln!("Directory {} already exists. Removing it...", out_dir);
        if let Err(e) = std::fs::remove_dir_all(&out_dir) {
            eprintln!("Error when removing directory {}: {}", out_dir, e);
            std::process::exit(1);
        }
    }

    let mt_dir = format!("{}/M.truncatula", out_dir);
    let unknown_dir = format!("{}/Unknown", out_dir);

    create_dir_all(&mt_dir).unwrap_or_else(|e| {
        eprintln!("Could not create directory {}: {}", mt_dir, e);
        std::process::exit(1);
    });
    create_dir_all(&unknown_dir).unwrap_or_else(|e| {
        eprintln!("Could not create directory {}: {}", unknown_dir, e);
        std::process::exit(1);
    });

    let reader = get_reader(input_gz_file);
    println!("Processing {} records from {}...", reader.records().count(), input_gz_file);
    
    // Reset the reader to the beginning after counting records
    let reader = get_reader(input_gz_file); // Recreate the reader to reset it

    for record in reader.records() {
        match record {
            Ok(rec) => {
                let rec_id = rec.id().to_string();
                let path;

                if rec_id.starts_with("ptg") {
                    path = format!("{}/{}.fa.gz", &unknown_dir, rec_id);
                } else {
                    path = format!("{}/{}.fa.gz", &mt_dir, rec_id);
                }

                let file = File::create(&path).unwrap_or_else(|e| {
                    eprintln!("Error creating file {}: {}", path, e);
                    std::process::exit(1);
                });

                let encoder = GzEncoder::new(file, Compression::default());
                let mut writer = fasta::Writer::new(encoder);

                writer.write_record(&rec).unwrap_or_else(|e| {
                    eprintln!("Error writing record to file {} for ID {}: {}", path, rec.id(), e);
                    // Optionally, decide if you want to exit or just skip this record
                });
            }
            Err(e) => eprintln!("Error reading record: {}", e),
        }
    }
    println!("Processing complete. Output written to {} and {}", mt_dir, unknown_dir);
}

fn get_reader(input_gz_file: &str) -> fasta::Reader<BufReader<GzDecoder<File>>> {
    // Open the Gzipped input file
    let input_file = File::open(input_gz_file).unwrap_or_else(|e| {
        eprintln!("Error opening input file {}: {}", input_gz_file, e);
        std::process::exit(1);
    });

    // Wrap the file reader in a GzDecoder, then a BufReader for efficiency
    let gz_decoder = GzDecoder::new(input_file);
    let reader = fasta::Reader::new(gz_decoder);
    reader
}