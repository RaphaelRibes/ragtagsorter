use bio::io::fasta;

use std::io::BufReader;
use std::fs::File;
use std::env;
use std::process::exit;

use flate2::write::GzEncoder;
use flate2::read::GzDecoder; 
use flate2::Compression;

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 3 {
        eprintln!("Usage: {} <input_fasta.gz> <output_dir>", args[0]);
        exit(1);
    }

    let input_gz_file = &args[1];
    let output_base_dir = &args[2];

    let out_dir = format!("{}/sorted", output_base_dir);
    
    if std::path::Path::new(&out_dir).exists() {
        eprintln!("Directory {} already exists. Removing it...", out_dir);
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
    
    // Reset the reader to the beginning after counting records
    let reader = get_reader(input_gz_file);

    let ptg_path = format!("{}/Unknown.fa.gz", out_dir);
    let ptg_file = File::create(&ptg_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}/Unknown.fa.gz: {}", out_dir, e);
        exit(1);
    });
    let ptg_encoder = GzEncoder::new(ptg_file, Compression::default());
    let mut ptg_writer = fasta::Writer::new(ptg_encoder);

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
                    let path = format!("{}/{}.fa.gz", &out_dir, rec_id);
                    let file = File::create(&path).unwrap_or_else(|e| {
                        eprintln!("Error creating file {}: {}", path, e);
                        exit(1);
                    });
                    let encoder = GzEncoder::new(file, Compression::default());
                    let mut writer = fasta::Writer::new(encoder);

                    writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", path, rec.id(), e);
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