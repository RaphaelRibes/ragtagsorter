use bio::io::fasta;
use std::io;
use std::fs::{create_dir_all, File};
use std::env;
use flate2::write::GzEncoder; // Import GzEncoder
use flate2::Compression;     // Import Compression


fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <output_dir>", args[0]);
        std::process::exit(1);
    }
    let out_dir = format!("{}/sorted", args[1]);
    // if sorted directory already exists, remove it
    if std::path::Path::new(&out_dir).exists() {
        eprintln!("Directory {} already exists. Removing it...", out_dir);
        if let Err(e) = std::fs::remove_dir_all(&out_dir) {
            eprintln!("Error when removing directory {}: {}", out_dir, e);
            std::process::exit(1);
        }
    }
    

    let mt_dir = format!("{}/M.truncatula", out_dir);
    let unknown_dir = format!("{}/Unknown", out_dir);

    create_dir_all(&mt_dir).unwrap_or_else(|_| {
        eprintln!("Could not create directory: {}", mt_dir);
        std::process::exit(1);
    });
    create_dir_all(&unknown_dir).unwrap_or_else(|_| {
        eprintln!("Could not create directory: {}", unknown_dir);
        std::process::exit(1);
    });


    let reader = fasta::Reader::new(io::stdin().lock());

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

                let file = File::create(&path).unwrap_or_else(|_| {
                    eprintln!("Error creating file: {}", path);
                    std::process::exit(1);
                });

                let encoder = GzEncoder::new(file, Compression::default());
                let mut writer = fasta::Writer::new(encoder); // Use the encoder as the writer's sink

                writer.write_record(&rec).unwrap_or_else(|_| {
                    eprintln!("Error writing record to file: {}", rec.id());
                    std::process::exit(1);
                });
                
            }
            Err(e) => eprintln!("Error reading record: {}", e),
        }
    }
} 