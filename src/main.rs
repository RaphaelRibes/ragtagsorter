use bio::io::fasta;
use std::io;
use std::fs::{create_dir_all, File};
use std::env;


fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 {
        eprintln!("Usage: {} <output_dir>", args[0]);
        std::process::exit(1);
    }
    let out_dir = format!("{}/sorted", args[1]);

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
                    path = format!("{}/{}", &unknown_dir, rec_id);
                } else {
                    path = format!("{}/{}", &mt_dir, rec_id);
                }

                let file = File::create(&path).unwrap_or_else(|_| {
                    eprintln!("Error creating file: {}", path);
                    std::process::exit(1);
                });

                let mut writer = fasta::Writer::new(file);

                writer.write_record(&rec).unwrap_or_else(|_| {
                    eprintln!("Error writing record to file: {}", rec.id());
                    std::process::exit(1);
                });
            }
            Err(e) => eprintln!("Error reading record: {}", e),
        }
    }
} 