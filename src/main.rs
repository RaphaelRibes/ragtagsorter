use bio::io::fasta;
use std::io::{BufReader, BufWriter, Write}; // Added BufWriter and Write
use std::fs::File;
use std::env;
use std::process::exit;

use flate2::write::GzEncoder;
use flate2::read::GzDecoder;
use flate2::Compression;

fn main() {
    let mut args: Vec<String> = env::args().collect();

    // Check for the -u option
    let uncompressed_output = args.contains(&"-u".to_string());
    if uncompressed_output {
        args = args.into_iter().filter(|arg| arg != "-u").collect();
        println!("Uncompressed output enabled!");
    }

    //Chekc for the -s option
    let stats_output = args.contains(&"-s".to_string());
    if stats_output {
        args = args.into_iter().filter(|arg| arg != "-s").collect();
        println!("Stats output enabled!");
    }

    if args.len() < 2 {
        eprintln!("Usage: {} <input_gz_file> [output_base_dir] [-u] [-s]", args[0]);
        exit(1);
    }

    let input_gz_file = &args[1];
    let output_base_dir;
    if args.len() < 3 {
        output_base_dir = "./"
    } else {
        output_base_dir = &args[2];
    }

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
    let binding = "Unknown".to_string();
    let pop = input_gz_file.split('/').next().unwrap_or(&binding);
    println!("Population: {}", pop);

    let reader = get_reader(input_gz_file);

    // Determine output file extensions based on compression choice
    let file_extension = if uncompressed_output { "fa" } else { "fa.gz" };

    let ptg_path = format!("{}/Unknown.{}", out_dir, file_extension);
    let ptg_file = File::create(&ptg_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}: {}", ptg_path, e);
        exit(1);
    });

    let truncat_path = format!("{}/{}-M.truncatula.{}", out_dir, pop, file_extension);
    let truncat_file = File::create(&truncat_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}: {}", truncat_path, e);
        exit(1);
    });

    let chr4_8_path = format!("{}/{}-chr4-8.{}", out_dir, pop, file_extension);
    let chr4_8_file = File::create(&chr4_8_path).unwrap_or_else(|e| {
        eprintln!("Error creating {}: {}", chr4_8_path, e);
        exit(1);
    });

    let mut truncat_sizes: Vec<usize> = vec![0; 42]; // Initialize with 42 zeros for the reference contigs
    let mut unknown_sizes: Vec<(String, usize)> = Vec::new();
    let ref_contigs: [&str; 42] = [
        "MtrunA17Chr0c01",
        "MtrunA17Chr0c02",
        "MtrunA17Chr0c03",
        "MtrunA17Chr0c04",
        "MtrunA17Chr0c05",
        "MtrunA17Chr0c06",
        "MtrunA17Chr0c07",
        "MtrunA17Chr0c08",
        "MtrunA17Chr0c09",
        "MtrunA17Chr0c10",
        "MtrunA17Chr0c11",
        "MtrunA17Chr0c12",
        "MtrunA17Chr0c13",
        "MtrunA17Chr0c14",
        "MtrunA17Chr0c15",
        "MtrunA17Chr0c16",
        "MtrunA17Chr0c17",
        "MtrunA17Chr0c18",
        "MtrunA17Chr0c19",
        "MtrunA17Chr0c20",
        "MtrunA17Chr0c21",
        "MtrunA17Chr0c22",
        "MtrunA17Chr0c23",
        "MtrunA17Chr0c24",
        "MtrunA17Chr0c25",
        "MtrunA17Chr0c26",
        "MtrunA17Chr0c27",
        "MtrunA17Chr0c28",
        "MtrunA17Chr0c29",
        "MtrunA17Chr0c30",
        "MtrunA17Chr0c31",
        "MtrunA17Chr0c32",
        "MtrunA17Chr1",
        "MtrunA17Chr2",
        "MtrunA17Chr3",
        "MtrunA17Chr4",
        "MtrunA17Chr5",
        "MtrunA17Chr6",
        "MtrunA17Chr7",
        "MtrunA17Chr8",
        "MtrunA17CP",
        "MtrunA17MT",
    ];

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

    let mut chr4_8_writer: fasta::Writer<Box<dyn Write>> = if uncompressed_output {
        fasta::Writer::new(Box::new(BufWriter::new(chr4_8_file)))
    } else {
        fasta::Writer::new(Box::new(GzEncoder::new(chr4_8_file, Compression::default())))
    };

    let mut n_records = 0;

    for record in reader.records() {
        n_records += 1;
        match record {
            Ok(rec) => {
                let rec_id = rec.id().to_string();
                // Split recid at _
                let contig = rec_id.split('_').next().unwrap_or(&rec_id);

                if rec_id.starts_with("ptg") {
                    ptg_writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", ptg_path, rec.id(), e);
                        exit(1);
                    });
                } else if contig == "MtrunA17Chr4" || contig == "MtrunA17Chr8" {
                    chr4_8_writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", chr4_8_path, rec.id(), e);
                        exit(1);
                    });
                } else {
                    truncat_writer.write_record(&rec).unwrap_or_else(|e| {
                        eprintln!("Error writing record to file {} for ID {}: {}", truncat_path, rec.id(), e);
                        exit(1);
                    });
                }
                if stats_output {
                    if rec_id.starts_with("ptg") {
                        unknown_sizes.push((rec_id, rec.seq().len()));
                    } else {
                        // Put the size of the contig in the truncat_sizes vector with the index of the contig
                        if let Some(index) = ref_contigs.iter().position(|&r| r == contig) { // Changed Ok to Some
                            if index < truncat_sizes.len() {
                                truncat_sizes[index] += rec.seq().len();
                            } else {
                                eprintln!("Index {} out of bounds for truncat_sizes vector", index);
                            }
                        } else {
                            eprintln!("Contig {} not found in reference contigs", rec_id);
                        }
                    }
                }
            }
            Err(e) => eprintln!("Error reading record: {}", e),
        }
    }
    let truncat_size: usize = truncat_sizes.iter().sum();
    let unknown_size: usize = unknown_sizes.iter().map(|(_, size)| *size).sum();
    let total_size: usize = truncat_size + unknown_size;
    
    // Write stats if requested
    if stats_output {
        let stats_truncatula_path = format!("{}/stats-truncatula.tsv", out_dir);
        let stats_truncatula_file = File::create(&stats_truncatula_path).unwrap_or_else(|e| {
            eprintln!("Error creating stats file {}: {}", stats_truncatula_path, e);
            exit(1);
        });
        let mut stats_truncatula_writer = BufWriter::new(stats_truncatula_file);

        for (i, &contig) in ref_contigs.iter().enumerate() {
            writeln!(stats_truncatula_writer, "{}\t{}\t{}", contig, truncat_sizes[i], (truncat_sizes[i] as f32/total_size as f32)*100.).unwrap_or_else(|e| {
                eprintln!("Error writing to stats file {}: {}", stats_truncatula_path, e);
                exit(1);
            });
        }
        
        writeln!(stats_truncatula_writer, "Unknown\t{}\t{}", unknown_size, (unknown_size as f32/total_size as f32)*100.).unwrap_or_else(|e| {
            eprintln!("Error writing to stats file {}: {}", stats_truncatula_path, e);
            exit(1);
        });
        
        writeln!(stats_truncatula_writer, "Total\t{}\t{}", total_size, 100).unwrap_or_else(|e| {
            eprintln!("Error writing to stats file {}: {}", stats_truncatula_path, e);
            exit(1);
        });
        
        let stats_unknown_path = format!("{}/stats-unknown.tsv", out_dir);
        let stats_unknown_file = File::create(&stats_unknown_path).unwrap_or_else(|e| {
            eprintln!("Error creating stats file {}: {}", stats_unknown_path, e);
            exit(1);
        });
        let mut stats_unknown_writer = BufWriter::new(stats_unknown_file);
        
        for (id, size) in unknown_sizes {
            writeln!(stats_unknown_writer, "{}\t{}", id, size).unwrap_or_else(|e| {
                eprintln!("Error writing to stats file {}: {}", stats_unknown_path, e);
                exit(1);
            });
        }
        writeln!(stats_unknown_writer, "Total\t{}", unknown_size).unwrap_or_else(|e| {
            eprintln!("Error writing to stats file {}: {}", stats_unknown_path, e);
            exit(1);
        });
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