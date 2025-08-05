# RagatagSorter

RagatagSorter is a Rust command-line tool that reads FASTA records from standard input and sorts them into separate files based on their record IDs.
- Records with IDs starting with `ptg` are placed in `sorted/Unknown.fa(.gz)`.
- Records belonging to chromosome 4 (`MtrunA17Chr4`) and 8 (`MtrunA17Chr8`) go to `sorted/{pop}-chr4-8.fa(.gz)`.
- All other records go to `sorted/{pop}-M.truncatula.fa(.gz)`.

## Features

- Reads gzipped FASTA records from an input file
- Sorts and writes each record to one of three output files
- Can produce uncompressed output with the `-u` flag
- Can produce statistics files with the `-s` flag
- Automatically creates output directories if they do not exist

## Installation

To install Rust, use [rustup](https://rustup.rs/):

```sh
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

Select `2) Customize installation` and for `Default host triple?` enter `x86_64-unknown-linux-musl` if used on Muse.
If not, just press enter until the installation is complete.

Then do 
```sh
cargo build --release
```

After, copy the program to your bin directory:
```sh
cp target/release/RagatagSorter /usr/local/bin
```

Now you can use it like any other command line tool !

## Usage
```sh
RagatagSorter path/to/input/file.fasta.gz path/to/output/dir
```