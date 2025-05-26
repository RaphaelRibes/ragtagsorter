# RagatagSorter

RagatagSorter is a Rust command-line tool that reads FASTA records from standard input and sorts them into separate files based on their record IDs. Records with IDs starting with `ptg` are placed in the `sorted/Unknown` directory, while all others go to `sorted/M. truncatula`.

## Features

- Reads FASTA records from stdin
- Sorts and writes each record to a separate file in the appropriate directory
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