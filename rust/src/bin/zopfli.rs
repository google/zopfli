//! Command line binary implementation of the Zopfli compressor.

#![forbid(unsafe_code)]

use std::borrow::Cow;
use std::env;
use std::ffi::OsString;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process;
use zopfli_rs::deflate::deflate;
use zopfli_rs::gzip_container::gzip_compress;
use zopfli_rs::util::SafeOptions;
use zopfli_rs::zlib_container::zlib_compress;
use zopfli_rs::BlockType;

const MAX_FILE_SIZE: u64 = i32::MAX as u64; // 2GB limit (i32::MAX)

fn print_help() {
    let help_text = "\
Usage: zopfli [OPTION]... FILE...
  -h    gives this help
  -c    write the result on standard output, instead of disk filename + '.gz'
  -v    verbose mode
  --i#  perform # iterations (default 15). More gives more compression but is slower. Examples: --i10, --i50, --i1000
  --gzip        output to gzip format (default)
  --zlib        output to zlib format instead of gzip
  --deflate     output to deflate format instead of gzip
  --splitlast   ignored, left for backwards compatibility\n";
    eprint!("{}", help_text);
}

enum ParsedIterations {
    Value(i32),
    Overflow,
}

fn parse_iterations_arg(bytes: &[u8]) -> Option<ParsedIterations> {
    let rest = bytes.strip_prefix(b"--i")?;
    if !rest.first().is_some_and(u8::is_ascii_digit) {
        return None;
    }
    let digit_len = rest.iter().take_while(|b| b.is_ascii_digit()).count();
    let num_str = std::str::from_utf8(&rest[..digit_len]).ok()?;
    match num_str.parse::<i32>() {
        Ok(n) => Some(ParsedIterations::Value(n)),
        Err(_) => Some(ParsedIterations::Overflow),
    }
}

fn append_extension(path: &Path, extension: &str) -> PathBuf {
    let mut out = path.as_os_str().to_os_string();
    out.push(extension);
    PathBuf::from(out)
}

fn compress_file(
    options: &SafeOptions,
    format: &str,
    in_filename: &Path,
    out_filename: Option<&Path>,
) {
    let metadata = match fs::metadata(in_filename) {
        Ok(m) => m,
        Err(_) => {
            eprintln!("Invalid filename: {}", in_filename.display());
            return;
        }
    };

    if metadata.len() > MAX_FILE_SIZE {
        eprintln!("Files larger than 2GB are not supported.");
        process::exit(1);
    }

    let in_data = match fs::read(in_filename) {
        Ok(data) => data,
        Err(_) => {
            eprintln!("Invalid filename: {}", in_filename.display());
            return;
        }
    };

    if in_data.len() as u64 > MAX_FILE_SIZE {
        eprintln!("Files larger than 2GB are not supported.");
        process::exit(1);
    }

    let mut out_buffer = Vec::new();
    let compress_result = match format {
        "gzip" => gzip_compress(options, &in_data, &mut out_buffer),
        "zlib" => zlib_compress(options, &in_data, &mut out_buffer),
        "deflate" => {
            let mut bp = 0u8;
            deflate(options, BlockType::DynamicTree, true, &in_data, &mut bp, &mut out_buffer)
        }
        _ => unreachable!(),
    };

    if let Err(e) = compress_result {
        eprintln!("Error compressing {}: {}", in_filename.display(), e);
        return;
    }

    if let Some(out_name) = out_filename {
        if fs::write(out_name, &out_buffer).is_err() {
            eprintln!("Error: Cannot write to output file, terminating.");
            process::exit(1);
        }
    } else if io::stdout().write_all(&out_buffer).is_err() {
        eprintln!("Error: Cannot write to output file, terminating.");
        process::exit(1);
    }
}

fn main() {
    let args: Vec<OsString> = env::args_os().collect();
    let program_name = args
        .first()
        .map(|arg| arg.to_string_lossy())
        .unwrap_or(Cow::Borrowed("zopfli"));

    let mut verbose = false;
    let mut output_to_stdout = false;
    let mut output_type = "gzip";
    let mut numiterations = ParsedIterations::Value(15);
    let mut files: Vec<PathBuf> = Vec::new();

    for arg in args.iter().skip(1) {
        let bytes = arg.as_encoded_bytes();
        if bytes.starts_with(b"-") {
            if arg == "-h" {
                print_help();
                process::exit(0);
            } else if arg == "-v" {
                verbose = true;
            } else if arg == "-c" {
                output_to_stdout = true;
            } else if arg == "--deflate" {
                output_type = "deflate";
            } else if arg == "--zlib" {
                output_type = "zlib";
            } else if arg == "--gzip" {
                output_type = "gzip";
            } else if arg == "--splitlast" {
                // Ignore
            } else if let Some(parsed) = parse_iterations_arg(bytes) {
                numiterations = parsed;
            }
        } else {
            files.push(PathBuf::from(arg));
        }
    }

    let numiterations = match numiterations {
        ParsedIterations::Value(n) if n >= 1 => n,
        ParsedIterations::Value(_) => {
            eprintln!("Error: must have 1 or more iterations");
            process::exit(1);
        }
        ParsedIterations::Overflow => {
            eprintln!("Error: number of iterations exceeds maximum ({})", i32::MAX);
            process::exit(1);
        }
    };

    if files.is_empty() {
        eprintln!("Please provide filename\nFor help, type: {} -h", program_name);
        process::exit(0);
    }

    let options = SafeOptions {
        verbose,
        verbose_more: false,
        numiterations,
        blocksplitting: true,
        blocksplittinglast: false,
        blocksplittingmax: 15,
    };

    for filename in &files {
        let out_filename = if output_to_stdout {
            None
        } else {
            let ext = match output_type {
                "gzip" => ".gz",
                "zlib" => ".zlib",
                "deflate" => ".deflate",
                _ => unreachable!(),
            };
            Some(append_extension(filename, ext))
        };

        if let (true, Some(name)) = (verbose, &out_filename) {
            eprintln!("Saving to: {}", name.display());
        }

        compress_file(&options, output_type, filename, out_filename.as_deref());
    }
}
