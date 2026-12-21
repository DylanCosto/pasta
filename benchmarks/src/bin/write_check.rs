//! BGZF compression only. Each input is the first 64 MiB after inflation.
//! This tests equal byte chunks, independent of record layout and alignment parsing.
use std::{
    env,
    fs::File,
    io::{BufReader, Read, Write},
    num::NonZeroUsize,
    time::Instant,
};

use pasta::bgzf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let path = args.next().ok_or("input needed")?;
    let level: u8 = args.next().ok_or("level needed")?.parse()?;
    let backend = args.next().ok_or("backend needed")?;
    let workers = NonZeroUsize::new(args.next().as_deref().unwrap_or("0").parse()?);
    let mut src = Vec::with_capacity(64 << 20);
    bgzf::io::Reader::new(BufReader::with_capacity(256 * 1024, File::open(path)?))
        .take(64 << 20)
        .read_to_end(&mut src)?;
    let output = Vec::with_capacity(src.len());
    let start = Instant::now();
    let bytes = match (backend.as_str(), workers) {
        ("pasta", Some(n)) => {
            let mut w = bgzf::io::multithreaded_writer::Builder::default()
                .set_worker_count(n)
                .set_compression_level(bgzf::io::writer::CompressionLevel::try_from(level)?)
                .try_build_from_writer(output)?;
            w.write_all(&src)?;
            w.finish()?
        }
        ("noodles", Some(n)) => {
            let mut w = noodles_bgzf::io::multithreaded_writer::Builder::default()
                .set_worker_count(n)
                .set_compression_level(noodles_bgzf::io::writer::CompressionLevel::try_from(level)?)
                .build_from_writer(output);
            w.write_all(&src)?;
            w.finish()?
        }
        ("pasta", None) => {
            let mut w = bgzf::io::writer::Builder::default()
                .set_compression_level(bgzf::io::writer::CompressionLevel::try_from(level)?)
                .build_from_writer(output);
            w.write_all(&src)?;
            w.finish()?
        }
        ("noodles", None) => {
            let mut w = noodles_bgzf::io::writer::Builder::default()
                .set_compression_level(noodles_bgzf::io::writer::CompressionLevel::try_from(level)?)
                .build_from_writer(output);
            w.write_all(&src)?;
            w.finish()?
        }
        _ => return Err("invalid backend".into()),
    };
    let elapsed = start.elapsed().as_secs_f64();
    let mut roundtrip = Vec::with_capacity(src.len());
    if backend == "noodles" {
        bgzf::io::Reader::new(bytes.as_slice()).read_to_end(&mut roundtrip)?;
    } else {
        noodles_bgzf::io::Reader::new(bytes.as_slice()).read_to_end(&mut roundtrip)?;
    }
    if src != roundtrip {
        return Err("round trip failed".into());
    }
    println!("{elapsed:.9} {} {}", src.len(), bytes.len());
    Ok(())
}
