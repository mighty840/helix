use anyhow::{Context, Result};
use clap::Parser;
use helix_asm::{assemble_dense, parse_weights, Assembler};
use helix_dense::WriteOptions;
use helix_ecc::EccConfig;

#[derive(Parser)]
#[command(
    name = "helix-asm",
    about = "Assemble a Helix .hx program into a DNA sequence"
)]
struct Cli {
    /// Path to .hx source file
    input: String,
    /// Output file (default: stdout)
    #[arg(short, long)]
    output: Option<String>,
    /// Disable TMR (single copy mode)
    #[arg(long)]
    no_tmr: bool,
    /// Omit the program checksum footer (v0.1.x format)
    #[arg(long)]
    no_checksum: bool,
    /// Disable bio-safety optimization
    #[arg(long)]
    no_bio: bool,
    /// RS block size (default 8)
    #[arg(long, default_value_t = 8)]
    block_size: usize,
    /// Write a dense strand (format v0.3): one copy, program and data together
    #[arg(long)]
    dense: bool,
    /// Data for a dense strand: a text file with `bits`, `base` and `memory`
    /// lines and signed whole numbers
    #[arg(long, requires = "dense")]
    weights: Option<String>,
    /// Letters of a dense strand without primers, a multiple of 248. Default:
    /// the shortest with usual protection
    #[arg(long, requires = "dense")]
    letters: Option<usize>,
    /// Letters to put before a dense strand
    #[arg(long, default_value = "", requires = "dense")]
    forward: String,
    /// Letters to put after a dense strand
    #[arg(long, default_value = "", requires = "dense")]
    reverse: String,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let source = std::fs::read_to_string(&cli.input)?;

    if cli.dense {
        return write_dense(&cli, &source);
    }

    let config = EccConfig {
        tmr: !cli.no_tmr,
        block_size: cli.block_size,
        checksum: !cli.no_checksum,
    };
    let asm = Assembler::new(config, !cli.no_bio);
    let out = asm.assemble(&source)?;

    eprintln!("[ASM] program: {}", out.program.name);
    eprintln!("[ASM] instructions: {}", out.program.instructions.len());
    if out.prologue_len > 0 {
        eprintln!(
            "[ASM] data words: {}, loader prologue: {} instructions",
            out.program.data.len(),
            out.prologue_len
        );
    }
    eprintln!("[ASM] DNA length: {} nt", out.dna.len());
    eprintln!(
        "[ASM] bio swaps: {}, violations remaining: {}",
        out.bio_swaps, out.bio_violations
    );

    if let Some(path) = cli.output {
        std::fs::write(path, &out.dna)?;
    } else {
        println!("{}", out.dna);
    }

    Ok(())
}

fn write_dense(cli: &Cli, source: &str) -> Result<()> {
    let weights = match &cli.weights {
        Some(path) => {
            let text =
                std::fs::read_to_string(path).with_context(|| format!("cannot read {path}"))?;
            Some(parse_weights(&text)?)
        }
        None => None,
    };
    let options = WriteOptions {
        letters: cli.letters,
        forward: cli.forward.clone(),
        reverse: cli.reverse.clone(),
    };
    let (program, strand) = assemble_dense(source, weights.as_ref(), &options)?;
    eprintln!(
        "[ASM] {} instructions, {} data values of {} bits from address {}, {} words of memory",
        program.instructions.len(),
        program.data.len(),
        program.bits,
        program.base,
        program.memory_words
    );
    eprintln!(
        "[ASM] {} letters ({} with primers), {} of {} bytes used, protection level {} ({} parity letters)",
        strand.letters,
        strand.dna.len(),
        strand.payload_bytes,
        strand.capacity_bytes,
        strand.level,
        strand.parity_letters
    );
    match &cli.output {
        Some(path) => std::fs::write(path, &strand.dna)?,
        None => println!("{}", strand.dna),
    }
    Ok(())
}
