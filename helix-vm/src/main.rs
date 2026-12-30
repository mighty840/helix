use anyhow::{bail, Context, Result};
use clap::Parser;
use helix_ecc::EccConfig;
use helix_isa::{decode_instruction, Codon};
use helix_vm::cpu::{MAX_INSTRUCTIONS, MAX_INSTRUCTIONS_DENSE};
use helix_vm::input::{parse_labels, shrink_for_trial, split_reads, Pictures};
use helix_vm::{Cpu, CpuError, Program, ProgramLoader};

#[derive(Parser)]
#[command(name = "helix-vm", about = "Execute a Helix DNA-encoded program")]
struct Cli {
    /// DNA sequence string or path to a .dna file. With --dense: a strand, or
    /// a file of reads (FASTA, FASTQ, or one read per line)
    input: String,
    /// Show instruction-level trace
    #[arg(long)]
    trace: bool,
    /// Disable TMR (single copy mode)
    #[arg(long)]
    no_tmr: bool,
    /// Do not require a program checksum footer (decode v0.1.x strands)
    #[arg(long)]
    no_checksum: bool,
    /// RS block size (default 8)
    #[arg(long, default_value_t = 8)]
    block_size: usize,
    /// Read a dense strand (format v0.3) from one or more damaged reads
    #[arg(long)]
    dense: bool,
    /// Picture to put in memory from address 0: an unpacked MNIST image file
    /// (IDX) or a PGM. Prints R1, the digit
    #[arg(long, requires = "dense")]
    image: Option<String>,
    /// Which picture of the file to use, counted from 0
    #[arg(long, default_value_t = 0)]
    index: usize,
    /// Run this many pictures, starting at --index
    #[arg(long, default_value_t = 1)]
    count: usize,
    /// MNIST label file: also print how many answers are right
    #[arg(long, requires = "image")]
    labels: Option<String>,
    /// Shrink 28x28 pictures to 8x8 outside the strand. Only for the 28-cell
    /// trial network
    #[arg(long, requires = "image")]
    shrink_8x8: bool,
    /// Give up after this many instructions [default: 1000000, with --dense
    /// 5000000]
    #[arg(long)]
    max_instructions: Option<u64>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    let dna = if std::path::Path::new(&cli.input).exists() {
        std::fs::read_to_string(&cli.input)?.trim().to_string()
    } else {
        cli.input.clone()
    };
    if cli.dense {
        return run_dense(&cli, &dna);
    }

    let config = EccConfig {
        tmr: !cli.no_tmr,
        block_size: cli.block_size,
        checksum: !cli.no_checksum,
    };

    let loader = ProgramLoader::new(config);
    let prog = loader.from_dna_string(&dna)?;

    eprintln!(
        "[LOAD] {} instructions, entry={}",
        prog.instructions.len(),
        prog.entry
    );

    let mut cpu = Cpu::new(prog.memory());
    cpu.max_instructions = cli.max_instructions.unwrap_or(MAX_INSTRUCTIONS);
    run_and_report(&cli, &prog, cpu)
}

/// Run once, print the registers, and exit with status 1 on a trap.
fn run_and_report(cli: &Cli, prog: &Program, mut cpu: Cpu) -> Result<()> {
    let result = if cli.trace {
        run_traced(&mut cpu, &prog.instructions)
    } else {
        cpu.run(&prog.instructions).map(|_| ())
    };

    eprintln!("[DONE] {} instructions executed", cpu.instr_count);
    eprintln!(
        "[REGS] R1={} R2={} R3={} R4={} R5={} R6={} R7={}",
        cpu.regs[1], cpu.regs[2], cpu.regs[3], cpu.regs[4], cpu.regs[5], cpu.regs[6], cpu.regs[7]
    );

    match result {
        Ok(()) | Err(CpuError::Halted) => {
            eprintln!("[EXIT] OK");
        }
        Err(e) => {
            eprintln!("[TRAP] {e}");
            std::process::exit(1);
        }
    }

    Ok(())
}

fn run_dense(cli: &Cli, text: &str) -> Result<()> {
    let reads = split_reads(text);
    let (prog, report) = ProgramLoader::from_dense_reads(&reads)?;
    eprintln!(
        "[READ] {} of {} reads used, {} letters, protection level {}, checksum OK",
        report.reads_used,
        report.reads_given,
        report.strand.len(),
        report.level
    );
    eprintln!(
        "[LOAD] {} instructions, {} data words from address {}, {} words of memory",
        prog.instructions.len(),
        prog.data.len(),
        prog.data_base,
        prog.memory_words
    );
    let limit = cli.max_instructions.unwrap_or(MAX_INSTRUCTIONS_DENSE);
    let Some(path) = &cli.image else {
        return run_and_report(cli, &prog, prog.machine(&[], limit)?);
    };

    let read = |p: &str| std::fs::read(p).with_context(|| format!("cannot read {p}"));
    let pictures = Pictures::parse(&read(path)?)?;
    let labels = match &cli.labels {
        Some(p) => Some(parse_labels(&read(p)?)?),
        None => None,
    };
    let (mut right, mut steps) = (0usize, 0u64);
    for index in cli.index..cli.index.saturating_add(cli.count) {
        let Some(pixels) = pictures.get(index) else {
            bail!(
                "the file has {} pictures, no number {index}",
                pictures.count()
            );
        };
        let input: Vec<u16> = if cli.shrink_8x8 {
            shrink_for_trial(pixels).context("--shrink-8x8 needs 28x28 pictures")?
        } else {
            pixels.iter().map(|&p| u16::from(p)).collect()
        };
        if cli.trace {
            run_and_report(cli, &prog, prog.machine(&input, limit)?)?;
        }
        let cpu = prog.run_on(&input, limit)?;
        steps += cpu.instr_count;
        println!("{}", cpu.regs[1]);
        if let Some(l) = &labels {
            let label = l.get(index).context("the label file is too short")?;
            right += usize::from(cpu.regs[1] == u16::from(*label));
        }
    }
    eprintln!(
        "[DONE] {} instructions per picture",
        steps / cli.count.max(1) as u64
    );
    if labels.is_some() {
        eprintln!("[TEST] {right} of {} right", cli.count);
    }
    Ok(())
}

/// Run like `Cpu::run`, printing each instruction before it executes and the
/// registers it leaves behind.
fn run_traced(cpu: &mut Cpu, program: &[[Codon; 4]]) -> Result<(), CpuError> {
    loop {
        if let Some(codons) = program.get(cpu.pc) {
            match decode_instruction(codons) {
                Ok(instr) => eprint!("[EXEC] {:04} {:<16}", cpu.pc, instr.to_string()),
                Err(_) => eprint!("[EXEC] {:04} {:<16}", cpu.pc, "?"),
            }
        }
        let step = cpu.step(program);
        if step.is_ok() {
            eprintln!(
                " R1={} R2={} R3={} R4={} R5={} R6={} R7={}",
                cpu.regs[1],
                cpu.regs[2],
                cpu.regs[3],
                cpu.regs[4],
                cpu.regs[5],
                cpu.regs[6],
                cpu.regs[7]
            );
        } else {
            eprintln!();
        }
        match step {
            Ok(()) => {}
            Err(CpuError::Halted) => return Ok(()),
            Err(e) => return Err(e),
        }
    }
}
