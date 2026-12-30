//! `.hx` source to a dense strand, and from there to a running program.

use helix_asm::{assemble_dense, parse_weights, Assembler, DenseError};
use helix_dense::channel::{Channel, Mix};
use helix_dense::WriteOptions;
use helix_vm::cpu::{MAX_INSTRUCTIONS, MAX_INSTRUCTIONS_DENSE};
use helix_vm::{CpuError, LoadError, ProgramLoader};

fn example(name: &str) -> String {
    let path = format!("{}/../examples/{name}.hx", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(path).unwrap()
}

#[test]
fn examples_end_the_same_from_a_dense_strand() {
    for name in ["gcd", "fibonacci", "sum_array", "bubble_sort"] {
        let source = example(name);
        let usual = Assembler::default().assemble(&source).unwrap();
        let usual = ProgramLoader::new(Default::default())
            .from_dna_string(&usual.dna)
            .unwrap()
            .run_on(&[], MAX_INSTRUCTIONS)
            .unwrap();
        let (_, strand) = assemble_dense(&source, None, &WriteOptions::default()).unwrap();
        let (program, _) = ProgramLoader::from_dense_reads(&[&strand.dna]).unwrap();
        let dense = program.run_on(&[], MAX_INSTRUCTIONS).unwrap();
        assert_eq!(dense.regs, usual.regs, "{name}");
        assert_eq!(
            dense.memory.read_range(0, 1024),
            usual.memory.read_range(0, 1024),
            "{name}"
        );
    }
}

/// Adds up input * weight for four inputs, two results; R1 = the larger one.
const TINY: &str = "
.memory 2048
 IMML R4, 4
 IMML R6, 232
 IMMH R6, 3       ; R6 = 1000, the weights
cell: ADD R2, R0, R0
 ADD R5, R0, R0
mac: LOAD R3, R5
 LOAD R7, R6
 MUL R3, R3, R7
 ADD R2, R2, R3
 INC R5, R5
 INC R6, R6
 CMP R5, R4
 BNE mac
 PUSH R2
 IMML R7, 240
 IMMH R7, 3       ; 1008, the end
 CMP R6, R7
 BNE cell
 POP R2
 POP R3
 CMP R2, R3
 BLT end
 INC R1, R0
end: HALT
";

#[test]
fn a_program_with_weights_runs_from_damaged_reads() {
    let weights = parse_weights("bits 4\nbase 1000\n 1 -2 3 -4\n -1 2 -3 4").unwrap();
    let (written, strand) = assemble_dense(TINY, Some(&weights), &WriteOptions::default()).unwrap();
    assert_eq!(written.memory_words, 2048);
    let mut c = Channel::new(8);
    let reads: Vec<String> = (0..5)
        .map(|_| c.damage(&strand.dna, 0.03, Mix::USUAL))
        .collect();
    let (program, report) = ProgramLoader::from_dense_reads(&reads).unwrap();
    assert_eq!(report.strand, strand.dna);
    for (input, answer) in [([9, 0, 9, 0], 0), ([0, 9, 0, 9], 1), ([1, 2, 3, 0], 0)] {
        let cpu = program.run_on(&input, MAX_INSTRUCTIONS).unwrap();
        assert_eq!(cpu.regs[1], answer, "{input:?}");
        assert_eq!(cpu.memory.size(), 2048);
    }
    assert!(matches!(
        program.run_on(&[1, 2, 3, 4], 20),
        Err(CpuError::InstructionLimit(20))
    ));
}

#[test]
fn refusals() {
    let w = parse_weights("bits 4\n1 2").unwrap();
    let both = assemble_dense(&example("sum_array"), Some(&w), &WriteOptions::default());
    assert!(matches!(both, Err(DenseError::TwoDataSections)));
    let wide = parse_weights("bits 2\n5").unwrap();
    let bad = assemble_dense("HALT", Some(&wide), &WriteOptions::default());
    assert!(matches!(bad, Err(DenseError::Write(_))));
    let noise = "ACGTTGCA".repeat(100);
    assert!(matches!(
        ProgramLoader::from_dense_reads(&[noise]),
        Err(LoadError::Dense(_))
    ));
}

/// The network in examples/digit-dna: its strand comes out the same every
/// time, reads back, and runs to its HALT. A blank picture has no digit, so
/// the answer itself says nothing here.
#[test]
fn the_digit_reader_example_matches_its_strands() {
    let folder = format!("{}/../examples/digit-dna", env!("CARGO_MANIFEST_DIR"));
    let file = |name: &str| std::fs::read_to_string(format!("{folder}/{name}")).unwrap();
    let weights = parse_weights(&file("digit.weights")).unwrap();
    let mut options = WriteOptions {
        letters: Some(4960),
        ..WriteOptions::default()
    };
    let (written, strand) = assemble_dense(&file("digit.hx"), Some(&weights), &options).unwrap();
    assert_eq!(strand.dna, file("digit.dna").trim());
    options.forward = "TGTGCAAGCGGAATTGGTTG".into();
    options.reverse = "GTGAACGCGAAGGCAATGTT".into();
    let (_, strand) = assemble_dense(&file("digit.hx"), Some(&weights), &options).unwrap();
    assert_eq!(strand.dna, file("digit-primers.dna").trim());
    assert_eq!(strand.dna.len(), 5000);

    let (program, report) = ProgramLoader::from_dense_reads(&[&strand.dna]).unwrap();
    assert_eq!(report.strand, file("digit.dna").trim());
    assert_eq!(program.data.len(), written.data.len());
    let cpu = program.run_on(&[0; 784], MAX_INSTRUCTIONS_DENSE).unwrap();
    assert!(cpu.regs[1] < 10);
    assert!(cpu.instr_count > MAX_INSTRUCTIONS);
}
