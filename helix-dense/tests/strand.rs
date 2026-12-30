//! Writing and reading whole strands. All damage here is simulated.

use helix_dense::channel::{reverse_complement, Channel, Mix};
use helix_dense::{
    capacity_bytes, read_strand, write_strand, DenseProgram, DenseStrand, ReadError, WriteError,
    WriteOptions, GROUP_LETTERS, LEVELS,
};
use helix_isa::{Base, DnaSequence, Instruction, Register};

fn program(values: usize, seed: u32) -> DenseProgram {
    let mut c = Channel::new(seed);
    DenseProgram {
        instructions: (0..40)
            .map(|i| Instruction::Imml(Register::R1, i * 6))
            .chain([Instruction::Halt])
            .collect(),
        data: (0..values).map(|_| c.below(16) as i16 - 8).collect(),
        // Without data these two are not stored.
        bits: if values == 0 { 1 } else { 4 },
        base: if values == 0 { 0 } else { 784 },
        memory_words: 4096,
    }
}

fn write(p: &DenseProgram, letters: Option<usize>) -> DenseStrand {
    let options = WriteOptions {
        letters,
        ..Default::default()
    };
    write_strand(p, &options).unwrap()
}

/// About 1,000 bytes on 4,960 letters.
fn full() -> (DenseProgram, DenseStrand) {
    let p = program(1810, 3);
    let s = write(&p, Some(4960));
    assert!(
        (980..=1000).contains(&s.payload_bytes),
        "{}",
        s.payload_bytes
    );
    (p, s)
}

/// Breaches of the four rules, also at the places that `helix-bio` skips.
fn breaches(dna: &str) -> usize {
    let bases: Vec<Base> = DnaSequence::parse(dna).unwrap().0;
    helix_bio::gc::scan(&bases).len()
        + helix_bio::homopolymer::scan(&bases).len()
        + helix_bio::repeats::scan(&bases).len()
        + helix_bio::structure::scan(&bases).len()
        + helix_bio::repeats::scan(&bases[1..]).len()
        + (1..10.min(bases.len()))
            .map(|i| helix_bio::gc::scan(&bases[i..]).len())
            .sum::<usize>()
}

#[test]
fn a_thousand_bytes_fit_4960_letters() {
    assert!((0..LEVELS).any(|l| capacity_bytes(20, l) >= 1000));
    let (p, s) = full();
    assert_eq!((s.dna.len(), s.letters), (4960, 4960));
    let r = read_strand(&[&s.dna]).unwrap();
    assert_eq!(r.program, p);
    assert_eq!(r.report.strand, s.dna);
    assert_eq!(r.report.level, s.level);
    assert_eq!(r.report.used, [(false, 0.0)]);
}

#[test]
fn strands_obey_the_sequence_rules_and_never_change() {
    for (values, seed) in [(0, 1), (30, 2), (300, 3), (900, 4), (1500, 5), (1810, 6)] {
        let p = program(values, seed);
        let s = write(&p, None);
        assert_eq!(s.letters % GROUP_LETTERS, 0);
        assert_eq!(breaches(&s.dna), 0, "{values} values");
        assert_eq!(write(&p, None), s);
        assert_eq!(read_strand(&[&s.dna]).unwrap().program, p);
    }
}

#[test]
fn plain_and_repetitive_data_obey_the_rules_too() {
    for value in [0, -1, 5, -8] {
        let p = DenseProgram {
            data: vec![value; 2000],
            ..program(1, 1)
        };
        let s = write(&p, Some(496));
        assert_eq!(breaches(&s.dna), 0);
        assert_eq!(read_strand(&[s.dna]).unwrap().program, p);
    }
}

#[test]
fn primers_are_checked_and_may_stay_on_the_read() {
    let p = program(200, 9);
    let options = WriteOptions {
        letters: None,
        forward: "ACACGACGCTCTTCCGATCT".into(),
        reverse: "AGATCGGAAGAGCACACGTC".into(),
    };
    let s = write_strand(&p, &options).unwrap();
    assert!(s.dna.starts_with(&options.forward) && s.dna.ends_with(&options.reverse));
    assert_eq!(s.dna.len(), s.letters + 40);
    assert_eq!(breaches(&s.dna), 0);
    let r = read_strand(&[&s.dna]).unwrap();
    assert_eq!(r.program, p);
    assert_eq!(r.report.strand, s.dna[20..20 + s.letters]);
}

#[test]
fn more_room_gives_more_protection() {
    let p = program(500, 2);
    let mut last = 0;
    for letters in [1736, 1984, 2480] {
        let s = write(&p, Some(letters));
        assert!(s.level > last);
        last = s.level;
    }
}

#[test]
fn bad_requests_are_refused() {
    let p = program(1810, 3);
    let ask = |letters, forward: &str| {
        let options = WriteOptions {
            letters,
            forward: forward.into(),
            ..Default::default()
        };
        write_strand(&p, &options)
    };
    assert_eq!(ask(Some(5000), ""), Err(WriteError::BadLength(5000)));
    assert_eq!(ask(Some(0), ""), Err(WriteError::BadLength(0)));
    assert_eq!(
        ask(Some(248 * 41), ""),
        Err(WriteError::BadLength(248 * 41))
    );
    assert!(matches!(
        ask(Some(2480), ""),
        Err(WriteError::TooLarge { .. })
    ));
    assert_eq!(ask(None, "ACGX"), Err(WriteError::BadPrimer('X')));
    assert!(matches!(ask(None, "AAAAAAAA"), Err(WriteError::Rules(_))));
}

/// Every wrong, missing and extra letter at place `i`.
fn single_edits(dna: &str, i: usize) -> Vec<String> {
    let mut out = vec![format!("{}{}", &dna[..i], &dna[i + 1..])];
    for l in ["A", "C", "G", "T"] {
        out.push(format!("{}{l}{}", &dna[..i], &dna[i..]));
        if &dna[i..=i] != l {
            out.push(format!("{}{l}{}", &dna[..i], &dna[i + 1..]));
        }
    }
    out
}

/// All places near the first seed and header letters, then every seventh.
#[test]
fn single_edits_of_a_short_strand_are_repaired() {
    let p = program(0, 1);
    let s = write(&p, None);
    assert!(s.dna.len() <= 3 * GROUP_LETTERS);
    for i in (0..70).chain((70..s.dna.len()).step_by(7)) {
        for read in single_edits(&s.dna, i) {
            let r = read_strand(&[&read]).unwrap_or_else(|e| panic!("{i}: {e}"));
            assert_eq!(r.program, p);
        }
    }
}

/// The complete list of places is run by `examples/edits.rs`.
#[test]
fn single_edits_of_a_full_strand_are_repaired_also_when_cut_and_turned() {
    let (p, s) = full();
    for i in (0..s.dna.len()).step_by(331) {
        for read in single_edits(&s.dna, i) {
            assert_eq!(read_strand(&[&read]).unwrap().program, p, "place {i}");
        }
    }
    for i in (30..s.dna.len() - 30).step_by(613) {
        for read in single_edits(&s.dna, i) {
            let cut = reverse_complement(&read[25..read.len() - 25]);
            let r = read_strand(&[&cut]).unwrap();
            assert_eq!(r.program, p, "place {i}, cut");
            assert!(r.report.used[0].0, "read was turned around");
        }
    }
}

/// A wrong seed letter gives 113 letters the wrong mask. With little parity,
/// belief propagation alone does not get out of that.
#[test]
fn wrong_seed_letters_are_repaired_with_little_parity() {
    let p = program(2000, 12);
    let s = write(&p, Some(4960));
    assert!(s.parity_letters < 200, "{}", s.parity_letters);
    for place in (0..s.dna.len()).step_by(62 * 3) {
        for read in single_edits(&s.dna, place) {
            assert_eq!(read_strand(&[read]).unwrap().program, p, "{place}");
        }
    }
}

#[test]
fn several_damaged_reads_repair_each_other() {
    let (p, s) = full();
    let mut c = Channel::new(11);
    for (reads, rate) in [(1, 0.005), (3, 0.03), (6, 0.05), (12, 0.06)] {
        let reads: Vec<String> = (0..reads)
            .map(|n| {
                let r = c.damage(&s.dna, rate, Mix::USUAL);
                let r = c.trim(&r, 25);
                if n % 2 == 1 {
                    reverse_complement(&r)
                } else {
                    r
                }
            })
            .collect();
        let r = read_strand(&reads).unwrap_or_else(|e| panic!("{} at {rate}: {e}", reads.len()));
        assert_eq!(r.program, p);
        assert_eq!(r.report.strand, s.dna);
    }
}

#[test]
fn foreign_reads_are_ignored() {
    let (p, s) = full();
    let other = write(&program(1810, 99), Some(4960));
    let mut c = Channel::new(5);
    let noise: String = (0..4950).map(|_| c.letter() as char).collect();
    let reads = [
        noise.clone(),
        c.damage(&s.dna, 0.02, Mix::USUAL),
        "ACGT".into(),
        c.damage(&s.dna, 0.02, Mix::USUAL),
        noise,
        c.damage(&s.dna, 0.02, Mix::USUAL),
        String::new(),
    ];
    assert_eq!(read_strand(&reads).unwrap().program, p);
    // Reads of two strands: one of the two, never a mixture.
    let two = [s.dna.clone(), other.dna.clone()];
    assert_eq!(read_strand(&two).unwrap().report.strand.len(), 4960);
}

#[test]
fn unknown_letters_are_filled_in() {
    let (p, s) = full();
    let mut read: Vec<char> = s.dna.chars().collect();
    for i in (50..4900).step_by(50) {
        read[i] = 'N';
    }
    let read: String = read.into_iter().collect();
    assert_eq!(read_strand(&[read]).unwrap().program, p);
}

#[test]
fn hopeless_reads_are_refused_never_wrong() {
    let none: [&str; 0] = [];
    assert_eq!(read_strand(&none), Err(ReadError::NoReads));
    assert_eq!(
        read_strand(&["ACG-T"]),
        Err(ReadError::BadLetter {
            read: 0,
            letter: '-'
        })
    );
    for text in ["", "N", "ACGT", "é"] {
        assert!(read_strand(&[text]).is_err());
    }
    let (p, s) = full();
    let mut c = Channel::new(21);
    for n in [1, 100, 247, 248, 300, 1000, 2500, 4900, 9920, 12_000] {
        let noise: String = (0..n).map(|_| c.letter() as char).collect();
        assert!(read_strand(&[&noise]).is_err(), "{n} random letters");
        assert!(read_strand(&["A".repeat(n)]).is_err());
        assert!(read_strand(&["N".repeat(n)]).is_err());
        assert!(read_strand(&["ACGT".repeat(n / 4)]).is_err());
    }
    assert!(read_strand(&[&s.dna[..2500]]).is_err());
    for rate in [0.05, 0.1, 0.3] {
        let read = c.damage(&s.dna, rate, Mix::USUAL);
        match read_strand(&[read]) {
            Ok(r) => assert_eq!(r.program, p),
            Err(e) => assert!(matches!(e, ReadError::Damaged | ReadError::NotAStrand)),
        }
    }
}

/// The strand printed in SPEC.md, section 14.8. If this fails, the format has
/// changed and old strands can no longer be read.
#[test]
fn the_format_has_not_changed() {
    use Register::{R1, R2};
    let p = DenseProgram {
        instructions: vec![
            Instruction::Imml(R1, 5),
            Instruction::Load(R2, R1),
            Instruction::Add(R1, R1, R2),
            Instruction::Halt,
        ],
        data: vec![2, -1, 0, 3],
        bits: 3,
        base: 5,
        memory_words: 1024,
    };
    let dna = concat!(
        "TCCGAGGATGTTGCCCTGGCAACGGCAGAACGCTTTCCCAGCGGCAATAGCGACTCACGGTG",
        "TCAATGGAATTACCGAGTTATGATAGAGGCACCGTTCAGTGCAGTTCCAGCCTTGTGCAGAT",
        "CTGAAATCAGAACAATCCATATACCGCAACACTTGGCCGACGGAGTAATAGCAACCACGTCC",
        "AATAACTAGACGGATCAACTGAGGCACAATTCGGAGTCAATCTAACTGGCGTCGACTATAGA",
    );
    assert_eq!(write(&p, Some(248)).dna, dna);
    assert_eq!(read_strand(&[dna]).unwrap().program, p);
}
