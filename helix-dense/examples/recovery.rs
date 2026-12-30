//! How often a dense strand is read back from damaged reads. SIMULATED: no DNA
//! is involved.
//!
//! ```text
//! recovery STRAND.dna [trials] [seed]             letters damaged independently
//! recovery STRAND.dna [trials] [seed] DATASET     error patterns of real reads
//! ```
//!
//! `STRAND.dna` is a strand without primers. DATASET is the folder of
//! github.com/microsoft/clustered-nanopore-reads-dataset: 110-letter strands
//! and their nanopore reads. Each read is aligned to its strand, and the
//! errors of randomly picked reads are laid end to end along the dense strand.
//! That keeps errors that come in groups, but loses their dependence on the
//! letters around them. Lower rates keep each error with a fixed chance.
//!
//! RATES and READS (comma-separated lists) replace the usual rows and columns.

use helix_dense::channel::{reverse_complement, Channel, Mix};
use helix_dense::{read_strand, ReadError};
use std::io::Write;

/// Errors of one real read against its 110-letter strand, per position: extra
/// letters before it, and what happened to it.
type Pattern = Vec<(Vec<u8>, Fate)>;

#[derive(Clone, Copy, PartialEq)]
enum Fate {
    Kept,
    Missing,
    /// Changed by this much in the order A, C, G, T.
    Wrong(u8),
}

fn code(c: u8) -> u8 {
    b"ACGT".iter().position(|&l| l == c).unwrap_or(0) as u8
}

fn pattern(strand: &[u8], read: &[u8]) -> (usize, Pattern) {
    let (n, m) = (strand.len(), read.len());
    let mut cost = vec![vec![0usize; m + 1]; n + 1];
    for i in 0..=n {
        for j in 0..=m {
            cost[i][j] = match (i, j) {
                (0, _) => j,
                (_, 0) => i,
                _ => (cost[i - 1][j - 1] + usize::from(strand[i - 1] != read[j - 1]))
                    .min(cost[i - 1][j] + 1)
                    .min(cost[i][j - 1] + 1),
            };
        }
    }
    let mut out = vec![(Vec::new(), Fate::Kept); n];
    let (mut i, mut j) = (n, m);
    while i > 0 {
        if j > 0 && cost[i][j] == cost[i][j - 1] + 1 {
            out[i - 1].0.insert(0, read[j - 1]);
            j -= 1;
        } else if j > 0
            && cost[i][j] == cost[i - 1][j - 1] + usize::from(strand[i - 1] != read[j - 1])
        {
            if strand[i - 1] != read[j - 1] {
                out[i - 1].1 = Fate::Wrong(code(strand[i - 1]) ^ code(read[j - 1]));
            }
            (i, j) = (i - 1, j - 1);
        } else {
            out[i - 1].1 = Fate::Missing;
            i -= 1;
        }
    }
    (cost[n][m], out)
}

/// Patterns of a sample of reads, and their mean error rate. Reads that differ
/// from their strand in more than a quarter of the letters are left out.
fn load(folder: &str, c: &mut Channel) -> (Vec<Pattern>, f64) {
    let read = |f: &str| std::fs::read_to_string(format!("{folder}/{f}")).expect("dataset file");
    let (centers, clusters) = (read("Centers.txt"), read("Clusters.txt"));
    let mut centers = centers.lines();
    let mut strand = "";
    let (mut out, mut errors, mut letters) = (Vec::new(), 0, 0);
    for line in clusters.lines() {
        if line.starts_with('=') {
            strand = centers.next().unwrap_or("");
        } else if c.below(20) == 0 && !strand.is_empty() {
            let (n, p) = pattern(strand.as_bytes(), line.as_bytes());
            if n * 4 <= strand.len() {
                errors += n;
                letters += strand.len();
                out.push(p);
            }
        }
    }
    (out, errors as f64 / letters as f64)
}

fn replay(dna: &str, patterns: &[Pattern], keep: f64, c: &mut Channel) -> String {
    let mut out = String::new();
    let kept = |c: &mut Channel| c.below(1_000_000) as f64 <= keep * 1e6;
    for piece in dna.as_bytes().chunks(110) {
        let p = &patterns[c.below(patterns.len())];
        for (&l, (extra, fate)) in piece.iter().zip(p) {
            for &x in extra {
                if kept(c) {
                    out.push(x as char);
                }
            }
            match fate {
                Fate::Missing if kept(c) => {}
                Fate::Wrong(d) if kept(c) => out.push(b"ACGT"[(code(l) ^ d) as usize] as char),
                _ => out.push(l as char),
            }
        }
    }
    out
}

fn list(name: &str, usual: &str) -> Vec<f64> {
    let text = std::env::var(name).unwrap_or_else(|_| usual.to_string());
    text.split(',')
        .map(|x| x.parse().expect("a number"))
        .collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let dna = std::fs::read_to_string(&args[0]).expect("strand file");
    let dna = dna.trim();
    let number = |i: usize, usual: u32| args.get(i).map_or(usual, |a| a.parse().expect("a number"));
    let (trials, seed) = (number(1, 100), number(2, 1));
    let truth = read_strand(&[dna]).expect("an undamaged dense strand");
    let mut c = Channel::new(seed);
    let real = args.get(3).map(|folder| load(folder, &mut c));
    match &real {
        Some((p, rate)) => println!(
            "SIMULATED, error patterns of {} real nanopore reads (natural rate {:.1}%)",
            p.len(),
            rate * 100.0
        ),
        None => println!("SIMULATED, independent errors: 40% wrong, 35% missing, 25% extra"),
    }
    println!(
        "{} letters with any primers, level {}; {trials} trials per cell, seed {seed}; up to 25 letters missing at each end, either direction",
        dna.len(),
        truth.report.level
    );
    println!("rate%  reads  repaired  refused  WRONG  ms/trial");
    for rate in list("RATES", "0.5,1,2,4,6") {
        for reads in list("READS", "1,3,5,10,20") {
            let (mut good, mut refused, mut wrong) = (0, 0, 0);
            let start = std::time::Instant::now();
            for _ in 0..trials {
                let reads: Vec<String> = (0..reads as usize)
                    .map(|_| {
                        let r = match &real {
                            Some((p, natural)) => replay(dna, p, rate / 100.0 / natural, &mut c),
                            None => c.damage(dna, rate / 100.0, Mix::USUAL),
                        };
                        let r = c.trim(&r, 25);
                        if c.below(2) == 0 {
                            reverse_complement(&r)
                        } else {
                            r
                        }
                    })
                    .collect();
                match read_strand(&reads) {
                    Ok(r) if r.program == truth.program => good += 1,
                    Ok(_) => wrong += 1,
                    Err(ReadError::Damaged | ReadError::NotAStrand) => refused += 1,
                    Err(e) => panic!("{e}"),
                }
            }
            let ms = start.elapsed().as_millis() / u128::from(trials.max(1));
            println!("{rate:5}  {reads:5}  {good:8}  {refused:7}  {wrong:5}  {ms:8}");
            std::io::stdout().flush().expect("output");
        }
    }
}
