//! Every single wrong, missing and extra letter at every place of a strand,
//! one at a time. SIMULATED.
//!
//! `edits STRAND.dna [first place] [step]`; run several with a step to share
//! the work between processes.

use helix_dense::read_strand;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let dna = std::fs::read_to_string(&args[0]).expect("strand file");
    let dna = dna.trim();
    let number = |i: usize| args.get(i).map(|a| a.parse::<usize>().expect("a number"));
    let (first, step) = (number(1).unwrap_or(0), number(2).unwrap_or(1));
    let truth = read_strand(&[dna])
        .expect("an undamaged dense strand")
        .program;
    // Repaired, refused, silently wrong; for wrong, missing and extra letters.
    let mut count = [[0usize; 3]; 3];
    for i in (first..dna.len()).step_by(step) {
        let (before, after) = (&dna[..i], &dna[i + 1..]);
        let mut reads = vec![(1, format!("{before}{after}"))];
        for l in ["A", "C", "G", "T"] {
            reads.push((2, format!("{before}{l}{}", &dna[i..])));
            if l != &dna[i..=i] {
                reads.push((0, format!("{before}{l}{after}")));
            }
        }
        for (kind, read) in reads {
            let end = match read_strand(&[read]) {
                Ok(r) if r.program == truth => 0,
                Err(_) => 1,
                Ok(_) => 2,
            };
            count[kind][end] += 1;
            if end > 0 {
                println!("place {i}: {}", ["", "refused", "SILENTLY WRONG"][end]);
            }
        }
    }
    println!(
        "SIMULATED single edits, places {first}, {}, ... of {}",
        first + step,
        dna.len()
    );
    for (name, [good, refused, wrong]) in ["wrong", "missing", "extra"].iter().zip(count) {
        println!("{name:8} letter: {good} repaired, {refused} refused, {wrong} silently wrong");
    }
}
