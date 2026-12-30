//! Reads to program.

use crate::align::{fit, score, Rates, SoftRead, PAD, UNKNOWN};
use crate::consensus::{align, join, Words};
use crate::gf4::mul;
use crate::layout::{
    split, Layout, Role, BLOCK, CRC_BYTES, GROUP_LETTERS, LEVELS, MASKS, MAX_GROUPS,
};
use crate::ldpc::{best, exp, level as level_logs, ln, to_probs, Code, Decoder, Logs};
use crate::payload::DenseProgram;
use crate::writer::{checksum, to_text};
use std::rc::Rc;
use thiserror::Error;

/// Band width while the read's place is still unknown, and afterwards.
const WIDE: usize = 160;
const NARROW: usize = 72;
/// Reads used at most; more add time, not certainty.
const MAX_READS: usize = 64;
/// Rounds of belief propagation in one try.
const SWEEPS: usize = 40;
/// Rounds of aligning again with what the code has found so far.
const ROUNDS: usize = 30;
/// The same, while there are more reads to add.
const SHORT_ROUNDS: usize = 4;
/// Rounds of belief propagation between two alignments.
const FEW_SWEEPS: usize = 3;
/// Rounds between two attempts to work out the open letters exactly.
const SOLVE_EVERY: usize = 5;
/// How much better than chance (in nats) the marker letters must fit.
const MARKER_SCORE: f32 = 8.0;
/// Letters at the start of the strand in which the marker letters are tried.
const MARKER_LETTERS: usize = 1240;
/// Share of a read's 10-letter words that the first read must have too.
const SHARED_WORDS: f32 = 0.08;
/// Whole words tried against the checksum in one call, at most. With a 32-bit
/// checksum the chance that a wrong word passes is then below 1 in 8 million.
const MAX_CHECKS: usize = 512;

/// A program read back from a strand.
#[derive(Debug, Clone, PartialEq)]
pub struct Reading {
    /// Exactly what was written.
    pub program: DenseProgram,
    pub report: ReadReport,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ReadReport {
    /// The repaired strand, without primers, in the direction it was written.
    pub strand: String,
    /// Protection level found on the strand.
    pub level: usize,
    /// Reads given, and reads used until the strand was repaired.
    pub reads_given: usize,
    pub reads_used: usize,
    /// For every read used: whether it was turned around, and the share of
    /// letters that were wrong, missing or extra (an estimate).
    pub used: Vec<(bool, f32)>,
}

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ReadError {
    #[error("no reads were given")]
    NoReads,
    #[error("read {read} holds '{letter}', which is not A, C, G, T or N")]
    BadLetter { read: usize, letter: char },
    #[error("no read has the length of a dense strand and its marker letters")]
    NotAStrand,
    #[error("too much damage: the letters could not be repaired and nothing was returned")]
    Damaged,
}

struct Strand {
    layout: Layout,
    /// What the format alone says about each letter.
    fixed: Vec<[f32; 4]>,
}

/// Read a program back. Each read is a string of A, C, G, T (or N for an
/// unknown letter) in either direction; letters may be wrong, missing or
/// extra, and up to 25 may be missing at each end.
pub fn read_strand<S: AsRef<str>>(reads: &[S]) -> Result<Reading, ReadError> {
    if reads.is_empty() {
        return Err(ReadError::NoReads);
    }
    let mut parsed = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        parsed.push(parse(r.as_ref()).map_err(|letter| ReadError::BadLetter { read: i, letter })?);
    }
    let mut checks = 0;
    for groups in lengths(&parsed) {
        match read_at_length(groups, &parsed, &mut checks) {
            Ok(mut reading) => {
                reading.report.reads_given = reads.len();
                return Ok(reading);
            }
            Err(ReadError::NotAStrand) => {}
            Err(e) => return Err(e),
        }
    }
    Err(ReadError::NotAStrand)
}

fn parse(text: &str) -> Result<Vec<u8>, char> {
    text.trim()
        .chars()
        .map(|c| match c {
            'A' | 'a' => Ok(0),
            'C' | 'c' => Ok(1),
            'G' | 'g' => Ok(2),
            'T' | 't' => Ok(3),
            'N' | 'n' => Ok(UNKNOWN),
            c => Err(c),
        })
        .collect()
}

/// Whether a read of `n` letters can be a damaged strand of `groups` groups.
fn length_fits(n: usize, groups: usize) -> bool {
    let len = groups * GROUP_LETTERS;
    let slack = PAD * 3 / 2 + len / 20;
    n + slack >= len && n <= len + slack
}

/// Strand lengths worth trying, in groups, the most common one first.
fn lengths(reads: &[Vec<u8>]) -> Vec<usize> {
    let mut votes: Vec<(usize, usize, usize)> = (1..=MAX_GROUPS)
        .map(|g| {
            let len = g * GROUP_LETTERS;
            let fitting = reads.iter().filter(|r| length_fits(r.len(), g));
            let off: usize = fitting.clone().map(|r| r.len().abs_diff(len)).sum();
            let n = fitting.count();
            (n, off / n.max(1), g)
        })
        .filter(|v| v.0 > 0)
        .collect();
    votes.sort_by_key(|&(n, off, g)| (std::cmp::Reverse(n), off, g));
    votes.into_iter().map(|v| v.2).take(4).collect()
}

fn turn(read: &[u8]) -> Vec<u8> {
    read.iter()
        .rev()
        .map(|&l| if l < 4 { 3 - l } else { l })
        .collect()
}

impl Strand {
    fn new(groups: usize) -> Self {
        let layout = Layout::new(groups);
        let fixed = (0..layout.len())
            .map(|p| match layout.role[p] {
                Role::Marker => {
                    let mut q = [0.0; 4];
                    q[layout.base[p] as usize] = 1.0;
                    q
                }
                _ => [0.25; 4],
            })
            .collect();
        Self { layout, fixed }
    }
}

fn read_at_length(
    groups: usize,
    parsed: &[Vec<u8>],
    checks: &mut usize,
) -> Result<Reading, ReadError> {
    let strand = Strand::new(groups);
    let reads = orient(&strand, parsed);
    if reads.is_empty() {
        return Err(ReadError::NotAStrand);
    }
    let mut solver = Solver {
        strand: &strand,
        codes: Vec::new(),
        checks,
    };
    // Few reads are quick and usually enough. More are used when they are not.
    let mut used = 0;
    for most in [3, 8, 20, MAX_READS] {
        let n = reads.len().min(most);
        if n == used {
            break;
        }
        used = n;
        let rounds = if n == reads.len() {
            ROUNDS
        } else {
            SHORT_ROUNDS
        };
        if let Some(found) = solver.repair(&reads[..n], rounds) {
            return Ok(finish(found, &reads[..n]));
        }
    }
    Err(ReadError::Damaged)
}

/// Turn all reads the same way round, the way the strand was written. Reads
/// that do not belong to the strand are dropped.
fn orient(strand: &Strand, parsed: &[Vec<u8>]) -> Vec<(bool, Vec<u8>)> {
    let fitting = parsed
        .iter()
        .filter(|r| length_fits(r.len(), strand.layout.groups));
    // The marker letters tell for a few reads; the best of them leads.
    let mut leaders: Vec<(f32, usize, bool, Vec<u8>)> = Vec::new();
    let whole = strand.fixed.len();
    let tries = [whole.min(MARKER_LETTERS), whole]
        .into_iter()
        .flat_map(|known| {
            fitting
                .clone()
                .take(MAX_READS)
                .enumerate()
                .map(move |r| (known, r))
        });
    for (known, (i, r)) in tries {
        for (turned, letters) in [(false, r.clone()), (true, turn(r))] {
            let soft = SoftRead::single(&letters, Rates::START);
            let fit = score(&strand.fixed[..known], &soft, WIDE);
            if fit > MARKER_SCORE {
                leaders.push((fit, i, turned, letters));
            }
        }
        // Look at the whole strand only if its start tells nothing.
        let last = i + 1 == fitting.clone().take(MAX_READS).count();
        if leaders.len() >= 3 || (last && !leaders.is_empty()) {
            break;
        }
    }
    leaders.sort_by(|a, b| b.0.total_cmp(&a.0));
    let Some((_, first, turned, letters)) = leaders.into_iter().next() else {
        return Vec::new();
    };
    // The others follow the leader, by the short words they share with it.
    let words = Words::new(&letters);
    let mut out = vec![(turned, letters)];
    for (i, r) in fitting.enumerate() {
        if i == first || out.len() >= MAX_READS {
            continue;
        }
        let back = turn(r);
        let (a, b) = (words.shared(r), words.shared(&back));
        if a.max(b) > SHARED_WORDS {
            out.push(if a >= b {
                (false, r.clone())
            } else {
                (true, back)
            });
        }
    }
    out
}

fn finish(found: Found, reads: &[(bool, Vec<u8>)]) -> Reading {
    Reading {
        report: ReadReport {
            strand: to_text(&found.letters),
            level: found.level,
            reads_given: reads.len(),
            reads_used: reads.len(),
            used: reads
                .iter()
                .map(|(turned, r)| {
                    let share = align(&found.letters, r).map_or(1.0, |p| p.error_share());
                    (*turned, share)
                })
                .collect(),
        },
        program: found.program,
    }
}

struct Found {
    program: DenseProgram,
    level: usize,
    letters: Vec<u8>,
}

/// Joins what the reads say with what the code knows.
struct Solver<'a> {
    strand: &'a Strand,
    codes: Vec<(usize, Rc<Code>)>,
    checks: &'a mut usize,
}

/// Belief propagation for one protection level.
struct Attempt {
    level: usize,
    k: usize,
    code: Rc<Code>,
    decoder: Decoder,
    masks: Vec<[f32; MASKS]>,
}

impl Solver<'_> {
    fn repair(&mut self, reads: &[(bool, Vec<u8>)], rounds: usize) -> Option<Found> {
        let letters: Vec<&[u8]> = reads.iter().map(|r| r.1.as_slice()).collect();
        let alone = letters.len() == 1;
        let mut soft = if alone {
            SoftRead::single(letters[0], Rates::START)
        } else {
            // The chance that all reads miss the same letter.
            let missing = [0.01, 0.0015, 0.0006][letters.len().min(3) - 1];
            SoftRead::new(join(&letters), missing)
        };
        let mut now = fit(&self.strand.fixed, &soft, WIDE, None)?;
        // Straight away, at every level the header letters allow.
        let levels = self.levels(&now.says);
        for &level in &levels {
            let mut attempt = self.attempt(level);
            let mut found = self
                .sweep(&mut attempt, &now.says, SWEEPS)
                .or_else(|| self.solve(&attempt, &now.says));
            if found.is_none() {
                if let Some(better) = self.correct_seeds(&attempt.code, &now.says) {
                    attempt = self.attempt(level);
                    found = self
                        .sweep(&mut attempt, &better, SWEEPS)
                        .or_else(|| self.solve(&attempt, &better));
                }
            }
            if found.is_some() {
                return found;
            }
        }
        // Then back and forth: letters the code has found help to place the
        // missing and extra ones, and the other way round.
        let mut attempt = self.attempt(*levels.first()?);
        self.sweep(&mut attempt, &now.says, FEW_SWEEPS);
        let (mut sure, mut still) = (0.0f32, 0);
        for round in 1..=rounds {
            // Stop when nothing changes any more.
            let new: f32 = now.says.iter().map(certainty).sum();
            still = if (new - sure).abs() < 0.5 {
                still + 1
            } else {
                0
            };
            sure = new;
            if still == 3 {
                break;
            }
            if alone {
                soft = SoftRead::single(letters[0], now.rates);
            }
            let prior = self.prior(&attempt, &now.says);
            now = fit(&prior, &soft, NARROW, Some(&now.path))?;
            if let Some(better) = self.correct_seeds(&attempt.code, &now.says) {
                now.says = better;
            }
            let mut found = self.sweep(&mut attempt, &now.says, FEW_SWEEPS);
            if found.is_none() && round % SOLVE_EVERY == 0 {
                found = self.solve(&attempt, &now.says);
            }
            if found.is_some() {
                return found;
            }
        }
        self.solve(&attempt, &now.says)
    }

    /// The levels that the header letters allow, the most likely first.
    fn levels(&self, seen: &[Logs]) -> Vec<usize> {
        let layout = &self.strand.layout;
        let mut votes = [[0.0f32; 4]; 2];
        for (p, l) in seen.iter().enumerate() {
            if let Role::Header(h) = layout.role[p] {
                for a in 0..4u8 {
                    votes[h as usize][a as usize] += l[(a ^ layout.base[p]) as usize];
                }
            }
        }
        let vote = |l: usize| votes[0][digit(l, 0) as usize] + votes[1][digit(l, 1) as usize];
        let mut levels: Vec<usize> = (0..LEVELS).collect();
        levels.sort_by(|&a, &b| vote(b).total_cmp(&vote(a)));
        let top = vote(levels[0]);
        levels.retain(|&l| top - vote(l) < 9.0);
        levels
    }

    fn attempt(&mut self, level: usize) -> Attempt {
        let layout = &self.strand.layout;
        let (k, m) = split(layout.groups, level);
        let code = match self.codes.iter().find(|c| c.0 == level) {
            Some(c) => c.1.clone(),
            None => {
                let code = Rc::new(Code::new(k, m));
                self.codes.push((level, code.clone()));
                code
            }
        };
        Attempt {
            level,
            k,
            decoder: Decoder::new(code.clone()),
            code,
            masks: vec![[0.0; MASKS]; layout.blocks()],
        }
    }

    /// Belief propagation with what the reads say now.
    fn sweep(&mut self, a: &mut Attempt, seen: &[Logs], sweeps: usize) -> Option<Found> {
        let layout = &self.strand.layout;
        let mut open = vec![true; layout.blocks()];
        for _ in 0..sweeps {
            for b in 0..layout.blocks() {
                if open[b] {
                    open[b] = !settle_block(layout, seen, &mut a.decoder, b, &mut a.masks[b]);
                }
            }
            a.decoder.sweep();
            if let Some(word) = a.decoder.codeword() {
                return self.check(a, seen, &word);
            }
        }
        None
    }

    /// One wrong seed letter gives a whole block the wrong mask, and then its
    /// letters agree on something wrong, which belief propagation may not get
    /// out of. So count how many checks fail for every other mask of every
    /// block; the right one makes the number collapse. Returns `seen` with the
    /// seed letters corrected, if there is anything to correct.
    fn correct_seeds(&self, code: &Code, seen: &[Logs]) -> Option<Vec<Logs>> {
        let layout = &self.strand.layout;
        let mut masks: Vec<usize> = (0..layout.blocks())
            .map(|b| {
                let mut chance = [0.0; MASKS];
                for p in b * BLOCK..(b + 1) * BLOCK {
                    if let Role::Seed(h) = layout.role[p] {
                        for (z, c) in chance.iter_mut().enumerate() {
                            *c += seen[p][(digit(z, h) ^ layout.base[p]) as usize];
                        }
                    }
                }
                likeliest(&chance)
            })
            .collect();
        let mut word = vec![0; layout.len()];
        for (p, l) in seen.iter().enumerate() {
            if let Role::Code(i) = layout.role[p] {
                word[i as usize] = best(l) ^ layout.base[p] ^ layout.mask[p][masks[p / BLOCK]];
            }
        }
        let columns = code.columns();
        let mut errors = code.errors(&word);
        // Chance alone does not change the count by this much.
        let enough = 4.0 * (errors.len() as f32 * 0.1875).sqrt();
        let mut changed = Vec::new();
        let checks = errors.len();
        // Effect on each check of giving block `b` the mask `z`.
        let effect = |b: usize, from: usize, z: usize| -> Vec<u8> {
            let mut effect = vec![0; checks];
            for p in b * BLOCK..(b + 1) * BLOCK {
                if let Role::Code(i) = layout.role[p] {
                    let d = layout.mask[p][from] ^ layout.mask[p][z];
                    for &(c, h) in &columns[i as usize] {
                        effect[c as usize] ^= mul(h, d);
                    }
                }
            }
            effect
        };
        while changed.len() < layout.blocks() {
            let mut top: Option<(i32, usize, usize, Vec<u8>)> = None;
            for b in (0..layout.blocks()).filter(|b| !changed.contains(b)) {
                for z in (0..MASKS).filter(|&z| z != masks[b]) {
                    let e = effect(b, masks[b], z);
                    let gain = errors
                        .iter()
                        .zip(&e)
                        .map(|(&old, &x)| i32::from(old != 0) - i32::from(old ^ x != 0));
                    let gain: i32 = gain.sum();
                    if top.as_ref().is_none_or(|t| gain > t.0) {
                        top = Some((gain, b, z, e));
                    }
                }
            }
            let Some((gain, b, z, e)) = top else { break };
            if (gain as f32) < enough {
                break;
            }
            for (x, y) in errors.iter_mut().zip(e) {
                *x ^= y;
            }
            masks[b] = z;
            changed.push(b);
        }
        if changed.is_empty() {
            return None;
        }
        let mut seen = seen.to_vec();
        for b in changed {
            for (p, l) in seen.iter_mut().enumerate().skip(b * BLOCK).take(BLOCK) {
                if let Role::Seed(h) = layout.role[p] {
                    *l = [-12.0; 4];
                    l[(digit(masks[b], h) ^ layout.base[p]) as usize] = 0.0;
                }
            }
        }
        Some(seen)
    }

    /// The last resort: work out the least certain letters exactly.
    fn solve(&mut self, a: &Attempt, seen: &[Logs]) -> Option<Found> {
        let word = a.decoder.solve()?;
        self.check(a, seen, &word)
    }

    /// Accept a word if its checksum is right.
    fn check(&mut self, a: &Attempt, seen: &[Logs], word: &[u8]) -> Option<Found> {
        if *self.checks >= MAX_CHECKS {
            return None;
        }
        *self.checks += 1;
        let layout = &self.strand.layout;
        accept(&word[..a.k], layout.groups, a.level).map(|program| Found {
            program,
            level: a.level,
            letters: rebuild(layout, seen, word, a.level),
        })
    }

    /// What format and code together say about each letter, reads left out.
    fn prior(&self, a: &Attempt, seen: &[Logs]) -> Vec<[f32; 4]> {
        let layout = &self.strand.layout;
        let place = |p: usize| {
            let base = layout.base[p];
            let mut q = [1e-6f32; 4];
            match layout.role[p] {
                Role::Marker => return self.strand.fixed[p],
                Role::Seed(h) => {
                    // Without what the reads say about this very letter.
                    let without: [f32; MASKS] = std::array::from_fn(|z| {
                        a.masks[p / BLOCK][z] - seen[p][(digit(z, h) ^ base) as usize]
                    });
                    for (z, x) in shares(&without).into_iter().enumerate() {
                        q[(digit(z, h) ^ base) as usize] += x;
                    }
                }
                Role::Header(h) => q[(digit(a.level, h) ^ base) as usize] += 1.0,
                Role::Code(i) => {
                    let known = to_probs(&a.decoder.checks_say(i as usize));
                    let masks = shares(&a.masks[p / BLOCK]);
                    for (s, shift) in masks.iter().zip(layout.mask[p]) {
                        for x in 0..4u8 {
                            q[(x ^ base ^ shift) as usize] += s * known[x as usize];
                        }
                    }
                }
            }
            let sum: f32 = q.iter().sum();
            q.map(|x| x / sum * 0.9996 + 0.0001)
        };
        (0..layout.len()).map(place).collect()
    }
}

/// The checksum decides, and the bits must be exactly what the writer makes.
fn accept(info: &[u8], groups: usize, level: usize) -> Option<DenseProgram> {
    let bytes: Vec<u8> = info
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| c.iter().fold(0, |b, &l| b << 2 | l))
        .collect();
    let (body, sum) = bytes.split_at(bytes.len() - CRC_BYTES);
    if checksum(groups, level, body) != sum {
        return None;
    }
    DenseProgram::unpack(body).ok()
}

/// The whole strand: the codeword under the mask of each block that agrees
/// best with the reads.
fn rebuild(layout: &Layout, seen: &[Logs], word: &[u8], level: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(layout.len());
    for block in 0..layout.blocks() {
        let places = || block * BLOCK..(block + 1) * BLOCK;
        let agree = std::array::from_fn(|z| {
            places()
                .map(|p| seen[p][layout.letter(p, word, level, z) as usize])
                .sum()
        });
        let mask = likeliest(&agree);
        out.extend(places().map(|p| layout.letter(p, word, level, mask)));
    }
    out
}

/// The first (0) or second (1) base-4 digit of a number below 16.
fn digit(z: usize, which: u8) -> u8 {
    [z >> 2, z & 3][usize::from(which & 1)] as u8
}

/// Probabilities from log-likelihoods.
fn shares(logs: &[f32; MASKS]) -> [f32; MASKS] {
    let top = logs.iter().copied().fold(f32::MIN, f32::max);
    let e = logs.map(|x| exp(x - top));
    let sum: f32 = e.iter().sum();
    e.map(|x| x / sum)
}

/// The chance of the most likely letter.
fn certainty(logs: &Logs) -> f32 {
    to_probs(logs).into_iter().fold(0.0, f32::max)
}

fn likeliest(logs: &[f32; MASKS]) -> usize {
    (0..MASKS).fold(0, |b, z| if logs[z] > logs[b] { z } else { b })
}

/// Work out a block's mask from its seed letters and the code, and tell the
/// code what the reads say about the block's letters. True once the mask is
/// certain.
fn settle_block(
    layout: &Layout,
    seen: &[Logs],
    d: &mut Decoder,
    block: usize,
    mask: &mut [f32; MASKS],
) -> bool {
    struct Slot {
        place: usize,
        index: usize,
        read: [f32; 4],
        agree: [f32; 4],
    }
    let mut slots: Vec<Slot> = Vec::with_capacity(BLOCK);
    let mut chance = [0.0f32; MASKS];
    for p in block * BLOCK..(block + 1) * BLOCK {
        match layout.role[p] {
            Role::Seed(h) => {
                for (z, c) in chance.iter_mut().enumerate() {
                    *c += seen[p][(digit(z, h) ^ layout.base[p]) as usize];
                }
            }
            Role::Code(i) => {
                let index = i as usize;
                let known = to_probs(&d.checks_say(index));
                let read = to_probs(&seen[p]);
                // How well what is read, shifted by 0 to 3, joins what is known.
                let mut agree = [0.0f32; 4];
                for shift in 0..4u8 {
                    let sum: f32 = (0..4u8)
                        .map(|a| known[a as usize] * read[(a ^ shift ^ layout.base[p]) as usize])
                        .sum();
                    agree[shift as usize] = ln(sum.max(1e-9));
                }
                for (c, shift) in chance.iter_mut().zip(layout.mask[p]) {
                    *c += agree[shift as usize];
                }
                slots.push(Slot {
                    place: p,
                    index,
                    read,
                    agree,
                });
            }
            _ => {}
        }
    }
    let first = likeliest(&chance);
    let sure = (0..MASKS).all(|z| z == first || chance[first] - chance[z] > 14.0);
    for slot in slots {
        // The mask as judged without this letter.
        let shifts = layout.mask[slot.place];
        let s = shares(&std::array::from_fn(|z| {
            chance[z] - slot.agree[shifts[z] as usize]
        }));
        let mut by_shift = [0.0f32; 4];
        for (s, shift) in s.iter().zip(shifts) {
            by_shift[shift as usize] += s;
        }
        let mut q = [1e-9f32; 4];
        for shift in 0..4u8 {
            for a in 0..4u8 {
                q[a as usize] += by_shift[shift as usize]
                    * slot.read[(a ^ shift ^ layout.base[slot.place]) as usize];
            }
        }
        let mut l = q.map(ln);
        level_logs(&mut l);
        d.set_channel(slot.index, l);
    }
    *mask = chance;
    sure
}
