//! Program to strand.

use crate::layout::{
    capacity_bytes, crc32, split, Layout, BLOCK, CRC_BYTES, GROUP_LETTERS, LEVELS, MASKS,
    MAX_GROUPS, MAX_LETTERS,
};
use crate::ldpc::Code;
use crate::payload::{DenseProgram, PayloadError};
use helix_isa::Base;
use thiserror::Error;

/// Protection the writer aims for when it may choose the length: 10/64 of the
/// code letters are parity, or 21/64 on strands of up to 10 groups, where one
/// damaged block is a large share of the whole.
const fn usual_level(groups: usize) -> usize {
    if groups <= 10 {
        13
    } else {
        9
    }
}

#[derive(Debug, Clone, Default)]
pub struct WriteOptions {
    /// Letters of the strand, primers not counted: a multiple of 248, at most
    /// 9,920. `None` picks the shortest strand with
    /// at least 15.6% parity, or 32.8% up to 2,480 letters.
    /// The strongest protection that fits the length is always used.
    pub letters: Option<usize>,
    /// Letters placed before the strand, such as a primer site. The sequence
    /// rules are checked across the joint.
    pub forward: String,
    /// Letters placed after the strand.
    pub reverse: String,
}

/// A finished strand.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DenseStrand {
    /// The letters to order, primers included.
    pub dna: String,
    /// Letters without the primers.
    pub letters: usize,
    /// Protection level, 0 to 15.
    pub level: usize,
    /// Bytes of program and data on the strand.
    pub payload_bytes: usize,
    /// Bytes that would have fitted at this length and level.
    pub capacity_bytes: usize,
    /// Letters of the strand that are parity.
    pub parity_letters: usize,
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum WriteError {
    #[error(transparent)]
    Payload(#[from] PayloadError),
    #[error("{payload} bytes do not fit {letters} letters, which hold at most {capacity}")]
    TooLarge {
        payload: usize,
        letters: usize,
        capacity: usize,
    },
    #[error(
        "strand length must be a multiple of {GROUP_LETTERS} letters up to {MAX_LETTERS}, not {0}"
    )]
    BadLength(usize),
    #[error("primer letters must be A, C, G or T, not '{0}'")]
    BadPrimer(char),
    #[error("no strand keeps the sequence rules near letter {0}")]
    Rules(usize),
}

/// Write `program` on a strand.
pub fn write_strand(
    program: &DenseProgram,
    options: &WriteOptions,
) -> Result<DenseStrand, WriteError> {
    let payload = program.pack()?;
    let (groups, level) = choose_size(payload.len(), options.letters)?;
    let forward = parse_primer(&options.forward)?;
    let reverse = parse_primer(&options.reverse)?;

    let layout = Layout::new(groups);
    let mut failed = WriteError::Rules(0);
    // If no choice of masks obeys the rules, which is rare, less protection
    // gives other parity letters and with them another chance.
    for level in (0..=level).rev().take(4) {
        let (k, m) = split(groups, level);
        let code = Code::new(k, m).encode(&info_letters(&payload, groups, level, k));
        match choose_masks(&layout, &code, level, &forward, &reverse) {
            Ok(letters) => {
                return Ok(DenseStrand {
                    dna: to_text(&letters),
                    letters: layout.len(),
                    level,
                    payload_bytes: payload.len(),
                    capacity_bytes: capacity_bytes(groups, level),
                    parity_letters: m,
                })
            }
            Err(e) => failed = e,
        }
    }
    Err(failed)
}

fn choose_size(payload: usize, letters: Option<usize>) -> Result<(usize, usize), WriteError> {
    let fits = |groups, level| payload <= capacity_bytes(groups, level);
    let groups = match letters {
        Some(n) if n == 0 || !n.is_multiple_of(GROUP_LETTERS) || n > MAX_LETTERS => {
            return Err(WriteError::BadLength(n))
        }
        Some(n) => n / GROUP_LETTERS,
        None => (1..=MAX_GROUPS)
            .find(|&g| fits(g, usual_level(g)))
            .unwrap_or(MAX_GROUPS),
    };
    let level = (0..LEVELS).rev().find(|&l| fits(groups, l));
    level
        .map(|level| (groups, level))
        .ok_or(WriteError::TooLarge {
            payload,
            letters: groups * GROUP_LETTERS,
            capacity: capacity_bytes(groups, 0),
        })
}

/// The checksum covers the strand's length and level as well as its bytes.
pub(crate) fn checksum(groups: usize, level: usize, bytes: &[u8]) -> [u8; CRC_BYTES] {
    let head = [groups as u8, level as u8];
    crc32(head.into_iter().chain(bytes.iter().copied())).to_be_bytes()
}

/// Payload, zero padding and checksum as `k` letters, four per byte.
fn info_letters(payload: &[u8], groups: usize, level: usize, k: usize) -> Vec<u8> {
    let mut bytes = payload.to_vec();
    bytes.resize(k / 4 - CRC_BYTES, 0);
    let sum = checksum(groups, level, &bytes);
    bytes.extend(sum);
    bytes
        .iter()
        .flat_map(|&b| [b >> 6, b >> 4 & 3, b >> 2 & 3, b & 3])
        .collect()
}

fn parse_primer(text: &str) -> Result<Vec<u8>, WriteError> {
    text.chars()
        .map(|c| {
            Base::from_char(c)
                .map(|b| b as u8)
                .ok_or(WriteError::BadPrimer(c))
        })
        .collect()
}

pub(crate) fn to_text(letters: &[u8]) -> String {
    letters
        .iter()
        .map(|&l| Base::from_bits(l).as_char())
        .collect()
}

/// Letters before a block that the rules can reach back to.
const REACH: usize = 100;

/// Whether the rules hold for everything that ends in `s[from..]`, and how
/// many runs of three or four equal letters end there (4 counts double).
/// Stricter than `helix-bio`, which looks at GC windows from every tenth letter
/// only, and at repeated pairs from every second.
fn rate(s: &[u8], from: usize) -> Option<usize> {
    let mut runs = 0;
    for end in from + 1..=s.len() {
        let t = &s[..end];
        let run = t.iter().rev().take_while(|&&l| l == t[end - 1]).count();
        if run > helix_bio::homopolymer::MAX_RUN {
            return None;
        }
        runs += usize::from(run >= 3);
        // Five repeats of a pair: ten letters, each equal to the one two back.
        let pair = 2 * (helix_bio::repeats::MAX_DINUC_REPEATS + 1);
        if end >= pair && (end - pair + 2..end).all(|i| t[i] == t[i - 2]) {
            return None;
        }
        // A longer palindrome always has one of this length at its centre.
        let pal = helix_bio::structure::MAX_PALINDROME + 2;
        if end >= pal && (0..pal / 2).all(|i| t[end - pal + i] ^ t[end - 1 - i] == 3) {
            return None;
        }
        let window = helix_bio::gc::WINDOW;
        if end >= window {
            let gc = t[end - window..].iter().filter(|&&l| l == 1 || l == 2);
            if !(40..=60).contains(&gc.count()) {
                return None;
            }
        }
    }
    Some(runs)
}

/// Pick a mask for each block so that the strand obeys the rules, with as few
/// runs of equal letters as possible. The rules reach back less than one
/// block, so it is enough to know the best strand for each mask of the block
/// before.
fn choose_masks(
    layout: &Layout,
    code: &[u8],
    level: usize,
    forward: &[u8],
    reverse: &[u8],
) -> Result<Vec<u8>, WriteError> {
    let block_letters = |block: usize, mask: usize| -> Vec<u8> {
        (block * BLOCK..(block + 1) * BLOCK)
            .map(|p| layout.letter(p, code, level, mask))
            .collect()
    };
    // For each mask of the last block: cost so far, and the last letters.
    let start = forward[forward.len().saturating_sub(REACH)..].to_vec();
    let mut states: Vec<Option<(usize, Vec<u8>)>> = vec![Some((0, start))];
    let mut origins: Vec<[usize; MASKS]> = Vec::with_capacity(layout.blocks());
    for block in 0..layout.blocks() {
        let place = forward.len() + block * BLOCK;
        let last = block + 1 == layout.blocks();
        let mut next = Vec::with_capacity(MASKS);
        let mut origin = [0; MASKS];
        for (mask, origin) in origin.iter_mut().enumerate() {
            let own = block_letters(block, mask);
            let mut best: Option<usize> = None;
            for (before, state) in states.iter().enumerate() {
                let Some((cost, tail)) = state else { continue };
                let mut s = tail.clone();
                s.extend(&own);
                if last {
                    s.extend(reverse);
                }
                let Some(runs) = rate(&s, tail.len()) else {
                    continue;
                };
                if best.is_none_or(|b| cost + runs < b) {
                    best = Some(cost + runs);
                    *origin = before;
                }
            }
            next.push(best.map(|cost| (cost, own[BLOCK - REACH..].to_vec())));
        }
        if next.iter().all(Option::is_none) {
            return Err(WriteError::Rules(place));
        }
        states = next;
        origins.push(origin);
    }
    // Walk back from the cheapest end; the first of equals wins.
    let cost = |z: &usize| states[*z].as_ref().map_or(usize::MAX, |s| s.0);
    let mut mask = (0..MASKS).min_by_key(cost).unwrap_or(0);
    let mut masks = vec![0; layout.blocks()];
    for (block, origin) in origins.iter().enumerate().rev() {
        masks[block] = mask;
        mask = origin[mask];
    }
    let mut strand = forward.to_vec();
    for (block, &mask) in masks.iter().enumerate() {
        strand.extend(block_letters(block, mask));
    }
    strand.extend(reverse);
    // The rules' own code has the last word, primers included; `rate` once
    // more over the whole strand covers what it skips.
    if passes_helix_bio(&strand) && rate(&strand, 0).is_some() {
        Ok(strand)
    } else {
        Err(WriteError::Rules(0))
    }
}

fn passes_helix_bio(letters: &[u8]) -> bool {
    let bases: Vec<Base> = letters.iter().map(|&l| Base::from_bits(l)).collect();
    helix_bio::gc::scan(&bases).is_empty()
        && helix_bio::homopolymer::scan(&bases).is_empty()
        && helix_bio::repeats::scan(&bases).is_empty()
        && helix_bio::structure::scan(&bases).is_empty()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pair_repeats_are_found_at_every_place() {
        let repeats_a_pair = |s: &[u8]| s.windows(10).any(|w| (2..10).all(|i| w[i] == w[i - 2]));
        // Letters without any repeat of their own.
        let around = parse_primer("GATTCGCCTAAGTCCGATGC").unwrap();
        for at in 0..=around.len() {
            for (pair, times, bad) in [([0, 1], 5, true), ([0, 1], 4, false), ([3, 0], 6, true)] {
                let mut s = around.clone();
                let repeat = pair.iter().copied().cycle().take(2 * times);
                s.splice(at..at, repeat);
                // Neighbours can make a repeat of four into a longer one.
                let longer = !bad && rate(&s, 0).is_none();
                assert_eq!(repeats_a_pair(&s), bad || longer, "{at} {pair:?} {times}");
                assert_eq!(rate(&s, 0).is_none(), bad || longer);
            }
        }
    }

    #[test]
    fn gc_windows_are_checked_from_every_letter() {
        // 40 of the first 100 letters are G or C, but only 39 from the second.
        let mut rng = crate::rng::Rng::new(3);
        let mut s = Vec::new();
        while s.is_empty() || rate(&s, 0).is_none() {
            s = (0..100)
                .map(|i| match (i % 5 < 2, rng.below(2) as u8) {
                    (true, x) => 1 + x,
                    (false, x) => 3 * x,
                })
                .collect();
        }
        s.push(if s[99] == 0 { 3 } else { 0 });
        assert!(rate(&s, 0).is_none());
        let bases: Vec<Base> = s.iter().map(|&l| Base::from_bits(l)).collect();
        assert!(helix_bio::gc::scan(&bases).is_empty());
    }

    #[test]
    fn a_repeat_inside_a_primer_is_refused_at_odd_places_too() {
        let p = DenseProgram {
            instructions: vec![helix_isa::Instruction::Halt],
            data: vec![],
            bits: 1,
            base: 0,
            memory_words: 1024,
        };
        for forward in ["ACACACACACGGTCTTCG", "GACACACACACGTCTTCG"] {
            let o = WriteOptions {
                forward: forward.into(),
                ..WriteOptions::default()
            };
            assert!(matches!(write_strand(&p, &o), Err(WriteError::Rules(_))));
        }
    }
}
