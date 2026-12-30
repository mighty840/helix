//! Several reads of one strand to one better read.
//!
//! The reads are aligned to a draft, vote on every letter, and the draft is
//! corrected; this is repeated a few times. The result is a list of letters
//! with odds: how likely each letter is, and how likely it is that the letter
//! is not there at all. Doubtful letters stay in the list, so the code can
//! decide about them later.

use crate::align::{Rates, SoftLetter, PAD, UNKNOWN};

/// Cells kept per letter of the draft.
const WIDTH: usize = 128;
/// Corrections of the draft.
const ROUNDS: usize = 3;
/// Letters that are there with a smaller chance than this are left out.
const UNLIKELY: f32 = 1e-3;

const WRONG: u32 = 6;
const MISSING: u32 = 5;
const EXTRA: u32 = 6;

/// How one read lies on a draft.
pub(crate) struct Path {
    /// For each draft letter: the read letter there, `UNKNOWN` if the read
    /// does not reach that far, or `GONE` if it is missing.
    at: Vec<u8>,
    /// Extra read letters: (before this draft letter, how many before it in
    /// the same gap, letter).
    extra: Vec<(u32, u32, u8)>,
    pub(crate) wrong: usize,
    pub(crate) missing: usize,
}

const GONE: u8 = 9;
/// Beyond the ends of a read.
const OUTSIDE: u8 = 8;

impl Path {
    fn rates(&self) -> Rates {
        let n = self.at.iter().filter(|&&l| l != UNKNOWN).count() as f32 + 200.0;
        let share = |x: usize| ((x as f32 + 1.0) / n).clamp(0.001, 0.15);
        Rates {
            extra: share(self.extra.len()),
            missing: share(self.missing),
            wrong: share(self.wrong),
        }
    }

    /// Wrong, missing and extra letters per letter of the draft.
    pub(crate) fn error_share(&self) -> f32 {
        let n = self.at.iter().filter(|&&l| l != UNKNOWN).count().max(1);
        (self.wrong + self.missing + self.extra.len()) as f32 / n as f32
    }
}

/// Cheapest alignment of `read` to `draft`. Letters of the draft before the
/// read starts and after it ends cost nothing. Where a letter is missing from
/// or extra in a run of equal letters, the first of them is taken, so that all
/// reads vote for the same place. `None` if the read strays out of the band.
pub(crate) fn align(draft: &[u8], read: &[u8]) -> Option<Path> {
    const FAR: u32 = u32::MAX / 2;
    let (rows, last) = (draft.len() + 1, read.len());
    // Room around the read, so that the band may hang over its ends.
    let mut padded = vec![OUTSIDE; WIDTH];
    padded.extend(read);
    padded.extend(vec![OUTSIDE; 2 * WIDTH]);
    // Read position of the first cell of each row.
    let mut low: Vec<usize> = Vec::with_capacity(rows);
    // Which step led to each cell: 0 both, 1 missing, 2 extra, 3 start.
    let mut from = vec![3u8; rows * WIDTH];
    // The row above, with one cell in front and two behind.
    let mut above = vec![FAR; WIDTH + 3];
    let mut row = vec![FAR; WIDTH];
    // The read may start this far into the draft, and end this far before it.
    let free = 2 * PAD;
    let (mut start, mut cheapest) = (0usize, 0usize);
    let mut end = (FAR, 0, 0);
    for i in 0..rows {
        let mut shift = 0;
        if i > 0 {
            let middle = (start + cheapest + 1).saturating_sub(WIDTH / 2);
            let next = middle.clamp(start, start + 2).min(last);
            shift = next - start;
            start = next;
        }
        low.push(start);
        let steps = &mut from[i * WIDTH..(i + 1) * WIDTH];
        if i > 0 {
            let d = draft[i - 1];
            // Cell j is reached from j - 1 by reading letter j - 1.
            let letters = &padded[WIDTH + start - 1..][..WIDTH];
            let both = above[shift..].iter().zip(&above[shift + 1..]);
            for (((c, f), &r), (&x, &y)) in row.iter_mut().zip(&mut *steps).zip(letters).zip(both) {
                let same = r == d || r == UNKNOWN || d == UNKNOWN;
                let x = x + if same { 0 } else { WRONG };
                let y = y + MISSING;
                *f = u8::from(y < x);
                *c = x.min(y).min(FAR);
            }
        }
        if start == 0 && i <= free {
            (row[0], steps[0]) = (0, 3);
        }
        // Extra letters, and the cheapest cell.
        let mut left = FAR;
        let mut best = FAR;
        for (k, (c, f)) in row.iter_mut().zip(steps).enumerate() {
            if left + EXTRA < *c {
                (*c, *f) = (left + EXTRA, 2);
            }
            if start + k > last {
                *c = FAR;
            }
            left = *c;
            if left < best {
                (best, cheapest) = (left, k);
            }
        }
        if i + free + 1 >= rows && (start..start + WIDTH).contains(&last) {
            let k = last - start;
            if row[k] < end.0 {
                end = (row[k], i, k);
            }
        }
        above[1..=WIDTH].copy_from_slice(&row);
    }
    if end.0 >= FAR {
        return None;
    }

    let mut path = Path {
        at: vec![UNKNOWN; draft.len()],
        extra: Vec::new(),
        wrong: 0,
        missing: 0,
    };
    let (_, mut i, mut k) = end;
    loop {
        let j = low[i] + k;
        match from[i * WIDTH + k] {
            0 => {
                path.at[i - 1] = read[j - 1];
                path.wrong +=
                    usize::from(read[j - 1] != draft[i - 1] && read[j - 1] < 4 && draft[i - 1] < 4);
                k = j - 1 - low[i - 1];
                i -= 1;
            }
            1 => {
                path.at[i - 1] = GONE;
                path.missing += 1;
                k = j - low[i - 1];
                i -= 1;
            }
            2 => {
                path.extra.push((i as u32, 0, read[j - 1]));
                k -= 1;
            }
            _ => break,
        }
    }
    path.extra.reverse();
    for n in 1..path.extra.len() {
        if path.extra[n].0 == path.extra[n - 1].0 {
            path.extra[n].1 = path.extra[n - 1].1 + 1;
        }
    }
    Some(path)
}

/// Votes for one place: a letter of the draft, or a letter some reads have
/// between two letters of the draft.
struct Place {
    before: u32,
    order: u32,
    /// Reads that have each letter here.
    votes: [u32; 4],
    likely: SoftLetter,
    there: f32,
}

/// Turn the paths of all reads on `draft` into places, in strand order.
fn vote(draft_len: usize, paths: &[Path]) -> Vec<Place> {
    let rates: Vec<Rates> = paths.iter().map(Path::rates).collect();
    // Extra letters, grouped by where they are.
    let mut extra: Vec<(u32, u32, usize, u8)> = Vec::new();
    for (r, p) in paths.iter().enumerate() {
        extra.extend(p.extra.iter().map(|&(i, n, l)| (i, n, r, l)));
    }
    extra.sort_unstable();
    let mut extra = extra.into_iter().peekable();

    let mut letters: Vec<u8> = Vec::with_capacity(paths.len());
    let mut out = Vec::with_capacity(draft_len + draft_len / 8);
    for i in 0..=draft_len {
        while let Some(&(before, order, ..)) = extra.peek().filter(|e| e.0 as usize == i) {
            // Reads that pass this gap without a letter speak against it.
            letters.clear();
            letters.extend(paths.iter().map(|p| {
                let side = |k: Option<usize>| k.and_then(|k| p.at.get(k)) != Some(&UNKNOWN);
                if side(i.checked_sub(1)) && side(Some(i)) {
                    GONE
                } else {
                    UNKNOWN
                }
            }));
            while let Some(&(_, _, r, l)) = extra.peek().filter(|e| (e.0, e.1) == (before, order)) {
                letters[r] = l;
                extra.next();
            }
            out.push(weigh(before, order, &letters, &rates));
        }
        if i < draft_len {
            letters.clear();
            letters.extend(paths.iter().map(|p| p.at[i]));
            out.push(weigh(i as u32, u32::MAX, &letters, &rates));
        }
    }
    out
}

/// Odds of one place, from what each read has there.
fn weigh(before: u32, order: u32, letters: &[u8], rates: &[Rates]) -> Place {
    let mut logs = [0.0f32; 4];
    // Log odds that the strand has a letter here.
    let mut there = 0.0f32;
    let mut votes = [0; 4];
    let mut seen = 0;
    for (&l, r) in letters.iter().zip(rates) {
        match l {
            GONE => {
                there += r.missing.ln();
                seen += 1;
            }
            0..=3 => {
                let wrong = (r.wrong / 3.0).ln();
                for (a, x) in logs.iter_mut().enumerate() {
                    *x += if a == l as usize {
                        (1.0 - r.wrong).ln()
                    } else {
                        wrong
                    };
                }
                // An extra letter is any of four.
                there -= (r.extra / 4.0).ln();
                votes[l as usize] += 1;
                seen += 1;
            }
            _ => {}
        }
    }
    let top = logs.iter().copied().fold(f32::MIN, f32::max);
    let e = logs.map(|x| (x - top).exp());
    let sum: f32 = e.iter().sum();
    // Reads that disagree on the letter speak less for its being there.
    there += (sum / 4.0).ln() + top;
    let present = if seen == 0 {
        0.0
    } else {
        1.0 / (1.0 + (-there).exp())
    };
    Place {
        before,
        order,
        votes,
        likely: SoftLetter {
            like: e.map(|x| 4.0 * x / sum),
            skip: (1.0 - present).clamp(1e-5, 1.0 - UNLIKELY / 2.0),
        },
        there: present,
    }
}

/// Join oriented reads. The first one serves as the first draft.
pub(crate) fn join(reads: &[&[u8]]) -> Vec<SoftLetter> {
    let mut draft: Vec<u8> = reads.first().map_or(Vec::new(), |r| r.to_vec());
    let mut places = Vec::new();
    for round in 0..=ROUNDS {
        // Room for letters that the draft lacks at its ends.
        let mut wide = vec![UNKNOWN; PAD];
        wide.extend(&draft);
        wide.extend([UNKNOWN; PAD]);
        let paths: Vec<Path> = reads.iter().filter_map(|r| align(&wide, r)).collect();
        places = vote(wide.len(), &paths);
        if round < ROUNDS {
            let new: Vec<u8> = places
                .iter()
                .filter(|p| p.there > 0.5)
                .map(|p| (0..4).fold(0, |b, a| if p.votes[a] > p.votes[b] { a } else { b }) as u8)
                .collect();
            if new == draft {
                break;
            }
            draft = new;
        }
    }
    debug_assert!(places
        .windows(2)
        .all(|w| (w[0].before, w[0].order) < (w[1].before, w[1].order)));
    places
        .into_iter()
        .filter(|p| p.there > UNLIKELY)
        .map(|p| p.likely)
        .collect()
}

/// Finds which way round a read is by the short words it shares with another.
pub(crate) struct Words {
    seen: Vec<bool>,
}

const WORD: usize = 10;

impl Words {
    pub(crate) fn new(read: &[u8]) -> Self {
        let mut seen = vec![false; 1 << (2 * WORD)];
        for w in words(read) {
            seen[w] = true;
        }
        Self { seen }
    }

    /// Share of the read's words that the other read has too.
    pub(crate) fn shared(&self, read: &[u8]) -> f32 {
        let n = words(read).filter(|&w| self.seen[w]).count();
        n as f32 / read.len().max(1) as f32
    }
}

fn words(read: &[u8]) -> impl Iterator<Item = usize> + '_ {
    read.windows(WORD)
        .filter(|w| w.iter().all(|&l| l < 4))
        .map(|w| w.iter().fold(0, |v, &l| v << 2 | usize::from(l)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;

    fn random(n: usize, seed: u32) -> Vec<u8> {
        let mut rng = Rng::new(seed);
        (0..n).map(|_| rng.below(4) as u8).collect()
    }

    #[test]
    fn edits_are_placed_first_in_a_run() {
        let draft = [0, 1, 2, 2, 2, 3, 0, 1, 3, 3, 1, 0, 2];
        let mut read = draft.to_vec();
        read.remove(4);
        let p = align(&draft, &read).unwrap();
        assert_eq!(p.at[2], GONE);
        assert_eq!((p.missing, p.wrong, p.extra.len()), (1, 0, 0));
        let mut read = draft.to_vec();
        read.insert(9, 3);
        let p = align(&draft, &read).unwrap();
        assert_eq!(p.extra, [(8, 0, 3)]);
    }

    #[test]
    fn three_damaged_reads_give_the_original() {
        let strand = random(2000, 4);
        let reads: Vec<Vec<u8>> = (0..3)
            .map(|n| {
                let mut r = strand[n * 7..2000 - n * 5].to_vec();
                r.remove(100 + 300 * n);
                r.insert(400 + 211 * n, 2);
                r[900 + 13 * n] ^= 1;
                r
            })
            .collect();
        let refs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
        let joined: Vec<u8> = join(&refs)
            .iter()
            .filter(|l| l.skip < 0.5)
            .map(|l| (0..4).fold(0, |b, a| if l.like[a] > l.like[b] { a } else { b }) as u8)
            .collect();
        assert_eq!(joined, strand);
    }

    #[test]
    fn unrelated_and_empty_reads_do_no_harm() {
        let (a, b) = (random(700, 1), random(400, 2));
        join(&[&a, &b, &[]]);
        join(&[&[], &a]);
        assert!(join(&[]).is_empty());
        assert!(Words::new(&a).shared(&b) < 0.01);
        assert!(Words::new(&a).shared(&a) > 0.95);
    }
}
