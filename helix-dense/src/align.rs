//! Fitting a read, or several reads joined into one, to the strand frame.
//!
//! The strand's length is known, so every letter of the strand has a fixed
//! place. This module adds up the chances of all ways in which a read could
//! have come from the strand, given what is already known of each letter, and
//! returns what the read says about each letter (forward-backward algorithm on
//! a band around the most likely path).

use crate::ldpc::{level, ln, Logs};

/// A letter the reader could not tell.
pub(crate) const UNKNOWN: u8 = 4;
/// Unknown letters put on both ends of a read. A read may miss up to this many
/// letters at an end, or have up to this many extra.
pub(crate) const PAD: usize = 44;

/// Chances, per letter, that the read has an extra, missing or wrong letter.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rates {
    pub(crate) extra: f32,
    pub(crate) missing: f32,
    pub(crate) wrong: f32,
}

impl Rates {
    pub(crate) const START: Self = Self {
        extra: 0.006,
        missing: 0.008,
        wrong: 0.008,
    };
}

/// One letter of a read, with doubts.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SoftLetter {
    /// How likely this letter is if the strand has A, C, G or T here, times a
    /// factor that makes the four add up to 4.
    pub(crate) like: [f32; 4],
    /// Chance that the strand has no letter here.
    pub(crate) skip: f32,
}

/// What a read, or a group of reads, looks like to the strand frame. One list
/// per property, with `MARGIN` empty places on both sides, so that the inner
/// loops need no bounds and the compiler can vectorize them.
pub(crate) struct SoftRead {
    /// Letters, padding included.
    len: usize,
    like: [Vec<f32>; 4],
    skip: Vec<f32>,
    /// Chance that a letter of the strand is not in the list at all.
    missing: f32,
    /// Chance of a wrong letter, if it is the same for all letters.
    wrong: f32,
}

pub(crate) struct Fit {
    /// What the read says about each letter of the strand.
    pub(crate) says: Vec<Logs>,
    /// Mean read position at each letter of the strand.
    pub(crate) path: Vec<f32>,
    /// Error rates seen in this read.
    pub(crate) rates: Rates,
}

/// Empty places around a read: more than the widest band.
const MARGIN: usize = 256;

/// Nothing is known here, and it is outside the read.
const OUTSIDE: SoftLetter = SoftLetter {
    like: [1.0; 4],
    skip: 0.01,
};

impl SoftRead {
    /// One read, all letters equally trusted.
    pub(crate) fn single(read: &[u8], rates: Rates) -> Self {
        let miss = 4.0 / 3.0 * rates.wrong;
        let letters = read.iter().map(|&l| {
            let mut like = [miss; 4];
            match like.get_mut(l as usize) {
                Some(x) => *x = 4.0 * (1.0 - rates.wrong),
                None => like = [1.0; 4],
            }
            SoftLetter {
                like,
                skip: rates.extra,
            }
        });
        Self {
            wrong: rates.wrong,
            ..Self::new(letters, rates.missing)
        }
    }

    /// Letters with their own odds. Both ends are padded.
    pub(crate) fn new(letters: impl IntoIterator<Item = SoftLetter>, missing: f32) -> Self {
        let pad = [OUTSIDE; PAD];
        let all: Vec<SoftLetter> = pad.into_iter().chain(letters).chain(pad).collect();
        let column = |f: &dyn Fn(&SoftLetter) -> f32| {
            let mut v = vec![0.0; MARGIN];
            v.extend(all.iter().map(f));
            v.extend([0.0; MARGIN]);
            v
        };
        Self {
            len: all.len(),
            like: std::array::from_fn(|a| {
                column(&|l| l.like[a] * (1.0 - l.skip) * (1.0 - missing))
            }),
            skip: column(&|l| l.skip),
            missing,
            wrong: 0.0,
        }
    }

    /// The part of a column that belongs to `width` letters from `low` on.
    /// `low` counts from one place before the first letter.
    fn part(column: &[f32], low: usize, width: usize) -> &[f32] {
        let from = (low + MARGIN - 1).min(column.len() - width);
        &column[from..from + width]
    }
}

/// `out[k]`: how well the strand letter and read letter `low - 1 + k` go
/// together, times the chance that both are there.
fn agree(out: &mut [f32], prior: &[f32; 4], read: &SoftRead, low: usize) {
    let [a, c, g, t] = std::array::from_fn(|x| SoftRead::part(&read.like[x], low, out.len()));
    for ((((o, a), c), g), t) in out.iter_mut().zip(a).zip(c).zip(g).zip(t) {
        *o = prior[0] * a + prior[1] * c + prior[2] * g + prior[3] * t;
    }
}

struct Band {
    width: usize,
    /// Read position of the first cell of each row.
    low: Vec<usize>,
    cells: Vec<f32>,
}

impl Band {
    fn row(&self, i: usize) -> &[f32] {
        &self.cells[i * self.width..(i + 1) * self.width]
    }
}

/// Weight of a strand end lying `j` places from the end of the padded read. An
/// end without missing or extra letters is much more common than any other
/// single place.
fn end_weight(j: usize, last: usize) -> f32 {
    match j {
        PAD => 10.0,
        _ if j <= 2 * PAD && j <= last => 1.0,
        _ => 0.0,
    }
}

/// Forward pass. Returns the band, each row scaled to sum 1, and how much
/// better the strand explains the read than chance does, in nats.
fn forward(
    prior: &[[f32; 4]],
    read: &SoftRead,
    width: usize,
    path: Option<&[f32]>,
) -> Option<(Band, f32)> {
    // Largest shift of the band between two rows.
    const SHIFT: usize = 6;
    let rows = prior.len() + 1;
    let last = read.len;
    let place = |centre: f32| (centre - width as f32 / 2.0).max(0.0) as usize;
    let mut band = Band {
        width,
        low: Vec::with_capacity(rows),
        cells: vec![0.0; rows * width],
    };
    // One zero in front and room for the largest shift behind.
    let mut before = vec![0.0f32; width + SHIFT + 2];
    let mut both = vec![0.0f32; width];
    let mut score = 0.0f64;
    for i in 0..rows {
        let mut low = path.map_or(0, |p| place(p[0]));
        let (done, rest) = band.cells.split_at_mut(i * width);
        let row = &mut rest[..width];
        if i == 0 {
            for (x, j) in row.iter_mut().zip(low..) {
                *x = end_weight(j, last);
            }
        } else {
            let low0 = band.low[i - 1];
            let above = &done[(i - 1) * width..];
            before[1..=width].copy_from_slice(above);
            let centre = path.map_or_else(
                || {
                    let mean: f32 = above
                        .iter()
                        .zip(0u16..)
                        .map(|(x, k)| x * f32::from(k))
                        .sum();
                    low0 as f32 + mean + 1.0
                },
                |p| p[i],
            );
            low = place(centre).clamp(low0, low0 + SHIFT);
            let shift = low - low0;
            // Cell j is reached from j - 1 by reading letter j - 1.
            agree(&mut both, &prior[i - 1], read, low);
            let from = before[shift..].iter().zip(&before[shift + 1..]);
            for ((x, e), (diagonal, up)) in row.iter_mut().zip(&both).zip(from) {
                *x = diagonal * e + up * read.missing;
            }
        }
        band.low.push(low);
        // Letters the strand does not have, then scaling.
        let (mut run, mut sum) = (0.0f32, 0.0f32);
        for (x, skip) in row.iter_mut().zip(SoftRead::part(&read.skip, low, width)) {
            run = flush(*x + run * skip);
            *x = run;
            sum += run;
        }
        if !(sum > 1e-30 && sum.is_finite()) {
            return None;
        }
        if i > 0 {
            score += f64::from(sum).ln();
        }
        for x in row {
            *x /= sum;
        }
    }
    Some((band, score as f32))
}

/// How well a read fits the first letters of the strand, without the details.
pub(crate) fn score(prior: &[[f32; 4]], read: &SoftRead, width: usize) -> f32 {
    forward(prior, read, width, None).map_or(f32::MIN, |f| f.1)
}

/// Fit a read. `None` if it cannot be fitted.
pub(crate) fn fit(
    prior: &[[f32; 4]],
    read: &SoftRead,
    width: usize,
    path: Option<&[f32]>,
) -> Option<Fit> {
    let (band, _) = forward(prior, read, width, path)?;
    let n = prior.len();
    let last = read.len;
    let low = band.low[n];
    let end: f32 = band
        .row(n)
        .iter()
        .zip(low..)
        .filter(|&(_, j)| j + 2 * PAD >= last && j <= last)
        .map(|(x, _)| x)
        .sum();
    if end < 1e-20 {
        return None;
    }
    let mut says = vec![[0.0; 4]; n];
    let mut mean = vec![0.0f32; n + 1];

    // `after[k]`: weight of everything that follows cell k of row i + 1.
    let mut after: Vec<f32> = (low..low + width)
        .map(|j| last.checked_sub(j).map_or(0.0, |j| end_weight(j, last)))
        .collect();
    close(&mut after, read, low);
    mean[n] = centre(band.row(n), &after, low);
    let mut shifted = vec![0.0f32; width * 2 + 8];
    let (mut extra, mut missing, mut wrong) = (0.0f64, 0.0f64, 0.0f64);
    let (hit, miss) = (4.0 * (1.0 - read.wrong), 4.0 / 3.0 * read.wrong);
    let mut now = vec![0.0f32; width];
    let (mut weight, mut both) = (now.clone(), now.clone());
    for i in (0..n).rev() {
        let low = band.low[i];
        let shift = band.low[i + 1] - low;
        shifted[..shift].fill(0.0);
        shifted[shift..shift + width].copy_from_slice(&after);
        shifted[shift + width..].fill(0.0);
        let row = band.row(i);
        // Weight of the paths that pass here, by the letter the strand has.
        for ((w, f), b) in weight.iter_mut().zip(row).zip(&shifted[1..]) {
            *w = f * b;
        }
        let seen: [f32; 4] =
            std::array::from_fn(|a| dot(&weight, SoftRead::part(&read.like[a], low + 1, width)));
        let lost = dot(row, &shifted[..width]) * read.missing;
        agree(&mut both, &prior[i], read, low + 1);
        for ((x, e), b) in now.iter_mut().zip(&both).zip(shifted.windows(2)) {
            *x = b[0] * read.missing + b[1] * e;
        }
        says[i] = seen.map(|x| ln((x + lost).max(1e-30)));
        level(&mut says[i]);
        let open = dot(row, &now);
        let top = now.iter().copied().fold(0.0, f32::max);
        if !(top > 0.0 && top.is_finite()) {
            return None;
        }
        if open > 0.0 {
            // Error counts, for the rates of a single read.
            // The part of the matches that comes from the three other letters
            // than the one read.
            let known: f32 = (0..4).map(|a| prior[i][a] * seen[a]).sum();
            let all = seen.iter().sum::<f32>() / 4.0;
            let right = (known - miss * all) * hit / (hit - miss);
            wrong += f64::from((known - right) / open);
            missing += f64::from(lost / open);
        }
        let open = open / top;
        for x in &mut now {
            *x /= top;
        }
        close(&mut now, read, low);
        if open > 0.0 {
            let skip = SoftRead::part(&read.skip, low + 1, width);
            let more: f32 = (0..width - 1).map(|k| row[k] * skip[k] * now[k + 1]).sum();
            extra += f64::from(more / open).min(1.0);
        }
        mean[i] = centre(row, &now, low);
        std::mem::swap(&mut after, &mut now);
    }
    let share = |x: f64| ((x + 1.0) / (n as f64 + 200.0)).clamp(0.001, 0.12) as f32;
    Some(Fit {
        says,
        path: mean,
        rates: Rates {
            extra: share(extra),
            missing: share(missing),
            wrong: share(wrong),
        },
    })
}

/// Drop weights that no longer matter. Without this the band's edges fill with
/// subnormal numbers, which are very slow.
fn flush(x: f32) -> f32 {
    if x > 1e-18 {
        x
    } else {
        0.0
    }
}

/// Sum of products, in eight lanes.
fn dot(a: &[f32], b: &[f32]) -> f32 {
    let mut sum = [0.0f32; 8];
    let (a8, b8) = (a.as_chunks::<8>(), b.as_chunks::<8>());
    for (x, y) in a8.0.iter().zip(b8.0) {
        for k in 0..8 {
            sum[k] += x[k] * y[k];
        }
    }
    let rest: f32 = a8.1.iter().zip(b8.1).map(|(x, y)| x * y).sum();
    sum.iter().sum::<f32>() + rest
}

/// Let any number of letters that the strand does not have follow.
fn close(row: &mut [f32], read: &SoftRead, low: usize) {
    let mut run = 0.0;
    let skips = SoftRead::part(&read.skip, low + 1, row.len());
    for (x, skip) in row.iter_mut().zip(skips).rev() {
        run = flush(*x + run * skip);
        *x = run;
    }
}

fn centre(row: &[f32], after: &[f32], low: usize) -> f32 {
    let (mut sum, mut at) = (1e-30f32, 0.0f32);
    for (k, (f, b)) in row.iter().zip(after).enumerate() {
        sum += f * b;
        at += f * b * k as f32;
    }
    low as f32 + at / sum
}
