//! The error-correcting code: a sparse parity-check code over the field with
//! four elements, so one symbol is one letter.
//!
//! Information letters take part in three checks, or every third one in two if
//! there are 200 checks or more; parity letter `i` takes part in checks `i` and `i + 1`. Check `i` therefore gives parity letter `i`
//! from the information letters and parity letter `i - 1`.

use crate::gf4::mul;
use crate::rng::Rng;
use std::rc::Rc;

/// Checks that information letter `j` takes part in. The mixture repairs more
/// than three for all; more letters with two leave damage that never resolves,
/// and so do they in codes with few checks.
fn weight(j: usize, m: usize) -> usize {
    if m >= 200 && j.is_multiple_of(3) {
        2
    } else {
        3
    }
}

/// One letter's natural-log likelihoods for A, C, G, T.
pub(crate) type Logs = [f32; 4];

pub(crate) struct Code {
    pub(crate) k: usize,
    pub(crate) m: usize,
    /// First edge of each check, and the end of the last one.
    start: Vec<u32>,
    /// Letter and coefficient of every edge.
    edges: Vec<(u32, u8)>,
}

/// The checks and coefficients of every information letter. Part of the
/// format: see SPEC.md, section 14.5.
fn draw_checks(k: usize, m: usize) -> Vec<Vec<(usize, u8)>> {
    let mut rng = Rng::new(0x4C44_5043);
    // met[a * m + b]: checks a and b already share a letter.
    let mut met = vec![false; m * m];
    for i in 1..m {
        met[(i - 1) * m + i] = true;
        met[i * m + i - 1] = true;
    }
    let mut bag: Vec<usize> = Vec::new();
    let mut at = 0;
    let mut out = Vec::with_capacity(k);
    for j in 0..k {
        let mut picked: Vec<(usize, u8)> = Vec::with_capacity(3);
        for _ in 0..weight(j, m) {
            let used = |c: usize| picked.iter().any(|&(p, _)| p == c);
            let clash = |c: usize| picked.iter().any(|&(p, _)| met[p * m + c]);
            // The first check in the bag that shares no letter with those
            // picked. If there is none, one more bagful is added, once.
            let good = |bag: &[usize]| (at..bag.len()).find(|&i| !used(bag[i]) && !clash(bag[i]));
            let mut found = good(&bag);
            if found.is_none() && bag.len() - at < m {
                refill(&mut bag, m, &mut rng);
                found = good(&bag);
            }
            let i = found
                .or_else(|| (at..bag.len()).find(|&i| !used(bag[i])))
                .unwrap_or(at);
            bag.swap(at, i);
            let c = bag[at];
            at += 1;
            for &(p, _) in &picked {
                met[p * m + c] = true;
                met[c * m + p] = true;
            }
            // A letter in two checks gets two different coefficients, so that
            // it forms no light codeword with the parity letters in between.
            let h = match picked[..] {
                [(_, h)] if weight(j, m) == 2 => 1 + (h + rng.below(2) as u8) % 3,
                _ => 1 + rng.below(3) as u8,
            };
            picked.push((c, h));
        }
        out.push(picked);
    }
    out
}

/// Append all checks to the bag in a shuffled order.
fn refill(bag: &mut Vec<usize>, m: usize, rng: &mut Rng) {
    let old = bag.len();
    bag.extend(0..m);
    for i in (1..m).rev() {
        bag.swap(old + i, old + rng.below(i + 1));
    }
}

impl Code {
    pub(crate) fn new(k: usize, m: usize) -> Self {
        let columns = draw_checks(k, m);
        let mut rows: Vec<Vec<(u32, u8)>> = vec![Vec::new(); m];
        for (j, col) in columns.iter().enumerate() {
            for &(c, h) in col {
                rows[c].push((j as u32, h));
            }
        }
        for (i, row) in rows.iter_mut().enumerate() {
            if i > 0 {
                row.push(((k + i - 1) as u32, 1));
            }
            row.push(((k + i) as u32, 1));
        }
        let mut start = vec![0];
        let mut edges = Vec::new();
        for row in rows {
            edges.extend(row);
            start.push(edges.len() as u32);
        }
        Self { k, m, start, edges }
    }

    fn row(&self, i: usize) -> std::ops::Range<usize> {
        self.start[i] as usize..self.start[i + 1] as usize
    }

    /// The codeword of `info` (`k` letters): `info` followed by the parity.
    pub(crate) fn encode(&self, info: &[u8]) -> Vec<u8> {
        let mut word = info.to_vec();
        for i in 0..self.m {
            let row = &self.edges[self.row(i)];
            let sum = row[..row.len() - 1]
                .iter()
                .fold(0, |s, &(v, h)| s ^ mul(h, word[v as usize]));
            word.push(sum);
        }
        word
    }

    /// What each check sees: 0 where it is satisfied.
    pub(crate) fn errors(&self, word: &[u8]) -> Vec<u8> {
        (0..self.m)
            .map(|i| {
                self.edges[self.row(i)]
                    .iter()
                    .fold(0, |s, &(v, h)| s ^ mul(h, word[v as usize]))
            })
            .collect()
    }

    pub(crate) fn is_codeword(&self, word: &[u8]) -> bool {
        self.errors(word).iter().all(|&e| e == 0)
    }

    /// The checks of every letter, with their coefficients.
    pub(crate) fn columns(&self) -> Vec<Vec<(u32, u8)>> {
        let mut columns = vec![Vec::new(); self.k + self.m];
        for i in 0..self.m {
            for &(v, h) in &self.edges[self.row(i)] {
                columns[v as usize].push((i as u32, h));
            }
        }
        columns
    }
}

/// Belief propagation state: `total` is what is known of each letter, `back`
/// is the part each check contributed to it.
pub(crate) struct Decoder {
    code: Rc<Code>,
    pub(crate) channel: Vec<Logs>,
    pub(crate) total: Vec<Logs>,
    back: Vec<Logs>,
}

const LIMIT: f32 = 25.0;

/// Fast e^x, to about 4 digits. Belief propagation needs no more, and this is
/// the same on every machine.
pub(crate) fn exp(x: f32) -> f32 {
    let t = x.clamp(-80.0, 80.0) * std::f32::consts::LOG2_E;
    let whole = t.floor();
    let f = t - whole;
    let p = 1.0 + f * (std::f32::consts::LN_2 + f * (0.240_153 + f * (0.055_826 + f * 0.008_894)));
    f32::from_bits(((whole as i32 + 127) as u32) << 23) * p
}

/// Fast natural logarithm of a positive number, to about 4 digits.
pub(crate) fn ln(x: f32) -> f32 {
    let bits = x.to_bits();
    let e = (bits >> 23) as i32 - 127;
    let m = f32::from_bits(bits & 0x007F_FFFF | 0x3F80_0000);
    let p = -1.741_793_9
        + (2.821_202_6 + (-1.469_956_8 + (0.447_179_55 - 0.056_570_85 * m) * m) * m) * m;
    e as f32 * std::f32::consts::LN_2 + p
}

/// Shift so that the largest entry is 0, and keep the others above -LIMIT.
pub(crate) fn level(l: &mut Logs) {
    let top = l.iter().copied().fold(f32::MIN, f32::max);
    for x in l {
        *x = (*x - top).max(-LIMIT);
    }
}

pub(crate) fn to_probs(l: &Logs) -> [f32; 4] {
    let top = l.iter().copied().fold(f32::MIN, f32::max);
    let e = l.map(|x| exp(x - top));
    let s: f32 = e.iter().sum();
    e.map(|x| x / s)
}

pub(crate) fn best(l: &Logs) -> u8 {
    let mut b = 0;
    for a in 1..4 {
        if l[a] > l[b] {
            b = a;
        }
    }
    b as u8
}

/// Multiply 64 field elements, given as [low bits, high bits], by `f`.
fn scale([lo, hi]: [u64; 2], f: u8) -> [u64; 2] {
    match f {
        0 => [0, 0],
        1 => [lo, hi],
        2 => [hi, lo ^ hi],
        _ => [lo ^ hi, lo],
    }
}

/// Walsh-Hadamard transform over XOR of two bits.
fn transform(p: [f32; 4]) -> [f32; 4] {
    let (a, b, c, d) = (p[0] + p[1], p[0] - p[1], p[2] + p[3], p[2] - p[3]);
    [a + c, b + d, a - c, b - d]
}

impl Decoder {
    pub(crate) fn new(code: Rc<Code>) -> Self {
        let n = code.k + code.m;
        Self {
            channel: vec![[0.0; 4]; n],
            total: vec![[0.0; 4]; n],
            back: vec![[0.0; 4]; code.edges.len()],
            code,
        }
    }

    /// Replace what the reads say about letter `v`.
    pub(crate) fn set_channel(&mut self, v: usize, new: Logs) {
        for a in 0..4 {
            self.total[v][a] += new[a] - self.channel[v][a];
        }
        self.channel[v] = new;
    }

    /// What the checks alone say about letter `v`.
    pub(crate) fn checks_say(&self, v: usize) -> Logs {
        let mut l = self.total[v];
        for (x, c) in l.iter_mut().zip(self.channel[v]) {
            *x -= c;
        }
        level(&mut l);
        l
    }

    /// One pass over all checks. Later checks already use what earlier ones
    /// found.
    pub(crate) fn sweep(&mut self) {
        let code = &self.code;
        let mut spectra: Vec<[f32; 4]> = Vec::new();
        let mut suffix: Vec<[f32; 4]> = Vec::new();
        for i in 0..code.m {
            let range = code.row(i);
            let edges = &code.edges[range.clone()];
            let back = &mut self.back[range];
            spectra.clear();
            for (&(v, h), b) in edges.iter().zip(back.iter()) {
                let t = &self.total[v as usize];
                let p = to_probs(&[t[0] - b[0], t[1] - b[1], t[2] - b[2], t[3] - b[3]]);
                // Distribution of h * letter.
                let mut q = [p[0]; 4];
                for a in 1..4u8 {
                    q[mul(h, a) as usize] = p[a as usize];
                }
                spectra.push(transform(q));
            }
            suffix.clear();
            suffix.resize(edges.len() + 1, [1.0; 4]);
            for e in (0..edges.len()).rev() {
                for a in 0..4 {
                    suffix[e][a] = suffix[e + 1][a] * spectra[e][a];
                }
            }
            let mut prefix = [1.0f32; 4];
            for (e, (&(v, h), b)) in edges.iter().zip(back.iter_mut()).enumerate() {
                let mut s = [0.0; 4];
                for a in 0..4 {
                    s[a] = prefix[a] * suffix[e + 1][a];
                    prefix[a] *= spectra[e][a];
                }
                let q = transform(s);
                let mut new = [0.0; 4];
                for a in 0..4u8 {
                    new[a as usize] = ln(q[mul(h, a) as usize].max(1e-9));
                }
                level(&mut new);
                let t = &mut self.total[v as usize];
                for a in 0..4 {
                    t[a] += new[a] - b[a];
                }
                *b = new;
            }
        }
    }

    pub(crate) fn hard(&self) -> Vec<u8> {
        self.total.iter().map(best).collect()
    }

    /// The word that passes all checks and differs from the most likely one
    /// only in the least certain letters, as many as the checks can determine
    /// (ordered statistics decoding of order 0). It finds letters that belief
    /// propagation leaves open because they appear in the same checks.
    pub(crate) fn solve(&self) -> Option<Vec<u8>> {
        let code = &self.code;
        let (n, m) = (code.k + code.m, code.m);
        let mut word = self.hard();
        // How far the second-best letter is behind.
        let gap = |t: &Logs| {
            let mut t = *t;
            t.sort_by(f32::total_cmp);
            t[3] - t[2]
        };
        let mut order: Vec<(f32, usize)> = self.total.iter().map(gap).zip(0..n).collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        order.truncate((m + m / 2 + 16).min(n));
        let mut column = vec![usize::MAX; n];
        for (c, &(_, v)) in order.iter().enumerate() {
            column[v] = c;
        }
        // One row per check, as two bit planes; the last column is the error
        // that the check sees.
        let last = order.len();
        let words = last / 64 + 1;
        let mut rows = vec![vec![[0u64; 2]; words]; m];
        let set = |row: &mut Vec<[u64; 2]>, c: usize, v: u8| {
            row[c / 64][0] ^= u64::from(v & 1) << (c % 64);
            row[c / 64][1] ^= u64::from(v >> 1) << (c % 64);
        };
        let get = |row: &[[u64; 2]], c: usize| {
            let [lo, hi] = row[c / 64];
            (lo >> (c % 64) & 1 | (hi >> (c % 64) & 1) << 1) as u8
        };
        for (i, row) in rows.iter_mut().enumerate() {
            for &(v, h) in &code.edges[code.row(i)] {
                let v = v as usize;
                if column[v] != usize::MAX {
                    set(row, column[v], h);
                }
                set(row, last, mul(h, word[v]));
            }
        }
        let mut pivots = Vec::with_capacity(m);
        for c in 0..last {
            let top = pivots.len();
            let Some(r) = (top..m).find(|&r| get(&rows[r], c) != 0) else {
                continue;
            };
            rows.swap(top, r);
            // 1 and its own inverse for 1; 2 and 3 are each other's inverse.
            let inverse = [0, 1, 3, 2][get(&rows[top], c) as usize];
            let pivot: Vec<[u64; 2]> = rows[top].iter().map(|&w| scale(w, inverse)).collect();
            for (r, row) in rows.iter_mut().enumerate() {
                let f = get(row, c);
                if r != top && f != 0 {
                    for (x, &p) in row.iter_mut().zip(&pivot) {
                        let y = scale(p, f);
                        *x = [x[0] ^ y[0], x[1] ^ y[1]];
                    }
                }
            }
            rows[top] = pivot;
            pivots.push(c);
            if pivots.len() == m {
                break;
            }
        }
        for (row, &c) in rows.iter().zip(&pivots) {
            word[order[c].1] ^= get(row, last);
        }
        code.is_codeword(&word).then_some(word)
    }

    /// The most likely word, if it passes all checks.
    pub(crate) fn codeword(&self) -> Option<Vec<u8>> {
        let word = self.hard();
        self.code.is_codeword(&word).then_some(word)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_functions_are_close() {
        for i in 1..4000 {
            let x = i as f32 * 0.02;
            assert!((exp(-x) / (-x).exp() - 1.0).abs() < 1e-3, "{x}");
            assert!((ln(x) - x.ln()).abs() < 1e-3, "{x}");
            assert!((ln(x * 1e-9) - (x * 1e-9).ln()).abs() < 1e-3);
        }
    }

    #[test]
    fn no_two_letters_share_two_checks() {
        let cols = draw_checks(4044, 496);
        let mut met = std::collections::HashSet::new();
        for c in &cols {
            for a in 0..c.len() {
                for b in 0..a {
                    let pair = (c[a].0.min(c[b].0), c[a].0.max(c[b].0));
                    assert_ne!(pair.0, pair.1);
                    assert!(met.insert(pair), "{pair:?}");
                }
            }
        }
    }

    #[test]
    fn checks_are_evenly_used_even_when_small() {
        for (k, m) in [(4, 3), (220, 19), (4044, 496), (100, 139)] {
            let mut n = vec![0usize; m];
            for (c, _) in draw_checks(k, m).concat().iter() {
                n[*c] += 1;
            }
            let (lo, hi) = (n.iter().min().unwrap(), n.iter().max().unwrap());
            assert!(hi - lo <= 4, "{k} {m}: {lo}..{hi}");
        }
    }

    #[test]
    fn encoded_words_pass_and_damaged_words_fail() {
        let code = Code::new(400, 80);
        let mut rng = Rng::new(5);
        let info: Vec<u8> = (0..400).map(|_| rng.below(4) as u8).collect();
        let word = code.encode(&info);
        assert!(code.is_codeword(&word));
        for i in 0..word.len() {
            let mut w = word.clone();
            w[i] ^= 1 + rng.below(3) as u8;
            assert!(!code.is_codeword(&w));
        }
    }

    #[test]
    fn scaling_matches_the_field() {
        for f in 0..4 {
            for v in 0..4u8 {
                let [lo, hi] = scale([u64::from(v & 1), u64::from(v >> 1)], f);
                assert_eq!((lo | hi << 1) as u8, mul(f, v));
            }
        }
    }

    #[test]
    fn solving_fills_in_lost_letters() {
        let code = std::rc::Rc::new(Code::new(400, 80));
        let mut rng = Rng::new(6);
        let info: Vec<u8> = (0..400).map(|_| rng.below(4) as u8).collect();
        let word = code.encode(&info);
        let mut d = Decoder::new(code);
        for (v, &x) in word.iter().enumerate() {
            let mut l = [-9.0; 4];
            l[x as usize] = 0.0;
            // 40 lost letters in a row, for 80 checks.
            d.set_channel(v, if (100..140).contains(&v) { [0.0; 4] } else { l });
        }
        assert_eq!(d.solve(), Some(word));
    }

    #[test]
    fn belief_propagation_repairs_wrong_and_lost_letters() {
        let code = Code::new(4044, 496);
        let mut rng = Rng::new(9);
        let info: Vec<u8> = (0..4044).map(|_| rng.below(4) as u8).collect();
        let word = code.encode(&info);
        let mut d = Decoder::new(code.into());
        for (v, &x) in word.iter().enumerate() {
            let mut l = [-4.5f32; 4];
            match rng.below(1000) {
                0..=7 => l[(x ^ 1) as usize] = 0.0,
                8..=29 => l = [0.0; 4],
                _ => l[x as usize] = 0.0,
            }
            d.set_channel(v, l);
        }
        for _ in 0..40 {
            d.sweep();
        }
        assert_eq!(d.hard(), word);
    }
}
