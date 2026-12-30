//! Adaptive arithmetic coding of the data section (Witten, Neal and Cleary,
//! 1987, with 32-bit registers). Every value starts with count 1; each coded
//! value adds 24 to its own count; all counts are halved (rounding up) when
//! their sum passes 65,535.

use crate::payload::{BitReader, BitWriter};

const TOP: u64 = 0xFFFF_FFFF;
const HALF: u64 = 0x8000_0000;
const QUARTER: u64 = 0x4000_0000;
const STEP: u32 = 24;
const MAX_SUM: u32 = 0xFFFF;

struct Model {
    count: Vec<u32>,
    sum: u32,
}

impl Model {
    fn new(symbols: usize) -> Self {
        Self {
            count: vec![1; symbols],
            sum: symbols as u32,
        }
    }

    fn add(&mut self, s: usize) {
        self.count[s] += STEP;
        self.sum += STEP;
        if self.sum > MAX_SUM {
            for c in &mut self.count {
                *c = c.div_ceil(2);
            }
            self.sum = self.count.iter().sum();
        }
    }
}

pub(crate) fn encode(w: &mut BitWriter, values: &[usize], symbols: usize) {
    let mut m = Model::new(symbols);
    let (mut low, mut high, mut pending) = (0u64, TOP, 0usize);
    let emit = |w: &mut BitWriter, bit: bool, pending: &mut usize| {
        w.put(u32::from(bit), 1);
        for _ in 0..*pending {
            w.put(u32::from(!bit), 1);
        }
        *pending = 0;
    };
    for &v in values {
        let below: u32 = m.count[..v].iter().sum();
        let range = high - low + 1;
        high = low + range * u64::from(below + m.count[v]) / u64::from(m.sum) - 1;
        low += range * u64::from(below) / u64::from(m.sum);
        loop {
            if high < HALF {
                emit(w, false, &mut pending);
            } else if low >= HALF {
                emit(w, true, &mut pending);
                low -= HALF;
                high -= HALF;
            } else if low >= QUARTER && high < HALF + QUARTER {
                pending += 1;
                low -= QUARTER;
                high -= QUARTER;
            } else {
                break;
            }
            low *= 2;
            high = high * 2 + 1;
        }
        m.add(v);
    }
    pending += 1;
    emit(w, low >= QUARTER, &mut pending);
}

/// Decode `count` values. Bits past the end of the stream count as zero.
pub(crate) fn decode(r: &mut BitReader, count: usize, symbols: usize) -> Vec<usize> {
    let mut m = Model::new(symbols);
    let (mut low, mut high, mut value) = (0u64, TOP, 0u64);
    for _ in 0..32 {
        value = value * 2 + u64::from(r.bit_or_zero());
    }
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let range = high - low + 1;
        let target = ((value - low + 1) * u64::from(m.sum) - 1) / range;
        let (mut s, mut below) = (0, 0u32);
        while s + 1 < symbols && u64::from(below + m.count[s]) <= target {
            below += m.count[s];
            s += 1;
        }
        high = low + range * u64::from(below + m.count[s]) / u64::from(m.sum) - 1;
        low += range * u64::from(below) / u64::from(m.sum);
        loop {
            if high < HALF {
            } else if low >= HALF {
                low -= HALF;
                high -= HALF;
                value -= HALF;
            } else if low >= QUARTER && high < HALF + QUARTER {
                low -= QUARTER;
                high -= QUARTER;
                value -= QUARTER;
            } else {
                break;
            }
            low *= 2;
            high = high * 2 + 1;
            value = value * 2 + u64::from(r.bit_or_zero());
        }
        m.add(s);
        out.push(s);
    }
    out
}
