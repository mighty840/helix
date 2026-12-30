//! Packing a program and its data section into bits, and back.

use crate::arith;
use helix_isa::{Instruction, Register};
use thiserror::Error;

/// Smallest and default memory size, in words.
pub const MIN_MEMORY_WORDS: usize = 1024;
/// Largest memory size, in words.
pub const MAX_MEMORY_WORDS: usize = 32_768;

/// What a dense strand holds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DenseProgram {
    /// The program, run from instruction 0.
    pub instructions: Vec<Instruction>,
    /// Signed values, placed sign-extended in consecutive words from `base`.
    /// If there are none, `bits` and `base` are not stored and come back as 1
    /// and 0.
    pub data: Vec<i16>,
    /// Bits per data value, 1 to 16. Every value must fit
    /// `-2^(bits-1) ..= 2^(bits-1) - 1`.
    pub bits: u8,
    /// Address of the first data value.
    pub base: u16,
    /// Memory size the program needs: 1024, 2048, 4096, ... 32768 words.
    pub memory_words: usize,
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum PayloadError {
    #[error("instruction {index} ({text}) has no place in a dense strand")]
    Unsupported { index: usize, text: String },
    #[error("data value {index} ({value}) does not fit {bits} signed bits")]
    ValueOutOfRange { index: usize, value: i16, bits: u8 },
    #[error("bits per value must be 1 to 16, not {0}")]
    BadBits(u8),
    #[error("memory must be 1024, 2048, 4096, 8192, 16384 or 32768 words, not {0}")]
    BadMemory(usize),
    #[error("{count} data values from address {base} do not fit {memory} words of memory")]
    DataOutsideMemory {
        count: usize,
        base: u16,
        memory: usize,
    },
    #[error("a program needs at least one instruction")]
    Empty,
    #[error("the bits do not describe a program")]
    Malformed,
}

/// Opcode 29 (SYNC) has no use here and marks the end of the program.
const END: u32 = 29;
const IMM_WIDTHS: [u32; 4] = [2, 4, 6, 8];
const JUMP_WIDTHS: [u32; 4] = [3, 4, 6, 8];
const COUNT_WIDTHS: [u32; 4] = [3, 6, 10, 16];

/// Data section modes.
const NO_DATA: u32 = 0;
const PLAIN: u32 = 1;
const CODED: u32 = 2;

#[derive(Debug, Default, Clone)]
pub(crate) struct BitWriter {
    bits: Vec<bool>,
}

impl BitWriter {
    /// Append the low `n` bits of `v`, highest first.
    pub(crate) fn put(&mut self, v: u32, n: u32) {
        self.bits.extend((0..n).rev().map(|k| v >> k & 1 == 1));
    }

    /// A 2-bit width selector, then the value in the smallest width it fits.
    fn put_sized(&mut self, v: u32, widths: &[u32; 4]) {
        let k = widths.iter().position(|&n| v < 1 << n).unwrap_or(3);
        self.put(k as u32, 2);
        self.put(v, widths[k]);
    }

    fn put_sized_signed(&mut self, v: i32, widths: &[u32; 4]) {
        let fits = |&n: &u32| (-(1 << (n - 1))..1 << (n - 1)).contains(&v);
        let k = widths.iter().position(fits).unwrap_or(3);
        self.put(k as u32, 2);
        self.put(v as u32, widths[k]);
    }

    fn into_bytes(self) -> Vec<u8> {
        self.bits
            .chunks(8)
            .map(|c| (0..8).fold(0, |b, k| b << 1 | u8::from(c.get(k) == Some(&true))))
            .collect()
    }
}

pub(crate) struct BitReader<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl BitReader<'_> {
    fn bit(&mut self) -> Option<bool> {
        let b = self.bytes.get(self.pos / 8)? >> (7 - self.pos % 8) & 1 == 1;
        self.pos += 1;
        Some(b)
    }

    pub(crate) fn bit_or_zero(&mut self) -> bool {
        self.bit().unwrap_or(false)
    }

    fn get(&mut self, n: u32) -> Option<u32> {
        (0..n).try_fold(0, |v, _| Some(v << 1 | u32::from(self.bit()?)))
    }

    fn sized(&mut self, widths: &[u32; 4]) -> Option<u32> {
        let k = self.get(2)?;
        self.get(widths[k as usize])
    }

    fn sized_signed(&mut self, widths: &[u32; 4]) -> Option<i32> {
        let k = self.get(2)?;
        let n = widths[k as usize];
        Some(sign_extend(self.get(n)?, n))
    }

    fn reg(&mut self) -> Option<Register> {
        Register::from_u8(self.get(3)? as u8)
    }
}

fn sign_extend(v: u32, bits: u32) -> i32 {
    (v << (32 - bits)) as i32 >> (32 - bits)
}

fn put_instruction(w: &mut BitWriter, instr: &Instruction) -> bool {
    use Instruction as I;
    let mut regs = |op: u32, rs: &[Register]| {
        w.put(op, 5);
        for r in rs {
            w.put(r.index() as u32, 3);
        }
    };
    match *instr {
        I::Add(d, a, b) => regs(0, &[d, a, b]),
        I::Sub(d, a, b) => regs(1, &[d, a, b]),
        I::Mul(d, a, b) => regs(2, &[d, a, b]),
        I::Div(d, a, b) => regs(3, &[d, a, b]),
        I::Mod(d, a, b) => regs(4, &[d, a, b]),
        I::Inc(d, a) => regs(5, &[d, a]),
        I::Dec(d, a) => regs(6, &[d, a]),
        I::And(d, a, b) => regs(7, &[d, a, b]),
        I::Or(d, a, b) => regs(8, &[d, a, b]),
        I::Xor(d, a, b) => regs(9, &[d, a, b]),
        I::Not(d, a) => regs(10, &[d, a]),
        I::Shl(d, a, b) => regs(11, &[d, a, b]),
        I::Shr(d, a, b) => regs(12, &[d, a, b]),
        I::Cmp(a, b) => regs(13, &[a, b]),
        I::Load(d, a) => regs(14, &[d, a]),
        I::Store(a, s) => regs(15, &[a, s]),
        I::Push(s) => regs(16, &[s]),
        I::Pop(d) => regs(17, &[d]),
        I::Imml(d, v) => {
            regs(18, &[d]);
            w.put_sized(u32::from(v), &IMM_WIDTHS);
        }
        I::Immh(d, v) => {
            regs(19, &[d]);
            w.put_sized(u32::from(v), &IMM_WIDTHS);
        }
        I::Jmp(o) | I::Beq(o) | I::Bne(o) | I::Blt(o) | I::Bge(o) | I::Call(o) => {
            let op = match instr {
                I::Jmp(_) => 20,
                I::Beq(_) => 21,
                I::Bne(_) => 22,
                I::Blt(_) => 23,
                I::Bge(_) => 24,
                _ => 25,
            };
            regs(op, &[]);
            w.put_sized_signed(i32::from(o), &JUMP_WIDTHS);
        }
        I::Ret => regs(26, &[]),
        I::Nop => regs(27, &[]),
        I::Halt => regs(28, &[]),
        I::Trap(code) if code < 64 => {
            regs(31, &[]);
            w.put(u32::from(code), 6);
        }
        I::Trap(_) | I::Sync | I::Eccp(..) => return false,
    }
    true
}

/// The next instruction, or `Some(None)` at the end marker.
fn get_instruction(r: &mut BitReader) -> Option<Option<Instruction>> {
    use Instruction as I;
    let op = r.get(5)?;
    Some(Some(match op {
        END => return Some(None),
        0 => I::Add(r.reg()?, r.reg()?, r.reg()?),
        1 => I::Sub(r.reg()?, r.reg()?, r.reg()?),
        2 => I::Mul(r.reg()?, r.reg()?, r.reg()?),
        3 => I::Div(r.reg()?, r.reg()?, r.reg()?),
        4 => I::Mod(r.reg()?, r.reg()?, r.reg()?),
        5 => I::Inc(r.reg()?, r.reg()?),
        6 => I::Dec(r.reg()?, r.reg()?),
        7 => I::And(r.reg()?, r.reg()?, r.reg()?),
        8 => I::Or(r.reg()?, r.reg()?, r.reg()?),
        9 => I::Xor(r.reg()?, r.reg()?, r.reg()?),
        10 => I::Not(r.reg()?, r.reg()?),
        11 => I::Shl(r.reg()?, r.reg()?, r.reg()?),
        12 => I::Shr(r.reg()?, r.reg()?, r.reg()?),
        13 => I::Cmp(r.reg()?, r.reg()?),
        14 => I::Load(r.reg()?, r.reg()?),
        15 => I::Store(r.reg()?, r.reg()?),
        16 => I::Push(r.reg()?),
        17 => I::Pop(r.reg()?),
        18 => I::Imml(r.reg()?, r.sized(&IMM_WIDTHS)? as u8),
        19 => I::Immh(r.reg()?, r.sized(&IMM_WIDTHS)? as u8),
        20..=25 => {
            let o = r.sized_signed(&JUMP_WIDTHS)? as i8;
            match op {
                20 => I::Jmp(o),
                21 => I::Beq(o),
                22 => I::Bne(o),
                23 => I::Blt(o),
                24 => I::Bge(o),
                _ => I::Call(o),
            }
        }
        26 => I::Ret,
        27 => I::Nop,
        28 => I::Halt,
        31 => I::Trap(r.get(6)? as u8),
        _ => return None,
    }))
}

impl DenseProgram {
    /// Check that a dense strand can hold this program.
    pub fn validate(&self) -> Result<(), PayloadError> {
        if self.instructions.is_empty() {
            return Err(PayloadError::Empty);
        }
        if !(1..=16).contains(&self.bits) {
            return Err(PayloadError::BadBits(self.bits));
        }
        let memory = self.memory_words;
        if !memory.is_power_of_two() || !(MIN_MEMORY_WORDS..=MAX_MEMORY_WORDS).contains(&memory) {
            return Err(PayloadError::BadMemory(memory));
        }
        if usize::from(self.base) + self.data.len() > memory {
            return Err(PayloadError::DataOutsideMemory {
                count: self.data.len(),
                base: self.base,
                memory,
            });
        }
        let half = 1i32 << (self.bits - 1);
        for (index, &value) in self.data.iter().enumerate() {
            if !(-half..half).contains(&i32::from(value)) {
                return Err(PayloadError::ValueOutOfRange {
                    index,
                    value,
                    bits: self.bits,
                });
            }
        }
        Ok(())
    }

    /// Bytes this program takes on a strand, checksum not counted.
    pub fn payload_bytes(&self) -> Result<usize, PayloadError> {
        Ok(self.pack()?.len())
    }

    pub(crate) fn pack(&self) -> Result<Vec<u8>, PayloadError> {
        self.validate()?;
        let mut w = BitWriter::default();
        w.put((self.memory_words / MIN_MEMORY_WORDS).ilog2(), 3);
        for (index, instr) in self.instructions.iter().enumerate() {
            if !put_instruction(&mut w, instr) {
                return Err(PayloadError::Unsupported {
                    index,
                    text: instr.to_string(),
                });
            }
        }
        w.put(END, 5);
        if self.data.is_empty() {
            w.put(NO_DATA, 2);
            return Ok(w.into_bytes());
        }
        let bits = u32::from(self.bits);
        let mask = (1u32 << bits) - 1;
        let head = |mode| {
            let mut w = w.clone();
            w.put(mode, 2);
            w.put_sized(self.data.len() as u32, &COUNT_WIDTHS);
            w.put_sized(u32::from(self.base), &COUNT_WIDTHS);
            w.put(bits - 1, 4);
            w
        };
        let mut plain = head(PLAIN);
        for &v in &self.data {
            plain.put(v as u32 & mask, bits);
        }
        if bits <= 8 {
            let mut coded = head(CODED);
            let values: Vec<usize> = self
                .data
                .iter()
                .map(|&v| (v as u32 & mask) as usize)
                .collect();
            arith::encode(&mut coded, &values, 1 << bits);
            if coded.bits.len() < plain.bits.len() {
                return Ok(coded.into_bytes());
            }
        }
        Ok(plain.into_bytes())
    }

    /// Read a program from `bytes`, which may end in zero padding. Only the
    /// exact output of `pack` is accepted.
    pub(crate) fn unpack(bytes: &[u8]) -> Result<Self, PayloadError> {
        let program = Self::parse(bytes).ok_or(PayloadError::Malformed)?;
        let again = program.pack().map_err(|_| PayloadError::Malformed)?;
        let same = bytes.starts_with(&again) && bytes[again.len()..].iter().all(|&b| b == 0);
        same.then_some(program).ok_or(PayloadError::Malformed)
    }

    fn parse(bytes: &[u8]) -> Option<Self> {
        let mut r = BitReader { bytes, pos: 0 };
        let memory_words = MIN_MEMORY_WORDS << r.get(3)?;
        let mut instructions = Vec::new();
        while let Some(instr) = get_instruction(&mut r)? {
            instructions.push(instr);
        }
        let mode = r.get(2)?;
        let (mut data, mut bits, mut base) = (Vec::new(), 1, 0);
        if mode != NO_DATA {
            let count = r.sized(&COUNT_WIDTHS)? as usize;
            base = r.sized(&COUNT_WIDTHS)? as u16;
            let b = r.get(4)? + 1;
            bits = b as u8;
            let signed = |v: u32| sign_extend(v, b) as i16;
            data = match mode {
                PLAIN => (0..count)
                    .map(|_| r.get(b).map(signed))
                    .collect::<Option<_>>()?,
                CODED if b <= 8 => arith::decode(&mut r, count, 1 << b)
                    .into_iter()
                    .map(|v| signed(v as u32))
                    .collect(),
                _ => return None,
            };
        }
        Some(Self {
            instructions,
            data,
            bits,
            base,
            memory_words,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use Register::*;

    fn every_kind() -> Vec<Instruction> {
        use Instruction as I;
        let mut v = vec![
            I::Add(R1, R2, R3),
            I::Sub(R1, R2, R3),
            I::Mul(R1, R2, R3),
            I::Div(R1, R2, R3),
            I::Mod(R1, R2, R3),
            I::Inc(R4, R5),
            I::Dec(R4, R5),
            I::And(R1, R2, R3),
            I::Or(R1, R2, R3),
            I::Xor(R1, R2, R3),
            I::Not(R6, R7),
            I::Shl(R1, R2, R3),
            I::Shr(R1, R2, R3),
            I::Cmp(R1, R0),
            I::Load(R1, R2),
            I::Store(R1, R2),
            I::Push(R7),
            I::Pop(R7),
            I::Ret,
            I::Nop,
            I::Halt,
        ];
        v.extend((0..64).map(I::Trap));
        for x in 0..=255u8 {
            v.push(I::Imml(R3, x));
            v.push(I::Immh(R3, x));
            v.push(I::Jmp(x as i8));
            v.push(I::Beq(x as i8));
            v.push(I::Bne(x as i8));
            v.push(I::Blt(x as i8));
            v.push(I::Bge(x as i8));
            v.push(I::Call(x as i8));
        }
        v
    }

    fn program(data: Vec<i16>, bits: u8) -> DenseProgram {
        DenseProgram {
            instructions: vec![Instruction::Halt],
            data,
            bits,
            base: 100,
            memory_words: 4096,
        }
    }

    #[test]
    fn every_instruction_round_trips() {
        let p = DenseProgram {
            instructions: every_kind(),
            ..program(vec![1, -1], 2)
        };
        assert_eq!(DenseProgram::unpack(&p.pack().unwrap()).unwrap(), p);
    }

    #[test]
    fn every_width_round_trips() {
        let mut rng = Rng::new(7);
        for bits in 1..=16u8 {
            for skew in [1, 3] {
                let data: Vec<i16> = (0..700)
                    .map(|_| {
                        let v = rng.next() as i32 >> (32 - u32::from(bits));
                        (v / skew) as i16
                    })
                    .collect();
                let mut p = program(data, bits);
                let mut bytes = p.pack().unwrap();
                bytes.extend([0; 9]);
                assert_eq!(DenseProgram::unpack(&bytes).unwrap(), p);
                p.data.clear();
                assert_eq!(DenseProgram::unpack(&p.pack().unwrap()).unwrap().data, []);
            }
        }
    }

    #[test]
    fn uneven_values_take_less_room() {
        let data: Vec<i16> = (0..2000).map(|i| if i % 9 == 0 { -3 } else { 0 }).collect();
        assert!(program(data, 4).payload_bytes().unwrap() < 150);
    }

    #[test]
    fn long_skewed_data_survives_count_halving() {
        let data: Vec<i16> = (0..12_000).map(|i| (i % 97 == 0) as i16).collect();
        let p = DenseProgram {
            memory_words: MAX_MEMORY_WORDS,
            ..program(data, 8)
        };
        assert_eq!(DenseProgram::unpack(&p.pack().unwrap()).unwrap(), p);
    }

    #[test]
    fn bad_programs_are_refused() {
        let p = program(vec![4], 3);
        assert!(matches!(
            p.pack(),
            Err(PayloadError::ValueOutOfRange { index: 0, .. })
        ));
        let mut q = program(vec![], 4);
        q.instructions = vec![Instruction::Sync];
        assert!(matches!(q.pack(), Err(PayloadError::Unsupported { .. })));
        q.instructions.clear();
        assert_eq!(q.pack(), Err(PayloadError::Empty));
        assert_eq!(program(vec![], 0).pack(), Err(PayloadError::BadBits(0)));
        let mut q = program(vec![0; 2000], 4);
        q.memory_words = 1024;
        assert!(matches!(
            q.pack(),
            Err(PayloadError::DataOutsideMemory { .. })
        ));
        q.memory_words = 1500;
        assert_eq!(q.pack(), Err(PayloadError::BadMemory(1500)));
    }

    #[test]
    fn random_bytes_never_panic() {
        let mut rng = Rng::new(3);
        for n in 0..3000 {
            let bytes: Vec<u8> = (0..n % 90).map(|_| (rng.next() >> 24) as u8).collect();
            let _ = DenseProgram::unpack(&bytes);
        }
    }
}
