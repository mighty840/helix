use crate::cpu::{Cpu, CpuError};
use crate::memory::{Memory, MEM_SIZE};
use helix_dense::{read_strand, DenseProgram, ReadReport};
use helix_ecc::{EccConfig, EccDecoder};
use helix_isa::{decode_instruction, encode_instruction, Codon, DnaSequence};
use thiserror::Error;

/// A decoded, ready-to-execute program.
#[derive(Debug)]
pub struct Program {
    /// Instructions as 4-codon arrays, ready for the CPU.
    pub instructions: Vec<[Codon; 4]>,
    /// Data words to preload into memory from address `data_base`.
    pub data: Vec<u16>,
    /// Address of the first data word.
    pub data_base: usize,
    /// Memory size the program needs, in words.
    pub memory_words: usize,
    /// Entry point instruction index.
    pub entry: usize,
}

impl Program {
    /// A program from a dense strand, its data sign-extended to 16 bits.
    pub fn from_dense(dense: &DenseProgram) -> Self {
        Self {
            instructions: dense.instructions.iter().map(encode_instruction).collect(),
            data: dense.data.iter().map(|&v| v as u16).collect(),
            data_base: usize::from(dense.base),
            memory_words: dense.memory_words,
            entry: 0,
        }
    }

    /// Memory of the size the program needs, with its data in place.
    pub fn memory(&self) -> Memory {
        let mut mem = Memory::with_size(self.memory_words);
        mem.load_data_at(self.data_base, &self.data);
        mem
    }

    /// A machine ready to run on `input`, which is in memory from address 0.
    /// An input that would overwrite the data is an error, and so is leaving
    /// the program without a HALT.
    pub fn machine(&self, input: &[u16], max_instructions: u64) -> Result<Cpu, CpuError> {
        let mut mem = self.memory();
        if input.len() > mem.size() {
            return Err(CpuError::InputTooLong {
                input: input.len(),
                memory: mem.size(),
            });
        }
        if !self.data.is_empty() && input.len() > self.data_base {
            return Err(CpuError::InputOverData {
                input: input.len(),
                base: self.data_base,
            });
        }
        mem.load_data(input);
        let mut cpu = Cpu::new(mem);
        cpu.pc = self.entry;
        cpu.max_instructions = max_instructions;
        cpu.needs_halt = true;
        Ok(cpu)
    }

    /// Run on `input`, as [`Program::machine`] prepares it. Returns the
    /// machine after a HALT.
    pub fn run_on(&self, input: &[u16], max_instructions: u64) -> Result<Cpu, CpuError> {
        let mut cpu = self.machine(input, max_instructions)?;
        cpu.run(&self.instructions)?;
        Ok(cpu)
    }
}

#[derive(Debug, Error)]
pub enum LoadError {
    #[error("dense strand: {0}")]
    Dense(#[from] helix_dense::ReadError),
    #[error("invalid DNA string: {0}")]
    InvalidDna(#[from] helix_isa::codon::DnaParseError),
    #[error("sequence too short to contain a valid program")]
    TooShort,
    #[error("ECC decode failed: {0}")]
    Ecc(#[from] helix_ecc::EccError),
    #[error("instruction decode failed: {0}")]
    Decode(#[from] helix_isa::DecodeError),
    #[error("codon count is not a multiple of 4")]
    UnalignedCodons,
    #[error("DNA decoded to 0 instructions")]
    NoInstructions,
}

pub struct ProgramLoader {
    config: EccConfig,
}

impl ProgramLoader {
    pub fn new(config: EccConfig) -> Self {
        Self { config }
    }

    /// Load a program directly from a raw instruction codon slice (no ECC, no DNA string).
    /// Used by the assembler and for tests.
    pub fn from_raw_codons(instr_codons: &[Codon]) -> Result<Program, LoadError> {
        if !instr_codons.len().is_multiple_of(4) {
            return Err(LoadError::UnalignedCodons);
        }
        let instructions = instr_codons
            .as_chunks::<4>()
            .0
            .iter()
            .map(|arr| {
                // Validate each instruction decodes without error.
                decode_instruction(arr)?;
                Ok(*arr)
            })
            .collect::<Result<Vec<_>, helix_isa::DecodeError>>()?;

        Ok(Program {
            instructions,
            data: Vec::new(),
            data_base: 0,
            memory_words: MEM_SIZE,
            entry: 0,
        })
    }

    /// Load a program from a DNA string with full ECC pipeline.
    pub fn from_dna_string(&self, dna: &str) -> Result<Program, LoadError> {
        let seq = DnaSequence::parse(dna)?;
        let codons: Vec<Codon> = seq.codons().collect();

        if codons.is_empty() {
            return Err(LoadError::TooShort);
        }

        let decoder = EccDecoder::new(self.config);
        let instr_codons = decoder.decode(&codons)?;
        if instr_codons.is_empty() {
            return Err(LoadError::NoInstructions);
        }

        Self::from_raw_codons(&instr_codons)
    }

    /// Load a dense strand (format v0.3) from one or more reads of it.
    pub fn from_dense_reads<S: AsRef<str>>(
        reads: &[S],
    ) -> Result<(Program, ReadReport), LoadError> {
        let reading = read_strand(reads)?;
        Ok((Program::from_dense(&reading.program), reading.report))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use helix_ecc::EccEncoder;
    use helix_isa::{encode_instruction, Instruction, Register};

    fn dense(instructions: &[Instruction], data: &[i16], base: u16) -> Program {
        Program::from_dense(&DenseProgram {
            instructions: instructions.to_vec(),
            data: data.to_vec(),
            bits: 4,
            base,
            memory_words: 1024,
        })
    }

    #[test]
    fn run_on_needs_a_halt() {
        use Instruction::{Halt, Imml, Jmp, Ret};
        let set = Imml(Register::R1, 7);
        let run = |i: &[Instruction]| dense(i, &[], 0).run_on(&[], 100);
        assert_eq!(run(&[set, Halt]).unwrap().regs[1], 7);
        assert_eq!(run(&[Jmp(2), Halt, Jmp(-1)]).unwrap().instr_count, 3);
        // Off the end, past the end, before the start.
        for program in [&[set][..], &[set, Jmp(5), Halt], &[set, Jmp(-2), Halt]] {
            let end = run(program);
            assert!(matches!(end, Err(CpuError::LeftProgram(_))), "{program:?}");
        }
        // Back to an address that is not in the program.
        let program = [set, Instruction::Push(Register::R1), Ret, Halt];
        assert!(matches!(run(&program), Err(CpuError::LeftProgram(4))));
        // The CPU itself still ends without an error, as it always did.
        let program = dense(&[set], &[], 0);
        assert!(Cpu::new(program.memory())
            .run(&program.instructions)
            .is_ok());
    }

    #[test]
    fn run_on_protects_the_data() {
        let program = dense(&[Instruction::Halt], &[1, -2, 3], 10);
        let cpu = program.run_on(&[9; 10], 100).unwrap();
        assert_eq!(cpu.memory.read_range(8, 5), [9, 9, 1, 0xFFFE, 3]);
        for n in [11, 500] {
            let end = program.run_on(&vec![9; n], 100);
            assert!(matches!(end, Err(CpuError::InputOverData { base: 10, .. })));
        }
        let program = dense(&[Instruction::Halt], &[], 0);
        assert!(program.run_on(&[9; 1024], 100).is_ok());
        let end = program.run_on(&[9; 1025], 100);
        assert!(matches!(end, Err(CpuError::InputTooLong { .. })));
    }

    #[test]
    fn load_raw_codons() {
        let instrs = [Instruction::Imml(Register::R1, 42), Instruction::Halt];
        let codons: Vec<Codon> = instrs.iter().flat_map(encode_instruction).collect();
        let prog = ProgramLoader::from_raw_codons(&codons).unwrap();
        assert_eq!(prog.instructions.len(), 2);
    }

    #[test]
    fn raw_codons_must_be_multiple_of_4() {
        let bad = vec![Codon::new(0), Codon::new(1), Codon::new(2)];
        assert!(matches!(
            ProgramLoader::from_raw_codons(&bad),
            Err(LoadError::UnalignedCodons)
        ));
    }

    #[test]
    fn load_dna_string_round_trip() {
        let instrs = [
            Instruction::Imml(Register::R1, 7),
            Instruction::Imml(Register::R2, 3),
            Instruction::Add(Register::R3, Register::R1, Register::R2),
            Instruction::Halt,
        ];
        let raw: Vec<Codon> = instrs.iter().flat_map(encode_instruction).collect();

        let config = EccConfig {
            tmr: false,
            block_size: 8,
            checksum: true,
        };
        let encoder = EccEncoder::new(config);
        let encoded_codons = encoder.encode(&raw);

        // Convert to DNA string.
        let dna: String = encoded_codons.iter().flat_map(|c| c.to_dna()).collect();

        let loader = ProgramLoader::new(config);
        let prog = loader.from_dna_string(&dna).unwrap();

        // First 4 instructions match (rest are NOP padding).
        assert!(prog.instructions.len() >= 4);
        for (i, instr) in instrs.iter().enumerate() {
            let decoded = decode_instruction(&prog.instructions[i]).unwrap();
            assert_eq!(decoded, *instr);
        }
    }
}
