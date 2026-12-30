# Helix

DNA-encoded algorithm storage and execution system.

Programs are compiled to an ACGT nucleotide sequence, decoded back, and executed on a software virtual machine. The design targets storage in aqueous or encapsulated DNA.

> **Scope:** everything in this repository runs in software. No sequence has been synthesized, stored or sequenced. The "DNA" is a string of A, C, G and T in memory, and storage errors are injected by `helix-sim` at rates you choose.

## Architecture

```
.hx source
    │
    ▼ helix-asm (parse + resolve + encode)
raw codons
    │
    ▼ helix-bio (GC/homopolymer/repeat optimization)
bio-safe codons
    │
    ▼ helix-ecc (SYNC + Reed-Solomon + TMR)
DNA string  ──────────────────────────── (storage: simulated by helix-sim)
    │
    ▼ helix-ecc (decode: TMR vote + RS correction + SYNC resync)
raw codons
    │
    ▼ helix-vm (decode + execute)
result
```

## Crates

| Crate | Purpose |
|-------|---------|
| `helix-isa` | Instruction set, 4-codon encoding, GF tables |
| `helix-ecc` | Reed-Solomon, TMR, SYNC marker pipeline |
| `helix-bio` | Bio-safety linter and synonymous-codon optimizer |
| `helix-dense` | Dense strand format: one strand for a program and its data, read back from damaged reads |
| `helix-asm` | Assembler: `.hx` source → DNA string |
| `helix-vm` | Virtual machine: DNA → execute |
| `helix-sim` | Error-injection simulation and recovery metrics |

## Encoding

| Layer | Detail |
|-------|--------|
| Base alphabet | A C G T (2 bits each) |
| Codon | 3 bases = 6 bits, 64 possible values |
| Instruction | 4 codons = 24 bits (opcode + 3 fields) |
| Registers | R0–R7 (R0 hardwired zero) |
| ISA | 32 opcodes: arithmetic, logic, memory, branch, call/ret |

### Error Correction (5 layers)

1. **Codon degeneracy** — opcodes 0x00–0x0F have synonymous codons
2. **SYNC markers** — 4-codon pattern inserted every 8 instructions for frame sync
3. **Reed-Solomon** — RS(10,8) over GF(2⁶) on the opcode codon of each instruction; corrects 1 wrong opcode codon per block of 8 instructions (operand codons are protected only by TMR)
4. **TMR** — Triple Modular Redundancy: three copies back to back, split by length, majority vote per codon
5. **Program checksum** (v0.2) — a CRC-16 footer over the program's canonical form, so a change that alters the program is refused instead of run. Strands from v0.1.x have no footer: read them with `--no-checksum`

### Dense Strands (v0.3)

A program and up to about 1,100 bytes of program and data together, such as the weights of a small
neural network, fit one strand of 4,960 letters (SPEC.md section 14). One sparse parity-check code
covers the whole strand, marker letters keep the reader in step after missing or extra letters,
several noisy reads are combined, and a 32-bit checksum decides. All damage tests are simulated.

```bash
# program + weights file -> strand
cargo run --release --bin helix-asm -- net.hx --dense --weights net.weights --letters 4960 -o net.dna
# strand, or a file of damaged reads, + picture -> digit
cargo run --release --bin helix-vm -- net.dna --dense --image images.idx --index 7
# how often damaged reads are repaired (simulated)
cargo run --release -p helix-dense --example recovery -- net.dna 100
```

`examples/digit-dna/` has a complete one: a network that reads handwritten digits, on 4,960 letters.

### Bio-Safety Constraints

| Constraint | Limit |
|------------|-------|
| GC content | 40–60% per 100 nt window |
| Homopolymer run | ≤ 4 identical bases |
| Dinucleotide repeat | ≤ 4 repeats |
| Palindrome (hairpin) | ≤ 8 bp |

The bio optimizer swaps synonymous opcode codons to satisfy these constraints.

## Quick Start

```bash
# Build everything
cargo build --workspace -j4

# Assemble a program (outputs DNA string)
cargo run --bin helix-asm -- examples/fibonacci.hx

# Assemble and run (pass the DNA string to the VM)
cargo run --bin helix-vm -- \
  "$(cargo run --bin helix-asm -- examples/fibonacci.hx 2>/dev/null)"

# Trace every instruction as it executes
cargo run --bin helix-vm -- --trace \
  "$(cargo run --bin helix-asm -- examples/gcd.hx 2>/dev/null)"

# Simulate DNA storage errors (each run is judged by executing the program:
# correct, detected, or silent wrong)
cargo run --bin helix-sim -- \
  "$(cargo run --bin helix-asm -- examples/gcd.hx 2>/dev/null)" \
  --sub-rate 0.005 --runs 50

# Run model weights demo
cargo run --example weights --manifest-path helix-vm/Cargo.toml
```

## Algorithm Examples

Programs in `examples/` use the Helix assembly language (`.hx`):

| File | Algorithm | Result |
|------|-----------|--------|
| `fibonacci.hx` | Iterative Fibonacci | R1 = F(10) = 55 |
| `gcd.hx` | Euclidean GCD | R1 = GCD(48, 18) = 6 |
| `sum_array.hx` | Array summation | R3 = 150 |
| `bubble_sort.hx` | Bubble sort | arr[0..7] sorted in-place |

All four give these results both in the in-memory tests and through the DNA string
(`helix-asm/tests/assemble_run.rs`). Since v0.1.1 the `.data` section travels in the DNA as a short
loader prologue that stores each word before the program starts (see SPEC.md section 8.2). In v0.1.0
it did not, so `sum_array` and `bubble_sort` only worked in-memory there.

### Assembly Language (`.hx`)

```asm
.program "my_program"
.version 1
.memory 256          ; optional: memory words to allocate
.data
arr: .words 1, 2, 3  ; data section (loaded at addr 0)
.text
.entry main          ; entry point label

main:
    IMML R1, 42      ; R1 = 42 (low byte)
    IMMH R1, 0       ; R1 high byte = 0
    HALT
```

**Branches use labels** — the assembler resolves offsets automatically:

```asm
loop:
    CMP  R1, R2
    BGE  done        ; branch to label
    INC  R1, R1
    JMP  loop
done:
    HALT
```

## Model Weights Storage

The `helix-vm/examples/weights.rs` demo shows how neural network weights can be stored as DNA:

- Quantize f32 weights → 6-bit values (0–63, one value per codon)
- Encode as 3 nucleotides per weight
- 20 weights → 60 nucleotides
- MSE from 6-bit quantization: 0.0000629 for the demo's 20 values
- No error correction is applied in this demo

```bash
cargo run --example weights --manifest-path helix-vm/Cargo.toml
```

## Tests

```bash
# All tests
cargo test --workspace -j4

# Specific crate
cargo test -p helix-vm -j4

# Integration tests only
cargo test --test programs -p helix-vm -j4
```

Test coverage:

| Crate | Unit | Integration | E2E |
|-------|------|-------------|-----|
| helix-isa | encode/decode, GF tables | all-opcode roundtrip | — |
| helix-ecc | RS, TMR, SYNC | pipeline + error correction | — |
| helix-bio | GC, homopolymer, palindrome | constraint scanning | — |
| helix-asm | parser, resolver, emitter | assemble+run programs | — |
| helix-vm | CPU, memory, loader | fibonacci, gcd, sort | — |
| helix-sim | injection, metrics | — | assemble→inject→recover |

## Specification

See [`SPEC.md`](SPEC.md) for the full technical specification.
