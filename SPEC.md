# Helix — DNA-Encoded Instruction Set Architecture

> **Status (v0.2.1).** This document is the
> design. Everything in the repository runs in software: no sequence has been
> synthesized, stored or sequenced, and storage errors exist only as
> `helix-sim` injections. Implemented:
> the ISA and codon mapping (sections 2 to 4), the GC, homopolymer, dinucleotide
> repeat and palindrome checks with synonymous-codon swaps (5.2, partly 5.3),
> SYNC markers, Reed-Solomon over opcode codons and TMR (section 6), the
> program checksum footer (7.4), the assembler and the VM. Planned, not
> implemented: the strand header and PCR primers (section 7), output formats other than a raw DNA string
> (8.3), the melting-temperature and inverted-repeat checks and NOP spacers
> (5.2, 5.3), the `--profile cell` rules (5.5), and the wet-lab steps of the
> walkthrough (section 13). Known gap: SYNC search runs at codon-aligned
> positions only, so a single insertion or deletion is not re-framed.
>
> Changed in v0.1.1: the `.data` section and a non-zero `.entry` now travel in
> the DNA as a loader prologue (8.2); TMR copies are stored back to back and
> split by length instead of by a `TGA` separator, which could also occur
> inside instructions (6.2, layer 4); v0.1.0 strands still decode.
>
> Changed in v0.2: a CRC-16 checksum footer over the program's canonical form
> (7.4), on by default; `--no-checksum` writes and reads v0.1.x strands, which
> are then byte-identical to v0.1.1 output. `helix-sim` judges each run by
> executing the recovered program (10.2).
>
> Added in v0.3: the dense strand format, one strand for a program and its data
> (section 14, crate `helix-dense`). The v0.2 format is unchanged. The VM's memory
> size and instruction limit became settings (9.1, 9.4).

## 1. Overview

Helix is a system for encoding executable algorithms as synthetic DNA
sequences stored in aqueous solution. It comprises an ISA, an
assembler/compiler toolchain, error correction layers, physical stability
constraints, and a virtual machine (with future FPGA synthesis target).

The goal is to store simple, important algorithms (sorting, searching, sliding
window, etc.) as synthetic DNA in encapsulated aqueous storage, retrieve them
via sequencing, and execute them on a software or hardware decoder.

### 1.1 Design Principles

- **Physical stability** — sequences must be chemically stable in aqueous
  storage; encoding avoids motifs prone to hydrolysis, secondary structures,
  or synthesis/sequencing errors.
- **Error resilience** — DNA synthesis, storage, and sequencing introduce
  errors; the encoding must tolerate substitutions, insertions, and deletions.
- **Simplicity** — a minimal register machine sufficient for fundamental
  algorithms, not a general-purpose application platform.
- **Determinism** — same input always produces the same output; no
  floating-point, no undefined behavior.

### 1.2 Non-Goals

- General-purpose OS or application code
- Self-modifying code (future research direction)
- Direct biological computation (we use DNA as storage, not as a compute medium)
- In-vivo (living cell) storage (future extension; see Section 5.5)

---

## 2. Nucleotide Encoding

### 2.1 Base Mapping

```
Adenine  (A) = 0b00
Cytosine (C) = 0b01
Guanine  (G) = 0b10
Thymine  (T) = 0b11
```

### 2.2 Codons

A codon is a triplet of nucleotides — 6 bits, 64 possible values.

```
Example: GCA = 10 01 00 = 0x24 = 36
```

Codons are the atomic unit of the ISA. All instruction fields are codon-aligned.

### 2.3 Codon Table Partitioning

| Range (decimal) | Count | Purpose                          |
|------------------|-------|----------------------------------|
| 0–31             | 32    | Opcodes                          |
| 32–47            | 16    | Register refs / addressing modes |
| 48–55            | 8     | Control codons (start, stop, sync, ECC) |
| 56–63            | 8     | Reserved / padding               |

The exact codon-to-value mapping is defined in Section 4 (Codon Assignment
Table) and is designed to maximize Hamming distance between frequently-used
codons and to satisfy biological constraints.

---

## 3. Instruction Set Architecture

### 3.1 Registers

| Register | Name | Description                  |
|----------|------|------------------------------|
| R0       | ZERO | Hardwired to 0 (writes ignored) |
| R1       | GP1  | General purpose              |
| R2       | GP2  | General purpose              |
| R3       | GP3  | General purpose              |
| R4       | GP4  | General purpose              |
| R5       | GP5  | General purpose              |
| R6       | GP6  | General purpose              |
| R7       | ACC  | Accumulator / return value   |

Registers are 16-bit unsigned integers. This keeps the machine simple and
the DNA sequences short. 32-bit mode is a future extension.

### 3.2 Instruction Format

Fixed-width: 4 codons = 24 bits per instruction.

```
┌────────────┬────────────┬────────────┬────────────┐
│  Codon 1   │  Codon 2   │  Codon 3   │  Codon 4   │
│  OPCODE    │  DST/FLAGS │  SRC1/IMM  │  SRC2/IMM  │
│  6 bits    │  6 bits    │  6 bits    │  6 bits    │
└────────────┴────────────┴────────────┴────────────┘
 = 12 nucleotides per instruction
```

**Field semantics vary by instruction type:**

#### R-type (register-register)
```
[opcode:6][rd:3 | flags:3][rs1:3 | pad:3][rs2:3 | pad:3]
```

#### I-type (immediate)
```
[opcode:6][rd:3 | flags:3][imm8:8 (spanning codon3 + codon4 partial)][pad:2]
```

Note: The 6-bit codon boundaries are always preserved at the DNA level. The
sub-codon bit fields above describe the *logical* interpretation within each
codon.

#### I-type (alternate encoding for full 8-bit immediate)
```
[opcode:6][rd:3 | mode:3][imm_hi:6][imm_lo:6]
```
Where the 12 bits from codons 3-4 encode a value, but only the low 8 bits are
used as the immediate (top 4 bits = ECC/parity for the immediate value).

### 3.3 Instruction Listing

#### Arithmetic
| Mnemonic | Opcode | Type | Description                      |
|----------|--------|------|----------------------------------|
| ADD      | 0x00   | R    | Rd = Rs1 + Rs2                   |
| SUB      | 0x01   | R    | Rd = Rs1 - Rs2 (wrapping)        |
| MUL      | 0x02   | R    | Rd = (Rs1 * Rs2) & 0xFFFF       |
| DIV      | 0x03   | R    | Rd = Rs1 / Rs2 (trap on div/0)  |
| MOD      | 0x04   | R    | Rd = Rs1 % Rs2 (trap on div/0)  |
| INC      | 0x05   | R    | Rd = Rs1 + 1                     |
| DEC      | 0x06   | R    | Rd = Rs1 - 1                     |

#### Bitwise
| Mnemonic | Opcode | Type | Description                      |
|----------|--------|------|----------------------------------|
| AND      | 0x07   | R    | Rd = Rs1 & Rs2                   |
| OR       | 0x08   | R    | Rd = Rs1 \| Rs2                  |
| XOR      | 0x09   | R    | Rd = Rs1 ^ Rs2                   |
| NOT      | 0x0A   | R    | Rd = ~Rs1                        |
| SHL      | 0x0B   | R    | Rd = Rs1 << Rs2                  |
| SHR      | 0x0C   | R    | Rd = Rs1 >> Rs2 (logical)        |

#### Comparison
| Mnemonic | Opcode | Type | Description                      |
|----------|--------|------|----------------------------------|
| CMP      | 0x0D   | R    | Set flags: Rs1 - Rs2            |

CMP sets internal flags register (zero, negative, carry) used by branch
instructions.

#### Memory
| Mnemonic | Opcode | Type | Description                          |
|----------|--------|------|--------------------------------------|
| LOAD     | 0x0E   | R    | Rd = memory[Rs1]                     |
| STORE    | 0x0F   | R    | memory[Rs1] = Rs2                    |
| PUSH     | 0x10   | R    | SP--; memory[SP] = Rs1               |
| POP      | 0x11   | R    | Rd = memory[SP]; SP++               |

Memory is word-addressed (16-bit words). Address space: 1024 words (2 KB) by
default, up to 32,768 for a dense strand (section 14).
Stack pointer (SP) is internal, initialized to top of memory.

#### Immediate
| Mnemonic | Opcode | Type | Description                          |
|----------|--------|------|--------------------------------------|
| IMML     | 0x12   | I    | Rd[7:0] = imm8 (load low byte)      |
| IMMH     | 0x13   | I    | Rd[15:8] = imm8 (load high byte)    |

To load a 16-bit constant, use IMML then IMMH.

#### Control Flow
| Mnemonic | Opcode | Type | Description                          |
|----------|--------|------|--------------------------------------|
| JMP      | 0x14   | I    | PC = PC + sign_extend(imm8)          |
| BEQ      | 0x15   | I    | If zero flag: PC += sign_extend(imm8)|
| BNE      | 0x16   | I    | If !zero flag: PC += sign_extend(imm8)|
| BLT      | 0x17   | I    | If negative flag: PC += sign_extend(imm8)|
| BGE      | 0x18   | I    | If !negative flag: PC += sign_extend(imm8)|
| CALL     | 0x19   | I    | PUSH PC+1; PC += sign_extend(imm8)  |
| RET      | 0x1A   | R    | POP PC                               |

Branch offsets are in instruction units (not nucleotides), relative to current
PC.

#### Special
| Mnemonic | Opcode | Type | Description                          |
|----------|--------|------|--------------------------------------|
| NOP      | 0x1B   | -    | No operation                         |
| HALT     | 0x1C   | -    | Stop execution                       |
| SYNC     | 0x1D   | -    | ECC sync marker (see Section 6)      |
| ECCP     | 0x1E   | -    | ECC parity instruction (see Section 6)|
| TRAP     | 0x1F   | -    | Software trap (error/debug)          |

---

## 4. Codon Assignment Table

The mapping from 64 DNA codons to ISA values is designed with these priorities:

1. **Hamming distance** — codons for different opcodes should differ by >= 2
   nucleotides where possible, so a single-nucleotide substitution is
   detectable.
2. **GC balance** — the codon table should distribute GC-rich and AT-rich
   codons across all instruction types so programs naturally achieve ~50% GC.
3. **Biological avoidance** — the biological start codon (ATG) and stop codons
   (TAA, TAG, TGA) are assigned to control functions (SYNC, delimiters) so
   they never appear unexpectedly in instruction streams.

### 4.1 Reserved Biological Codons

| DNA Codon | Binary  | Assignment          |
|-----------|---------|---------------------|
| ATG       | 001110  | PROGRAM_START marker|
| TAA       | 110000  | PROGRAM_END marker  |
| TAG       | 110010  | BLOCK_END marker    |
| TGA       | 111000  | SECTION_SEPARATOR   |

Design intent: these codons should not appear in instruction opcode positions.
In v0.1.x none of these markers is written (v0.1.0 used `TGA` as the TMR
separator; v0.1.1 only reads it in old strands), and `ATG` (value 14) is the
primary codon of LOAD, so this table is not enforced.

### 4.2 Degeneracy (Synonymous Codons)

Like biological DNA, multiple codons may encode the same logical value. This
provides:

- **Error tolerance** — a single-nucleotide substitution in a synonymous codon
  still decodes to the correct value.
- **Bio-safety tuning** — the assembler can choose among synonymous codons to
  fix GC content, avoid restriction sites, or break homopolymer runs.

In v0.1.x (`helix-isa/src/table.rs`), opcodes 0x00–0x0F each have one
synonymous codon (the opcode value + 32, which changes the first base from A
to G); opcodes 0x10–0x1F have no synonym.

---

## 5. Sequence Stability and Storage

### 5.1 Storage Medium

Helix DNA programs are stored in **cell-free aqueous solution**, not inside
living organisms. This simplifies the system (no concerns about transcription,
translation, or host interference) but introduces its own stability
requirements.

Supported storage methods, in order of durability:

| Method                      | Durability         | Conditions              |
|-----------------------------|--------------------|------------------------|
| Silica-encapsulated DNA     | Thousands of years | Room temperature, dry   |
| Lyophilized (freeze-dried)  | Decades            | Room temperature, dry   |
| TE buffer at -20°C          | Decades            | Freezer                 |
| TE buffer at 4°C            | Years              | Refrigerator            |
| Deionized water at -20°C    | Years              | Freezer                 |
| Deionized water at 4°C      | Months             | Refrigerator            |
| Deionized water at RT       | Weeks–months       | Room temperature        |

**Recommended default:** Silica nanoparticle encapsulation (following the
"DNA of Things" approach by Grass et al.). The DNA is encapsulated in silica
microspheres that protect against hydrolysis, nuclease contamination, and UV
damage. Retrieval is done by dissolving the silica shell in buffered HF or
fluoride solution, then PCR-amplifying the released DNA.

**Budget option:** Lyophilized DNA on filter paper or in microtubes. Stable
for decades if kept dry and dark. Rehydrate in TE buffer before sequencing.

### 5.2 Sequence Constraints

Even without biological concerns, the DNA sequence must satisfy physical and
chemical constraints for reliable synthesis, storage, and sequencing:

| Constraint                        | Threshold               | Reason                          |
|-----------------------------------|-------------------------|---------------------------------|
| GC content per 100nt window       | 40%–60%                 | Synthesis yield, thermal stability |
| Homopolymer runs                  | <= 4 identical bases    | Synthesis/sequencing accuracy   |
| Palindromic sequences             | <= 8bp                  | Prevent hairpin formation       |
| Inverted repeats                  | <= 10bp within 50bp     | Prevent secondary structures    |
| Melting temperature uniformity    | ±5°C across 200nt windows | Even PCR amplification       |
| Dinucleotide repeats              | <= 4 repeats (e.g., ATATATAT) | Polymerase slippage    |

Note: Biological constraints (ORFs, promoters, restriction enzyme sites) are
NOT required for aqueous storage but are available as optional linter rules
via `--profile cell` for future in-vivo storage extensions (see Section 5.5).

### 5.3 Stability Linter Pipeline

```
Assembled DNA
    │
    ├──▶ GC window scan ──▶ swap synonymous codons to rebalance
    ├──▶ Homopolymer scan ──▶ swap synonymous codons to break runs
    ├──▶ Secondary structure scan ──▶ swap synonymous codons
    ├──▶ Dinucleotide repeat scan ──▶ swap synonymous codons
    ├──▶ Tm uniformity check ──▶ adjust GC locally
    │
    └──▶ PASS / FAIL + report
```

If a constraint cannot be satisfied by synonymous codon substitution alone, the
linter inserts NOP instructions (which have multiple synonymous encodings) as
spacers.

### 5.4 Retrieval Pipeline

```
Encapsulated DNA (silica, lyophilized, or in solution)
    │
    ├──▶ Release DNA (dissolve silica shell / rehydrate)
    ├──▶ PCR amplify using Helix-specific primers
    ├──▶ Sequence (Nanopore for speed, Illumina for accuracy)
    ├──▶ Base-call and output raw nucleotide string
    │
    └──▶ Feed into Helix VM decoder
```

### 5.5 Future Extension: In-Vivo Cell Storage

For future work, DNA programs could be integrated into living cells (E. coli,
yeast, etc.) at neutral genomic loci. This would require additional biological
safety constraints:

- Avoid open reading frames (ORFs) in all 6 reading frames
- Avoid promoter motifs (TATA box, Pribnow box, etc.)
- Avoid restriction enzyme recognition sites
- Avoid ribosome binding sites (Shine-Dalgarno sequences)

These rules are implemented in `helix-bio` and activated with
`--profile cell --organism ecoli|yeast|human`.

---

## 6. Error Correction

### 6.1 Error Model

DNA storage errors from synthesis, aqueous/encapsulated storage, and sequencing:

Rates below are design assumptions without a cited source; `helix-sim` uses
whatever rates are passed to it.

| Error Type    | Typical Rate | Description                        |
|---------------|-------------|------------------------------------|
| Substitution  | ~0.1–1%     | One nucleotide replaced by another |
| Deletion      | ~0.01–0.5%  | One nucleotide dropped             |
| Insertion     | ~0.01–0.5%  | One extra nucleotide inserted      |

### 6.2 Layered Error Correction

#### Layer 1: Codon Degeneracy (Hamming-like)

Design intent: synonymous codons are assigned such that single-nucleotide
substitutions within a codon either still decode to the same value (silent
mutation) or decode to an invalid/detectable value.

In v0.1.x codon values are plain binary, so this holds only partly: for opcodes
0x00–0x0F, a substitution that turns the first base into its synonym's first
base is silent, while most other substitutions produce a different valid opcode
(for example `AAA` ADD becomes `CAA` PUSH).

#### Layer 2: SYNC Markers

A SYNC instruction is inserted every 8 instructions. The SYNC codon pattern is
a fixed, easily recognizable sequence that cannot appear in normal instruction
encodings.

```
SYNC pattern: [SYNC_opcode][0x2A][0x15][0x2A]
              = specific 12-nucleotide motif
```

Purpose: after an insertion or deletion corrupts the reading frame, the decoder
scans forward for the next SYNC marker to re-establish codon alignment. Data
between two SYNCs that can't be decoded is marked as a damaged block.

#### Layer 3: Reed-Solomon Codes

Instructions are grouped into blocks of 8. Each block is followed by 2 parity
instructions (ECCP), computed as Reed-Solomon parity over the 8 data
instructions treated as symbols in GF(2^6).

```
[SYNC][I0][I1][I2][I3][I4][I5][I6][I7][ECCP]
```

In v0.1.x the Reed-Solomon symbols are the opcode codons (codon 0) of the 8
data instructions, and one ECCP instruction carries both parity symbols in its
last two codons. This corrects 1 wrong opcode codon per block. Operand codons
are not covered by RS; only TMR protects them.

#### Layer 4: Triple Modular Redundancy (TMR)

The entire program is stored as 3 independent copies on the DNA strand. The
decoder reads all three and performs majority voting per codon.

```
5'─[PRIMER]─[HEADER]─[COPY_A]─TGA─[COPY_B]─TGA─[COPY_C]─[FOOTER]─[PRIMER]─3'
```

In v0.1.1 the strand is `[COPY_A][COPY_B][COPY_C]`, back to back with no
primers, header, footer or separators. The decoder splits it into thirds by
length; every copy is a whole number of 40-codon blocks, so a stream of `3L`
codons splits exactly. A stream in the v0.1.0 layout (`3L + 2` codons with
`TGA` at positions `L` and `2L + 1`) is still accepted. Any other length means
codons were inserted or deleted, and decoding fails. The `TGA` separator was
dropped because value 56 can also occur inside instruction fields, where it
cut a copy apart.

For algorithms where strand space is limited, TMR can be reduced to 2 copies
(detection only) or omitted (relying on RS codes alone).

### 6.3 Error Correction Pipeline (Decoder Side)

```
Raw nucleotide sequence
    │
    ├──▶ Primer detection and trimming
    ├──▶ Header parsing (magic, version, block count, checksum)
    ├──▶ TMR alignment (if 3 copies: majority vote per instruction)
    ├──▶ SYNC marker scan and frame alignment
    ├──▶ RS decode per block (correct up to 1 error/block)
    ├──▶ Codon-level validation (check against valid codon set)
    │
    └──▶ Decoded instruction stream (or UNRECOVERABLE error)
```

---

## 7. Program Structure on DNA

> **Planned.** Primers, header and footer are not implemented in v0.1.x. The
> strand is the ECC body only (section 7.3), repeated three times when TMR is on.

### 7.1 Strand Layout

```
5'──[FWD_PRIMER]──[HEADER]──[BODY]──[FOOTER]──[REV_PRIMER]──3'
```

### 7.2 Header (8 codons = 48 nucleotides)

| Field           | Codons | Description                                  |
|-----------------|--------|----------------------------------------------|
| Magic           | 2      | Fixed identifier: marks this as a Helix program |
| Version         | 1      | ISA version (major.minor in 6 bits)          |
| Flags           | 1      | TMR mode, ECC level, word size               |
| Block count     | 1      | Number of instruction blocks                 |
| Data length     | 1      | Total instruction count (excluding ECC/SYNC) |
| Memory required | 1      | Minimum memory words needed                  |
| Header checksum | 1      | XOR of all preceding header codons           |

### 7.3 Body

Sequence of instruction blocks, each structured as:

```
[SYNC][I0][I1][I2][I3][I4][I5][I6][I7][ECCP]
 1     8 instructions                   1 (2 parity symbols)
 = 10 instructions × 4 codons = 40 codons = 120 nucleotides per block
```

A short last block is padded with NOPs to 8 instructions.

If TMR is enabled, the body (footer included) is repeated 3 times, back to back.

### 7.4 Footer (4 codons = 12 nucleotides)

Implemented in v0.2 (`helix-ecc/src/checksum.rs`). The footer follows the last
block, inside the body, so TMR stores and votes it like the rest:

| Field             | Codons | Description                                    |
|-------------------|--------|------------------------------------------------|
| End marker        | 1      | `TAA` (48), which no instruction starts with   |
| Program checksum  | 3      | CRC-16/CCITT-FALSE, split 4 + 6 + 6 bits       |

The CRC covers the decoded data of every block (NOP padding included) in
canonical form: each instruction is decoded and re-encoded with its primary
opcode codon and zeroed padding. A change the decoder ignores anyway (padding
bits, unused fields, a synonymous opcode codon) keeps the checksum valid; a
change to what the program means fails it, apart from a 1 in 65,536 chance of
a collision for a random change. On post 1's program with one copy, all 396
one-letter changes give no silent wrong program (`helix-sim/tests/e2e.rs`).
The CRC is the one ferrite-sdk uses for its chunks (polynomial 0x1021, initial
value 0xFFFF).

### 7.5 Primers

Flanking PCR primer regions (20–25 nucleotides each) enable selective
amplification of the program from a mixed DNA pool. Primers are:

- Unique to the Helix system (designed to not match common genomes)
- Enable selective retrieval even if DNA is contaminated with environmental DNA
- Not part of the encoded program

---

## 8. Assembler

### 8.1 Source Language

Helix assembly (`.hx` files) uses a simple line-oriented syntax:

```asm
; Comment
.program "bubble_sort"      ; Program metadata
.version 1                  ; ISA version
.memory 64                  ; Minimum memory words needed

.data                       ; Data section (loaded into memory at addr 0)
    array: .words 5, 3, 8, 1, 4

.text                       ; Code section
.entry main                 ; Entry point label

main:
    IMML  R1, 0             ; R1 = array base address
    IMML  R2, 5             ; R2 = array length
    CALL  bubble_sort
    HALT

bubble_sort:
    SUB   R3, R2, R0        ; i = len
outer:
    IMML  R4, 0             ; j = 0
inner:
    INC   R4, R4            ; j++
    CMP   R4, R3
    BGE   end_inner
    ; load arr[j] and arr[j-1]
    DEC   R5, R4            ; R5 = j-1
    ADD   R5, R1, R5        ; addr(j-1)
    LOAD  R5, R5            ; R5 = arr[j-1]
    ADD   R6, R1, R4        ; addr(j)
    LOAD  R6, R6            ; R6 = arr[j]
    CMP   R5, R6
    BGE   no_swap           ; if arr[j-1] <= arr[j], skip (unsigned)
    JMP   inner             ; (actually BLE, skip swap)
no_swap:
    ; swap arr[j-1] and arr[j]
    ADD   R7, R1, R4
    STORE R7, R5            ; arr[j] = old arr[j-1]
    DEC   R7, R4
    ADD   R7, R1, R7
    STORE R7, R6            ; arr[j-1] = old arr[j]
    JMP   inner
end_inner:
    DEC   R3, R3            ; i--
    IMML  R5, 1
    CMP   R3, R5
    BGE   outer             ; if i > 1, continue
    RET
```

### 8.2 Assembly Pipeline

```
.hx source
    │
    ├──▶ Parse (labels, directives, instructions)
    ├──▶ Resolve labels to offsets
    ├──▶ Prepend the loader prologue (v0.1.1: .data words and .entry)
    ├──▶ Encode instructions to binary (24-bit words)
    ├──▶ Group into blocks, insert SYNC markers
    ├──▶ Compute RS parity per block
    ├──▶ Optionally replicate for TMR
    ├──▶ Add header and footer
    ├──▶ Map binary to codon sequences
    ├──▶ Map codons to DNA nucleotides
    ├──▶ Run bio-safety linter (swap synonymous codons as needed)
    ├──▶ Add PCR primers
    │
    └──▶ Output: DNA sequence (.dna file) + assembly listing (.lst)
```

In v0.1.1 the order is: parse, resolve, prologue, encode, bio swaps, SYNC and
RS per block, TMR. Header, footer, primers and the output files below are
planned.

**Loader prologue (v0.1.1).** The DNA carries only instructions, so the data
section travels as code that writes it. For each `.data` word the assembler
emits `IMML R7, lo; IMMH R7, hi; STORE R6, R7; INC R6, R6`, storing the words
at addresses 0, 1, 2, ...; then `ADD R6, R0, R0` and `ADD R7, R0, R0` reset
the two scratch registers. If `.entry` is not the first instruction, a `JMP`
to it follows. None of these instructions changes the flags. A program with
no data and entry 0 gets no prologue, so its DNA is unchanged.

### 8.3 Output Formats

> **Planned.** v0.1.x writes only the raw DNA string (to stdout or `-o FILE`),
> with a summary on stderr.

| Format  | Extension | Description                              |
|---------|-----------|------------------------------------------|
| DNA     | `.dna`    | Raw nucleotide string (ACGT only)        |
| FASTA   | `.fasta`  | Standard bioinformatics format           |
| Binary  | `.hxb`    | Raw binary (pre-DNA encoding)            |
| Listing | `.lst`    | Human-readable: address, binary, DNA, asm|
| Report  | `.rpt`    | Bio-safety report + ECC summary          |

---

## 9. Virtual Machine

### 9.1 Architecture

The Helix VM decodes and executes DNA sequences in software.

```
┌─────────────────────────────────────────┐
│              Helix VM                    │
│                                         │
│  ┌───────────┐  ┌───────────────────┐   │
│  │  Decoder   │  │  Register File    │   │
│  │ DNA→codon  │  │  R0-R7 (16-bit)  │   │
│  │ codon→inst │  │  PC, SP, FLAGS   │   │
│  └─────┬─────┘  └────────┬──────────┘   │
│        │                  │              │
│  ┌─────▼──────────────────▼──────────┐   │
│  │         Execution Engine           │   │
│  │   ALU  │  Memory  │  Control      │   │
│  └────────┴──────────┴───────────────┘   │
│                                         │
│  ┌───────────────────────────────────┐   │
│  │ Memory (default 1024 16-bit words)│   │
│  └───────────────────────────────────┘   │
└─────────────────────────────────────────┘
```

### 9.2 Execution Lifecycle

1. Load `.dna` file
2. Strip primers (planned)
3. Parse header, validate magic and checksum (planned)
4. If TMR: split into three copies by length, majority vote
5. For each block: find SYNC, RS-decode, extract instructions
6. Fail if no instructions were decoded
7. Execute from instruction 0; the loader prologue (8.2) writes the data
   section and jumps to the entry point
8. Execute fetch-decode-execute loop until HALT or TRAP (`helix-vm` exits
   with status 1 on a trap; `--trace` prints every instruction)

### 9.3 Traps and Errors

| Trap Code | Name              | Cause                         |
|-----------|-------------------|-------------------------------|
| 0x00      | HALT              | Normal termination            |
| 0x01      | DIV_ZERO          | Division or modulo by zero    |
| 0x02      | STACK_OVERFLOW    | SP below address 0            |
| 0x03      | STACK_UNDERFLOW   | SP above initial value        |
| 0x04      | INVALID_ADDRESS   | Memory access out of bounds   |
| 0x05      | INVALID_OPCODE    | Unrecognized instruction      |
| 0x06      | ECC_FAILURE       | Unrecoverable data corruption |

### 9.4 Execution Limits

To prevent infinite loops (important for untrusted retrieved sequences):

- **Max instructions**: configurable, default 1,000,000
- **Max memory**: configurable, default 1024 words; a dense strand states its size
- **Max stack depth**: 256 words

---

## 10. Error Simulation

The `helix-sim` tool injects realistic DNA storage errors into `.dna` files for
testing the decoder's error correction.

### 10.1 Error Injection Modes

| Mode          | Description                                          |
|---------------|------------------------------------------------------|
| Substitution  | Replace random nucleotides (configurable rate)       |
| Deletion      | Remove random nucleotides                            |
| Insertion     | Insert random nucleotides at random positions        |
| Composite     | All three at configurable independent rates          |
| Burst         | Concentrated errors in a random region (simulates    |
|               | localized DNA damage)                                |

### 10.2 Metrics

After decoding an error-injected sequence, the simulator reports (v0.2):

- Instructions recovered by ECC, compared with the originals, with the
  checksum ignored (comparable to v0.1.x numbers)
- The outcome, judged by running the program: **correct** (the recovered
  program ends in the same registers, memory and exit as the original),
  **detected** (decoding, the checksum, loading or running fails visibly), or
  **silent wrong** (it runs and ends differently, with no error)
- With `--runs N`, the average instruction recovery and the count of each
  outcome

Planned, not implemented: blocks recovered by RS vs. TMR, and SYNC
re-alignment events.

---

## 11. Crate Structure

```
helix/
├── Cargo.toml              (workspace)
├── SPEC.md                 (this file)
├── helix-isa/              ISA definitions, codon tables, encoding/decoding
│   └── src/
│       ├── lib.rs
│       ├── codon.rs        Codon type, nucleotide mapping
│       ├── instruction.rs  Instruction types, opcode enum
│       ├── encode.rs       Instruction → codon sequence
│       ├── decode.rs       Codon sequence → instruction
│       └── table.rs        Codon assignment table generation
├── helix-asm/              Assembler: .hx source → .dna output
│   └── src/
│       ├── lib.rs
│       ├── parser.rs       Assembly language parser
│       ├── resolver.rs     Label resolution, offset calculation
│       ├── emitter.rs      Binary emission, block layout
│       └── main.rs         CLI: helix-asm input.hx -o output.dna
├── helix-bio/              Sequence stability linter and optimizer
│   └── src/
│       ├── lib.rs
│       ├── gc.rs           GC content analysis and rebalancing
│       ├── homopolymer.rs  Homopolymer run detection
│       ├── repeats.rs      Dinucleotide repeat detection
│       ├── structure.rs    Secondary structure (palindrome/hairpin) detection
│       ├── cell_safety.rs  Optional in-vivo constraints (ORFs, promoters, RE sites)
│       └── optimizer.rs    Synonymous codon substitution engine
├── helix-dense/            Dense strand format (section 14)
│   └── src/
│       ├── lib.rs
│       ├── payload.rs      Program and data to bits
│       ├── arith.rs        Arithmetic coding of the data
│       ├── layout.rs       Place of every letter, sizes, checksum
│       ├── gf4.rs, rng.rs  Field with four elements, generator
│       ├── ldpc.rs         The error-correcting code
│       ├── writer.rs       Program to strand
│       ├── consensus.rs    Several reads to one
│       ├── align.rs        Fitting a read to the strand
│       ├── reader.rs       Reads to program
│       └── channel.rs      Simulated damage, for tests
├── helix-ecc/              Error correction encoding and decoding
│   └── src/
│       ├── lib.rs
│       ├── reed_solomon.rs RS codes over GF(2^6)
│       ├── sync.rs         SYNC marker generation and scanning
│       ├── tmr.rs          Triple modular redundancy
│       └── pipeline.rs     Full ECC encode/decode pipeline
├── helix-vm/               Virtual machine: execute DNA programs
│   └── src/
│       ├── lib.rs
│       ├── loader.rs       DNA file loading, primer stripping, header parsing
│       ├── cpu.rs          Register file, ALU, control logic
│       ├── memory.rs       Memory subsystem
│       └── main.rs         CLI: helix-vm program.dna [--input data] [--trace]
└── helix-sim/              Error simulation and testing
    └── src/
        ├── lib.rs
        ├── inject.rs       Error injection engine
        ├── metrics.rs      Recovery metrics and reporting
        └── main.rs         CLI: helix-sim program.dna --sub-rate 0.01 ...
```

---

## 12. Future Directions

- **FPGA synthesis** — translate the VM into Verilog/VHDL for hardware
  execution on an FPGA. The fixed-width instruction format and simple register
  machine map cleanly to a pipelined hardware design.
- **32-bit word size** — extend registers and memory to 32 bits for more
  complex algorithms.
- **In-vivo cell storage** — integrate programs into living cells with
  organism-specific bio-safety profiles (E. coli, S. cerevisiae, human cell
  lines) including promoter, RE site, and ORF avoidance.
- **Self-modifying code** — explore controlled self-modification where
  "protein" outputs can influence which "gene" blocks execute next.
- **DNA synthesis integration** — direct output to synthesis vendor formats
  (Twist, IDT) with vendor-specific constraint checking.
- **Compression** — Huffman or arithmetic coding of instruction streams before
  codon mapping, to reduce strand length.
- **Standard library** — a collection of pre-assembled `.dna` files for common
  algorithms (sorting, searching, hashing, basic crypto).

---

## 13. Example: Full Pipeline Walkthrough

### Input: bubble_sort.hx
(See Section 8.1 for source)

### Step 1: Assemble (v0.2, real output)
```
$ helix-asm examples/gcd.hx -o gcd.dna
[ASM] program: gcd
[ASM] instructions: 9
[ASM] DNA length: 756 nt
[ASM] bio swaps: 5, violations remaining: 8
```

756 nt = 3 TMR copies × (2 blocks (one padded with NOPs) × 40 codons + a
4-codon checksum footer) × 3 nt.

### Step 2: Execute (v0.2, real output)
```
$ helix-vm gcd.dna
[LOAD] 16 instructions, entry=0
[DONE] 23 instructions executed
[REGS] R1=6 R2=0 R3=0 R4=0 R5=0 R6=0 R7=0
[EXIT] OK
```

### Step 3: Simulated error test (v0.2, real output)
```
$ helix-sim gcd.dna
Program: 16 instructions, 756 nt
Running 1 simulation(s)...
=== Simulation Report ===
Original:  756 nt
Corrupted: 755 nt
Errors:    1 subs, 1 dels, 0 ins (total: 2)
Recovery:  0/16 instructions (0.0%)
ECC ok:    false
Output match: false
Outcome:   detected (ECC: TMR stream of 251 codons cannot be split into 3 equal copies)
```

With the default seed (42) this run includes one deletion, which v0.1.x cannot
re-frame (see the status note at the top), and the failure is reported, not
silent. "Recovery" compares decoded instructions with the originals; "Output
match" and "Outcome" come from running the recovered program (10.2).

### Planned steps (not done)
Export to a vendor format (FASTA), synthesis, storage (silica encapsulation,
lyophilized, or TE buffer at -20°C), release and PCR amplification with Helix
primers, sequencing, and decoding of the base-called reads. None of these
steps has been carried out.

---

## 14. Dense Strand Format (v0.3)

> Implemented in `helix-dense`. Software only: no dense strand has been made or
> read, and every damage result is simulated.

The block format of sections 6 and 7 spends 756 letters on 9 instructions. The
dense format stores one copy of a program together with a section of small
signed integers, such as the weights of a neural network, on one strand of at
most 9,920 letters. 4,960 letters hold up to 1,113 bytes, or 1,007 bytes at
protection level 6. One error-correcting code covers the whole strand, and one
32-bit checksum decides whether a reading is accepted.

Everything below is fixed by the format, except 14.7, which describes how this
repository reads. All "random" choices come from one generator, so a second
reader can be written from this section alone.

### 14.1 Size and level

A strand is `G` groups of 248 letters, `1 <= G <= 40`, plus optional primers
outside the format. Each group has 2 blocks of 124 letters. The protection
level `v`, 0 to 15, sets how many letters are parity:

| Level | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 64ths `f` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 | 14 | 17 | 21 | 28 | 38 |
| Payload bytes at `G` = 20 | 1113 | 1095 | 1078 | 1060 | 1042 | 1024 | 1007 | 989 | 971 | 953 | 918 | 882 | 829 | 758 | 634 | 457 |

With integer division: codeword length `n = 227 G`; information letters
`k = (n - n * f / 64) / 4 * 4`; parity letters `m = n - k`. The information
letters are `k / 4` bytes: the payload, zero bytes, and a 4-byte checksum, so
`k / 4 - 4` payload bytes fit. The writer uses the highest level that fits. If no
length is asked for, it takes the shortest strand that reaches level 9, or level
13 on at most 10 groups.

A letter is a number: A = 0, C = 1, G = 2, T = 3. A byte becomes four letters,
high bits first.

**Checksum:** CRC-32 (the one of zlib and PNG) over the byte `G`, the byte `v`,
and all information bytes before the checksum (padding included), stored high
byte first.

### 14.2 Payload

Bits are written high bit first. The last byte is filled up with zeros.

1. Memory size, 3 bits: the program needs `1024 << value` words, value 0 to 5.
2. Instructions. Each is a 5-bit opcode (section 3.3), then its operands in the
   order of the assembler: 3 bits per register; an IMML or IMMH value as a sized
   number with widths 2, 4, 6, 8; a jump offset as a sized signed number with
   widths 3, 4, 6, 8; a TRAP code as 6 bits. A *sized number* is a 2-bit index
   into the four widths, then the number in that many bits; the smallest width
   that fits is used. SYNC and ECCP cannot be stored.
3. Opcode 29 (SYNC, which has no use here) ends the program.
4. Data mode, 2 bits: 0 no data, 1 plain, 2 coded. With mode 0 the payload ends.
5. Number of values and base address, both sized with widths 3, 6, 10, 16; bits
   per value `b` minus 1, 4 bits.
6. The values, as `b`-bit two's complement. Plain: one after the other. Coded
   (only for `b <= 8`): arithmetic coding, below. The writer uses coded if it
   takes fewer bits than plain.

**Coded data** is adaptive arithmetic coding (Witten, Neal and Cleary, 1987)
with 32-bit registers `low = 0`, `high = 2^32 - 1`. There are `2^b` symbols, the
value's bits read as an unsigned number. Every symbol starts with count 1. For a
symbol with count `c`, sum `s` of all counts and sum `p` of the counts of smaller
symbols, with `range = high - low + 1` and integer division:
`high = low + range * (p + c) / s - 1`, `low = low + range * p / s`. Then, while
one applies: if both are below `2^31`, output 0; if both are at least `2^31`,
output 1 and subtract `2^31` from both; if `low >= 2^30` and `high < 3 * 2^30`,
count one pending bit and subtract `2^30` from both; after each, double `low` and
set `high = 2 high + 1`. Every output bit is followed by the pending bits, which
are its opposite. After each symbol its count grows by 24; when the sum passes
65,535, every count is halved, rounded up. At the end one more pending bit is
counted, and the output is 0 if `low < 2^30`, else 1, followed by the pending
bits. A reader takes bits after the end as zeros.

A reader must refuse a payload that is not exactly what the writer would make
from the program it decodes to.

### 14.3 The generator

xorshift32 on an unsigned 32-bit state: `x ^= x << 13; x ^= x >> 17;
x ^= x << 5`; the new state is the output. `below(n)` is `output * n >> 32`,
computed in 64 bits.

### 14.4 The pattern of a strand

A generator started with `0x48454C58` gives one output `r` for every letter of
the strand, `p = 0, 1, 2, ...`. `base(p)` is bits 31-30 of `r`. The role of a
letter depends on its place in its block, `q = p mod 124`:

| Place | Role | Letter on the strand |
|---|---|---|
| `q` = 0 and 62 | seed: the two base-4 digits of the block's mask number `z` (0 to 15), high digit first | `base XOR digit` |
| `q` = 12, 25, 37, 50, 74, 87, 99, 112 | marker | `base` |
| `p mod 248` = 6 | header: in even groups the high base-4 digit of the level, in odd groups the low one | `base XOR digit` |
| all others | code | `base XOR mask XOR codeword[i]` |

On a strand of one group only the high digit of the level is written; a reader
tries all four levels that begin with it, and the checksum decides.

The mask of a code letter is `(z >> 2) * x XOR (z & 3) * y`, with `x` bits 29-28
and `y` bits 27-26 of the same `r`, and `*` the multiplication of 14.5. The
code letters, numbered `s = 0, 1, 2, ...` along the strand, carry codeword
letter `i = s * stride mod n`, where `stride` is the first number from
`n * 618 / 1000` upward that has no common factor with `n`.

The markers let a reader find its place again after a missing or extra letter.

### 14.5 The code

A codeword is `k` information letters followed by `m` parity letters. The
arithmetic is that of the field with four elements: addition is XOR, and
2 * 2 = 3, 2 * 3 = 1, 3 * 3 = 2. There are `m` checks; the letters of a check,
each times its coefficient, add up to 0.

- Parity letter `i` is in check `i` and, except for the last, in check `i + 1`,
  with coefficient 1. So check `i` gives parity letter `i`.
- Information letter `j` is in three checks, or in two if `m >= 200` and `j` is a
  multiple of 3.

Which checks, is decided for `j = 0, 1, ...` with a generator started with
`0x4C445043` and a *bag*, a list of checks that is empty at first. Two checks
have *met* if they share a letter; checks `i` and `i + 1` have met from the
start. For each check that a letter needs:

1. Take the first check left in the bag that the letter does not have yet and
   that has met none of the letter's checks.
2. If there is none and fewer than `m` checks are left in the bag, add the
   checks `0 ... m - 1` at the end of the bag in shuffled order (for
   `i = m - 1` down to 1, swap entries `i` and `below(i + 1)` of the new part),
   and do step 1 once more.
3. If there is still none, take the first check left that the letter does not
   have yet.
4. Swap the chosen entry with the first one left in the bag, and remove it from
   there. It has now met the letter's other checks.
5. Its coefficient is `1 + below(3)`, except for the second check of a letter
   with two: there it is `1 + (h + below(2)) mod 3`, `h` being the first
   coefficient, so that the two differ.

### 14.6 Masks and sequence rules

The writer is free to choose each block's mask number. This one searches all
choices for the strand with the fewest places where a run of equal letters
reaches 3 or 4, among those that obey the limits of `helix-bio` for GC windows,
homopolymer runs, dinucleotide repeats and palindromes, primers included. It checks
GC windows and repeats from every letter; the scans of `helix-bio` skip some places
(GC windows only from every tenth letter, repeats only from every second). Of
equal ones, the first in the order of the search is used, so the same input gives
the same strand. A reader does not need to know how a mask was chosen. If no
choice works, the writer goes down a level, at most three times, and then gives
up with an error.

### 14.7 Reading

What `helix-dense` does with one or more reads (`reader.rs`):

1. The length of the reads gives the number of groups. The markers show which
   way round a read is; further reads follow the first by shared 10-letter words,
   and reads that share too few are dropped.
2. Several reads are aligned to a draft, vote, and correct the draft, up to three
   times (`consensus.rs`). Letters that stay doubtful are kept, with odds.
3. The result is fitted to the frame of 14.4 by adding up all ways in which it
   could have come from the strand (forward-backward algorithm, `align.rs`). This
   gives chances for every letter of the strand. Up to 44 letters may be missing
   or extra at each end; missing ones are simply unknown.
4. Belief propagation on the code (`ldpc.rs`) repairs the letters and finds each
   block's mask. While that is not enough, what the code has learned goes back
   into step 3, up to 30 times. Letters that stay open are worked out from the
   checks as linear equations. A wrong seed letter gives a whole block the wrong
   mask; it is found by counting, for each other mask of each block, how many
   checks would still fail.
5. A word that passes all checks of 14.5 is tried against the checksum, at most
   512 words per call. Only a word with the right checksum
   and a payload that passes 14.2 is returned; anything else is refused. For a
   damaged word to be accepted, its CRC-32 has to be right by accident: a chance
   of 1 in 4 billion per word tried, below 1 in 8 million per call.

The checksum protects against damage, not against intent: a program should still
run with an instruction limit.

### 14.8 Test vectors

The generator started with `0x48454C58` gives `d809ab5f`, `4125802e`,
`d5272f7e`, `29d6145a`.

With `k` = 4,044 and `m` = 496 (`G` = 20, level 6) the first three information
letters are in the checks (check, coefficient): (244, 1) (263, 2);
(394, 3) (196, 2) (229, 1); (91, 2) (372, 3) (391, 3).

The program `IMML R1, 5; LOAD R2, R1; ADD R1, R1, R2; HALT` with the 3-bit data
2, -1, 0, 3 from address 5 and 1,024 words of memory has the payload
`12 2a b9 10 12 b9 d4 85 25 c3`. On one group it gets level 15 and the masks 1
and 2:

```
TCCGAGGATGTTGCCCTGGCAACGGCAGAACGCTTTCCCAGCGGCAATAGCGACTCACGGTG
TCAATGGAATTACCGAGTTATGATAGAGGCACCGTTCAGTGCAGTTCCAGCCTTGTGCAGAT
CTGAAATCAGAACAATCCATATACCGCAACACTTGGCCGACGGAGTAATAGCAACCACGTCC
AATAACTAGACGGATCAACTGAGGCACAATTCGGAGTCAATCTAACTGGCGTCGACTATAGA
```


### 14.9 Loading

The loader sets the memory to the stored size, writes the data sign-extended to
16 bits from the base address, then the input from address 0, and runs from
instruction 0. For a picture the input is one word per pixel, row by row, 0 to
255, and the answer is in R1 at HALT. An input that would reach into the data is
refused. Running or jumping out of the program without a HALT is an error here,
while programs from the older formats still end normally in that case. The
instruction limit is 5,000,000 unless set.

`examples/digit-dna/` holds a complete example, a network that reads
handwritten digits.
