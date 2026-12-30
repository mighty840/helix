# A handwriting reader on one strand

A small neural network and the Helix program that runs it, together on one dense strand of 4,960 letters (SPEC.md
section 14). It looks at a 28x28 picture of a handwritten digit and gives the digit. Software only: no DNA was made,
and every damage test is simulated.

| File | What it is |
|---|---|
| `digit.hx` | The program, 108 instructions |
| `digit.weights` | The network, 1,575 weights of 4 bits |
| `digit.dna` | Both as a strand, 4,960 letters: 930 bytes, 712 parity letters |
| `digit-primers.dna` | The same with 20-letter primers at both ends, 5,000 letters |

From the top folder of the repository, make the strands again; they come out the same, letter by letter:

```bash
cd examples/digit-dna
cargo run --release --bin helix-asm -- digit.hx --dense --weights digit.weights --letters 4960 -o digit.dna
cargo run --release --bin helix-asm -- digit.hx --dense --weights digit.weights --letters 4960 \
  --forward TGTGCAAGCGGAATTGGTTG --reverse GTGAACGCGAAGGCAATGTT -o digit-primers.dna
```

Read a digit. The picture is a PGM file of 28x28 pixels, a bright digit on a dark ground as in MNIST, or an unpacked
MNIST image file with `--index` for the number of the picture:

```bash
cargo run --release --bin helix-vm -- digit.dna --dense --image my-digit.pgm
cargo run --release --bin helix-vm -- digit.dna --dense --image train-images-idx3-ubyte --index 7
```

Instead of `digit.dna` you can give a file with several damaged reads of it (FASTA, FASTQ, or one read per line, either
direction). The reader repairs them, or refuses if the checksum does not fit. To see how much damage it takes:

```bash
cargo run --release -p helix-dense --example recovery -- examples/digit-dna/digit.dna 20   # from the top folder
```

A picture takes about 1.1 million instructions.
