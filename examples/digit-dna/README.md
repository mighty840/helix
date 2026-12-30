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

## Measured

`digit-primers.dna` was read back and run on all 10,000 MNIST test pictures, which had no part in training or in
choosing the network: 9,881 right, 98.81%.

How often a whole strand came back exactly, by letters damaged and copies read. Everything else was refused; no test
returned a wrong network. The damage is simulated: wrong, missing and extra letters in the proportions seen in real
nanopore reads, up to 25 letters lost at each end, in either direction.

| Letters damaged | 1 copy | 3 copies | 5, 10 or 20 copies |
|---|---|---|---|
| 1% | 200 of 200 | 200 of 200 | all |
| 2% | 49 of 64 | 200 of 200 | all |
| 4% | 0 of 44 | 200 of 200 | all |
| 6% | 0 of 40 | 148 of 169 | all |
| Errors copied from real nanopore reads, about 5.5% | 9 of 55 | 128 of 144 | all |

Plan on at least 5 copies read. The real error patterns come from strands of 110 letters, so they do not show how a
5,000-letter read behaves.

Each of the 39,680 possible single wrong, missing or extra letters is repaired from one copy.

DNA circuits that recognise handwritten digits chemically, in a test tube, are earlier work by the Qian lab at Caltech
([2018](https://www.caltech.edu/about/news/test-tube-artificial-neural-network-recognizes-molecular-handwriting-82679),
[2025](https://www.nature.com/articles/s41586-025-09479-w)). Here the DNA letters only store the network; a computer
reads them and runs it.
