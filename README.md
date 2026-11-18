# RillWeaver

Genome assembly from sequencing reads.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `assembly`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `80f2b253d35c4e2d0ded13502218e677fb6e8786e22aeaa75039deb67ab18d3d`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-rillweaver/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-rillweaver/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Status

The README usage check uses development data only.

## Implementation

The published implementation contains 4133 lines of code (C++). The builder used `codex-cli 0.169.0`.

## How it works

![Read the sample manifest. Correct and assemble reads. Extend short-read contigs. Build long-read graphs. Bridge and polish paths. Combine and write contigs](docs/flow.svg)

The diagram follows the default command in the frozen source. [Source lines for each step](docs/flow.json).

## Design compared with established tools

![Method comparison for RillWeaver](docs/ontology.svg)

The largest method-level similarity is **0.512** with metaspades, on a scale from 0 to 1. The matrix groups methods by algorithm step. The draft ontology covers 5 reference tools. [Design card](docs/design_card.md) · [Mapped components and evidence](docs/algorithm-overlap.json).

## Code overlap

**319 of 62,649 normalized source tokens (0.5%)** match at least one of 6 established packages. The matcher counts a token once when it occurs in a shared run of 40 tokens with at least eight distinct normalized symbols. Comments and whitespace are removed before matching. [Per-package measurements](docs/code-overlap.json).
