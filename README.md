# plastome-refiner

[![CI](https://github.com/Jhe1004/plastome-refiner/actions/workflows/ci.yml/badge.svg)](https://github.com/Jhe1004/plastome-refiner/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

`plastome-refiner` converts fragmented GetOrganelle plastome paths into a reference-coordinate candidate sequence, fills supported gaps with paired short reads and local assemblies, and remaps the reads for final validation.

The program is intended for plastomes that remain fragmented because repeats prevent an unambiguous circular GetOrganelle path. It preserves the sample sequence wherever scaffold or read evidence is available; the reference supplies coordinates and constraints, not unverified bases.

## Workflow

1. Align GetOrganelle scaffolds to a doubled circular reference with BLAST+.
2. Build a scaffold-supported draft in reference coordinates.
3. Prefilter plastome-like read pairs with reference and scaffold k-mers.
4. Map the selected reads with minimap2 or BWA and call a conservative consensus.
5. Fill scaffold gaps where the read consensus is callable.
6. Extract reads from the flanks of unresolved gaps.
7. Optionally assemble those reads with SPAdes and search all contigs for bridges.
8. Accept only bridge candidates consistent with orientation, both anchors, and gap-length constraints.
9. Remap reads to the refined candidate and report coverage, ambiguous sites, and unresolved bases.

## Installation

The recommended installation uses Conda or Mamba because BLAST+, minimap2, BWA, and SPAdes are external programs:

```bash
git clone https://github.com/Jhe1004/plastome-refiner.git
cd plastome-refiner
mamba env create -f environment.yml
mamba activate plastome-refiner
plastome-refiner check-deps
```

To install only the Python package into an existing Python 3.10 or newer environment:

```bash
python -m pip install .
```

Required external programs are BLAST+ (`makeblastdb` and `blastn`) and the selected mapper (`minimap2` by default or BWA). SPAdes is optional; if it is absent, the program continues with the GetOrganelle scaffolds and any files supplied through `--extra-contigs`.

## Quick Start

Generate a small deterministic data set and run a smoke test:

```bash
python examples/make_toy_data.py --outdir toy_data

plastome-refiner run \
  --reference toy_data/reference.fasta \
  --scaffolds toy_data/scaffolds.fasta \
  --reads1 toy_data/reads_R1.fastq.gz \
  --reads2 toy_data/reads_R2.fastq.gz \
  --sample toy_plastome \
  --outdir toy_run \
  --threads 2 \
  --min-scaffold-len 200 \
  --prefilter-min-pairs 1 \
  --skip-spades
```

For real data:

```bash
plastome-refiner run \
  --reference reference_plastome.gb \
  --scaffolds sample.path_sequence.fasta \
  --reads1 sample_R1.fastq.gz \
  --reads2 sample_R2.fastq.gz \
  --sample sample_name \
  --outdir sample_name_refined \
  --threads 8
```

Run `plastome-refiner run --help` for all thresholds and executable overrides. Read prefiltering is enabled by default. Use `--no-prefilter-reads` when the reference is distant or when the final readcheck must scan the complete input library. If prefiltering selects fewer pairs than `--prefilter-min-pairs`, the program automatically falls back to the original reads.

Existing contigs can be added without rerunning SPAdes:

```bash
plastome-refiner run \
  --reference reference_plastome.fasta \
  --scaffolds sample.path_sequence.fasta \
  --reads1 sample_R1.fastq.gz \
  --reads2 sample_R2.fastq.gz \
  --extra-contigs local_assembly_contigs.fasta \
  --skip-spades \
  --outdir sample_name_refined
```

## Outputs

The principal files are written to `OUTDIR/results/`:

- `SAMPLE.plastome_refined.fasta`: refined candidate plastome.
- `SAMPLE.validation_summary.tsv`: final length, unresolved bases, coverage, and read-consensus statistics.
- `SAMPLE.final_readcheck.*`: final consensus, per-position coverage, and readcheck summary.
- `SAMPLE.ref_guided_draft.*`: accepted scaffold placements and the scaffold-only draft.
- `SAMPLE.scaffold_read_filled.*`: draft after initial read-consensus filling.

Each bridge round is retained under `OUTDIR/rounds/round_XX/`. `OUTDIR/run_manifest.tsv` records the software version, command, inputs, core parameters, selected reads, and final outputs.

## Interpretation

An N-free output is a reference-guided, read-supported candidate; it is not direct proof of a unique circular structure. Long repeats may support alternative arrangements that paired short reads cannot distinguish. Inspect the final readcheck, ambiguous positions, bridge evidence, and reference compatibility. Use long reads or other junction-spanning evidence when structural resolution is essential.

The validation data and current limitations are summarized in [docs/validation.md](docs/validation.md). The algorithm and acceptance rules are described in [docs/algorithm.md](docs/algorithm.md).

## Citation

Until the associated article and archive DOI are available, cite the software version and repository. GitHub can export the metadata in [CITATION.cff](CITATION.cff).

## Development

```bash
python -m pip install -e ".[dev]"
ruff check src tests examples
pytest
python -m build
twine check dist/*
```

Bug reports and focused contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md). The software is distributed under the [MIT License](LICENSE).
