#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import random
from pathlib import Path


COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def write_reads(path1: Path, path2: Path, reference: str) -> int:
    pair_number = 0
    with gzip.open(path1, "wt") as out1, gzip.open(path2, "wt") as out2:
        for start in range(360, 731, 10):
            insert = reference[start : start + 300]
            read1 = insert[:150]
            read2 = revcomp(insert[-150:])
            for replicate in range(5):
                pair_number += 1
                name = f"toy_{pair_number:05d}_{start}_{replicate}"
                out1.write(f"@{name}/1\n{read1}\n+\n{'I' * len(read1)}\n")
                out2.write(f"@{name}/2\n{read2}\n+\n{'I' * len(read2)}\n")
    return pair_number


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate deterministic input files for the plastome-refiner smoke test.")
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(20260717)
    reference = "".join(rng.choice("ACGT") for _ in range(1200))
    scaffolds = [
        ("scaffold_1", reference[:520]),
        ("scaffold_2", reference[680:]),
    ]
    write_fasta(args.outdir / "reference.fasta", [("toy_reference", reference)])
    write_fasta(args.outdir / "scaffolds.fasta", scaffolds)
    pair_count = write_reads(
        args.outdir / "reads_R1.fastq.gz",
        args.outdir / "reads_R2.fastq.gz",
        reference,
    )
    print(f"Wrote toy reference, scaffolds, and {pair_count} read pairs to {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
