from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class FastaRecord:
    name: str
    sequence: str
    description: str = ""


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1].upper()


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name: str | None = None
    description = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(FastaRecord(name, "".join(parts).upper(), description))
                header = line[1:]
                name = header.split()[0]
                description = header
                parts = []
            else:
                parts.append(re.sub(r"\s+", "", line))
    if name is not None:
        records.append(FastaRecord(name, "".join(parts).upper(), description))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def read_fasta_one(path: Path) -> FastaRecord:
    records = read_fasta(path)
    if len(records) != 1:
        raise ValueError(f"Expected one FASTA record in {path}, found {len(records)}")
    return records[0]


def looks_like_fasta(path: Path) -> bool:
    with path.open(errors="ignore") as handle:
        for line in handle:
            stripped = line.strip()
            if stripped:
                return stripped.startswith(">")
    return False


def read_genbank_one(path: Path) -> FastaRecord:
    locus_name: str | None = None
    accession: str | None = None
    in_origin = False
    seq_parts: list[str] = []
    with path.open(errors="ignore") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("LOCUS"):
                fields = line.split()
                if len(fields) > 1:
                    locus_name = fields[1]
            elif line.startswith("ACCESSION"):
                fields = line.split()
                if len(fields) > 1:
                    accession = fields[1]
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif in_origin:
                if line.startswith("//"):
                    break
                seq_parts.append(re.sub(r"[^A-Za-z]", "", line))
    sequence = "".join(seq_parts).upper()
    if not sequence:
        raise ValueError(f"No GenBank ORIGIN sequence found in {path}")
    name = accession or locus_name or path.stem
    return FastaRecord(name, sequence, name)


def read_reference_one(path: Path) -> FastaRecord:
    if looks_like_fasta(path):
        return read_fasta_one(path)
    return read_genbank_one(path)


def write_fasta(record: FastaRecord, path: Path, width: int = 80) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        header = record.description or record.name
        handle.write(f">{header}\n")
        sequence = record.sequence.upper()
        for i in range(0, len(sequence), width):
            handle.write(sequence[i : i + width] + "\n")


def interval_runs(mask: list[bool]) -> list[tuple[int, int]]:
    runs: list[tuple[int, int]] = []
    start: int | None = None
    for index, value in enumerate(mask, start=1):
        if value and start is None:
            start = index
        elif not value and start is not None:
            runs.append((start, index - 1))
            start = None
    if start is not None:
        runs.append((start, len(mask)))
    return runs


def n_intervals(sequence: str) -> list[tuple[str, int, int, int]]:
    intervals = interval_runs([base.upper() == "N" for base in sequence])
    return [(f"gap_{i:03d}", start, end, end - start + 1) for i, (start, end) in enumerate(intervals, start=1)]


def write_intervals(intervals: list[tuple[str, int, int, int]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("gap_id\tstart\tend\tlength\n")
        for gap_id, start, end, length in intervals:
            handle.write(f"{gap_id}\t{start}\t{end}\t{length}\n")
