from __future__ import annotations

import csv
import gzip
import re
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import zip_longest
from pathlib import Path
from statistics import mean
from typing import Iterable, TextIO

from .fasta import FastaRecord, interval_runs, n_intervals, revcomp, write_fasta, write_intervals


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
FLANK_RE = re.compile(r"^(gap_\d+)_(left|right)_(\d+)_(\d+)$")


@dataclass
class ConsensusResult:
    name: str
    sequence: str
    coverage_rows: list[tuple[int, int, int, int, int, int, str]]
    alignments_seen: int
    alignments_used: int
    covered_positions: int
    callable_positions: int
    ambiguous_positions: int
    min_depth: int
    min_majority: float
    min_mapq: int


@dataclass
class MergeResult:
    sequence: str
    source: str
    read_filled: int
    both_called: int
    both_called_disagree: int


@dataclass
class FillResult:
    sequence: str
    used_rows: list[dict[str, str]]
    candidate_rows_seen: int
    filled_reference_n_bases: int
    inserted_bridge_bases: int
    deleted_overlap_bases: int


@dataclass
class ReadPrefilterResult:
    input_pairs: int
    selected_pairs: int
    selected_fraction: float
    k: int
    unique_kmers_including_revcomp: int
    source_records: int
    source_bases: int


def write_key_values(path: Path, rows: Iterable[tuple[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for key, value in rows:
            handle.write(f"{key}\t{value}\n")


def read_key_values(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if "\t" not in line:
                continue
            key, value = line.rstrip("\n").split("\t", 1)
            values[key] = value
    return values


def run_command(command: list[str], log_path: Path | None = None, stdout: TextIO | int | None = None, stdin=None) -> None:
    log_handle = None
    stderr = subprocess.PIPE
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_handle = log_path.open("w")
        stderr = log_handle
    try:
        completed = subprocess.run(command, stdin=stdin, stdout=stdout, stderr=stderr, text=False if stdin is not None else None)
    finally:
        if log_handle is not None:
            log_handle.close()
    if completed.returncode != 0:
        rendered = " ".join(command)
        raise RuntimeError(f"Command failed with exit code {completed.returncode}: {rendered}")


def build_circular_reference(reference: FastaRecord, reference_out: Path, doubled_out: Path) -> None:
    write_fasta(reference, reference_out)
    write_fasta(FastaRecord(reference.name + "_x2", reference.sequence + reference.sequence), doubled_out)


def make_blast_db(makeblastdb: str, fasta: Path, out_prefix: Path, log_path: Path) -> None:
    run_command([makeblastdb, "-in", str(fasta), "-dbtype", "nucl", "-out", str(out_prefix)], log_path=log_path)


def blastn(
    blastn_cmd: str,
    query: Path,
    db_prefix: Path,
    out_tsv: Path,
    *,
    include_query_subject_seq: bool,
    log_path: Path,
) -> None:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fields = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
    if include_query_subject_seq:
        fields += " qseq sseq"
    command = [
        blastn_cmd,
        "-query",
        str(query),
        "-db",
        str(db_prefix),
        "-task",
        "megablast",
        "-dust",
        "no",
        "-evalue",
        "1e-20",
        "-outfmt",
        fields,
        "-out",
        str(out_tsv),
    ]
    run_command(command, log_path=log_path)


def build_reference_guided_draft(
    reference: FastaRecord,
    scaffolds: list[FastaRecord],
    blast_tsv: Path,
    *,
    min_ident: float,
    min_len: int,
) -> tuple[str, dict[str, object], list[list[str]], list[tuple[str, int, int, int]], list[tuple[str, int, int, int]], list[tuple[str, int, int, float]]]:
    ref_len = len(reference.sequence)
    scaffold_by_name = {record.name: record for record in scaffolds}
    base_counts: list[Counter[str]] = [Counter() for _ in range(ref_len)]
    scaffold_query_covered: dict[str, set[int]] = defaultdict(set)
    accepted_rows: list[list[str]] = []
    total_rows = 0
    accepted = 0

    with blast_tsv.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            total_rows += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 16:
                raise ValueError("Scaffold BLAST output must include qseq and sseq columns")
            (
                qid,
                _sid,
                pident,
                length,
                _mismatch,
                _gapopen,
                qstart,
                qend,
                sstart,
                send,
                _evalue,
                bitscore,
                qlen,
                _slen,
                qseq,
                sseq,
            ) = fields[:16]
            pident_f = float(pident)
            length_i = int(length)
            if pident_f < min_ident or length_i < min_len:
                continue

            qstart_i = int(qstart)
            qend_i = int(qend)
            sstart_i = int(sstart)
            send_i = int(send)
            qlen_i = int(qlen)
            strand = "+" if sstart_i <= send_i else "-"
            subject_step = 1 if strand == "+" else -1
            query_step = 1 if qstart_i <= qend_i else -1
            subject_pos = sstart_i
            query_pos = qstart_i
            ref_start_mod = ((min(sstart_i, send_i) - 1) % ref_len) + 1
            ref_end_mod = ((max(sstart_i, send_i) - 1) % ref_len) + 1

            accepted_rows.append(
                [
                    qid,
                    str(qlen_i),
                    strand,
                    qstart,
                    qend,
                    sstart,
                    send,
                    str(ref_start_mod),
                    str(ref_end_mod),
                    pident,
                    length,
                    bitscore,
                ]
            )
            accepted += 1

            for q_base, s_base in zip(qseq, sseq):
                if q_base != "-":
                    scaffold_query_covered[qid].add(query_pos)
                    query_base = q_base
                    query_pos += query_step
                else:
                    query_base = "-"
                if s_base != "-" and subject_pos >= 1 and q_base != "-":
                    ref_index = (subject_pos - 1) % ref_len
                    base = query_base.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan")).upper() if strand == "-" else query_base.upper()
                    if base in {"A", "C", "G", "T"}:
                        base_counts[ref_index][base] += 1
                if s_base != "-":
                    subject_pos += subject_step

    draft_bases: list[str] = []
    covered_mask: list[bool] = []
    conflict_positions = 0
    for counts in base_counts:
        if not counts:
            draft_bases.append("N")
            covered_mask.append(False)
            continue
        covered_mask.append(True)
        most_common = counts.most_common()
        if len(most_common) > 1 and most_common[0][1] == most_common[1][1]:
            draft_bases.append("N")
            conflict_positions += 1
        else:
            if len(most_common) > 1:
                conflict_positions += 1
            draft_bases.append(most_common[0][0])

    draft = "".join(draft_bases)
    gap_rows = [(f"gap_{i:03d}", start, end, end - start + 1) for i, (start, end) in enumerate(interval_runs([not x for x in covered_mask]), start=1)]
    covered_rows = [(f"covered_{i:03d}", start, end, end - start + 1) for i, (start, end) in enumerate(interval_runs(covered_mask), start=1)]
    usage_rows: list[tuple[str, int, int, float]] = []
    for record in sorted(scaffolds, key=lambda r: r.name):
        covered = len(scaffold_query_covered.get(record.name, set()))
        usage_rows.append((record.name, len(record.sequence), covered, covered / len(record.sequence) if record.sequence else 0.0))

    summary = {
        "reference": reference.name,
        "reference_length": ref_len,
        "blast_rows_total": total_rows,
        "blast_rows_accepted": accepted,
        "min_ident": min_ident,
        "min_len": min_len,
        "covered_reference_positions": sum(covered_mask),
        "covered_fraction": f"{sum(covered_mask) / ref_len:.4f}",
        "N_positions": draft.count("N"),
        "conflict_positions": conflict_positions,
        "scaffold_records": len(scaffold_by_name),
    }
    return draft, summary, accepted_rows, gap_rows, covered_rows, usage_rows


def write_scaffold_draft_outputs(
    out_prefix: Path,
    sample: str,
    reference_name: str,
    draft: str,
    summary: dict[str, object],
    accepted_rows: list[list[str]],
    gap_rows: list[tuple[str, int, int, int]],
    covered_rows: list[tuple[str, int, int, int]],
    usage_rows: list[tuple[str, int, int, float]],
) -> Path:
    fasta_path = out_prefix.with_name(out_prefix.name + ".fasta")
    write_fasta(FastaRecord(f"{sample}_ref_guided_{reference_name}", draft), fasta_path)
    write_key_values(out_prefix.with_name(out_prefix.name + ".summary.tsv"), summary.items())
    with out_prefix.with_name(out_prefix.name + ".accepted_hsps.tsv").open("w") as handle:
        handle.write("query\tquery_len\tstrand\tqstart\tqend\tsstart_x2\tsend_x2\tref_start_mod\tref_end_mod\tpident\thsp_len\tbitscore\n")
        for row in accepted_rows:
            handle.write("\t".join(row) + "\n")
    write_intervals(gap_rows, out_prefix.with_name(out_prefix.name + ".gap_intervals.tsv"))
    with out_prefix.with_name(out_prefix.name + ".covered_intervals.tsv").open("w") as handle:
        handle.write("covered_id\tstart\tend\tlength\n")
        for row in covered_rows:
            handle.write("\t".join(map(str, row)) + "\n")
    with out_prefix.with_name(out_prefix.name + ".scaffold_usage.tsv").open("w") as handle:
        handle.write("scaffold\tlength\tcovered_query_bases\tcovered_fraction\n")
        for scaffold, length, covered, fraction in usage_rows:
            handle.write(f"{scaffold}\t{length}\t{covered}\t{fraction:.4f}\n")
    return fasta_path


def consensus_from_sam(
    sam_stream: Iterable[str],
    reference: FastaRecord,
    *,
    min_depth: int,
    min_majority: float,
    min_mapq: int,
) -> ConsensusResult:
    ref_len = len(reference.sequence)
    counts: list[Counter[str]] = [Counter() for _ in range(ref_len)]
    alignments_seen = 0
    alignments_used = 0

    for line in sam_stream:
        if not line or line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            continue
        flag = int(fields[1])
        if flag & 4 or flag & 256 or flag & 2048:
            continue
        mapq = int(fields[4])
        if mapq < min_mapq:
            continue
        cigar = fields[5]
        if cigar == "*":
            continue
        alignments_seen += 1
        ref_pos = int(fields[3]) - 1
        seq = fields[9].upper()
        query_pos = 0
        used_this_alignment = False

        for length_s, op in CIGAR_RE.findall(cigar):
            length = int(length_s)
            if op in {"M", "=", "X"}:
                for offset in range(length):
                    if 0 <= ref_pos + offset < ref_len and query_pos + offset < len(seq):
                        base = seq[query_pos + offset]
                        if base in {"A", "C", "G", "T"}:
                            counts[ref_pos + offset][base] += 1
                            used_this_alignment = True
                ref_pos += length
                query_pos += length
            elif op in {"I", "S"}:
                query_pos += length
            elif op in {"D", "N"}:
                ref_pos += length
            elif op in {"H", "P"}:
                continue
        if used_this_alignment:
            alignments_used += 1

    consensus: list[str] = []
    coverage_rows: list[tuple[int, int, int, int, int, int, str]] = []
    covered_mask: list[bool] = []
    callable_mask: list[bool] = []
    ambiguous_positions = 0
    for position, counter in enumerate(counts, start=1):
        depth = sum(counter.values())
        covered_mask.append(depth > 0)
        if depth < min_depth:
            base = "N"
            callable_mask.append(False)
        else:
            top_base, top_count = counter.most_common(1)[0]
            if top_count / depth >= min_majority:
                base = top_base
                callable_mask.append(True)
            else:
                base = "N"
                callable_mask.append(False)
                ambiguous_positions += 1
        consensus.append(base)
        coverage_rows.append((position, depth, counter["A"], counter["C"], counter["G"], counter["T"], base))

    return ConsensusResult(
        name=f"read_consensus_on_{reference.name}",
        sequence="".join(consensus),
        coverage_rows=coverage_rows,
        alignments_seen=alignments_seen,
        alignments_used=alignments_used,
        covered_positions=sum(covered_mask),
        callable_positions=sum(callable_mask),
        ambiguous_positions=ambiguous_positions,
        min_depth=min_depth,
        min_majority=min_majority,
        min_mapq=min_mapq,
    )


def minimap2_consensus(
    minimap2: str,
    reference_fasta: Path,
    reads1: Path,
    reads2: Path,
    reference: FastaRecord,
    *,
    threads: int,
    min_depth: int,
    min_majority: float,
    min_mapq: int,
    log_path: Path,
) -> ConsensusResult:
    command = [
        minimap2,
        "-t",
        str(threads),
        "-ax",
        "sr",
        "--secondary=no",
        "--sam-hit-only",
        str(reference_fasta),
        str(reads1),
        str(reads2),
    ]
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w") as log_handle:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log_handle, text=True)
        assert process.stdout is not None
        result = consensus_from_sam(process.stdout, reference, min_depth=min_depth, min_majority=min_majority, min_mapq=min_mapq)
        return_code = process.wait()
    if return_code != 0:
        raise RuntimeError(f"minimap2 failed with exit code {return_code}: {' '.join(command)}")
    return result


def bwa_consensus(
    bwa: str,
    reference_fasta: Path,
    reads1: Path,
    reads2: Path,
    reference: FastaRecord,
    *,
    threads: int,
    min_depth: int,
    min_majority: float,
    min_mapq: int,
    log_path: Path,
) -> ConsensusResult:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    index_command = [bwa, "index", str(reference_fasta)]
    mem_command = [bwa, "mem", "-t", str(threads), str(reference_fasta), str(reads1), str(reads2)]
    with log_path.open("w") as log_handle:
        log_handle.write("[bwa index]\n")
        index_completed = subprocess.run(index_command, stdout=log_handle, stderr=subprocess.STDOUT)
        if index_completed.returncode != 0:
            raise RuntimeError(f"bwa index failed with exit code {index_completed.returncode}: {' '.join(index_command)}")
        log_handle.write("\n[bwa mem]\n")
        process = subprocess.Popen(mem_command, stdout=subprocess.PIPE, stderr=log_handle, text=True)
        assert process.stdout is not None
        result = consensus_from_sam(process.stdout, reference, min_depth=min_depth, min_majority=min_majority, min_mapq=min_mapq)
        return_code = process.wait()
    if return_code != 0:
        raise RuntimeError(f"bwa mem failed with exit code {return_code}: {' '.join(mem_command)}")
    return result


def write_consensus_outputs(out_prefix: Path, reference: FastaRecord, result: ConsensusResult) -> Path:
    fasta_path = out_prefix.with_name(out_prefix.name + ".fasta")
    write_fasta(FastaRecord(result.name, result.sequence), fasta_path)
    with out_prefix.with_name(out_prefix.name + ".coverage.tsv").open("w") as handle:
        handle.write("position\tdepth\tA\tC\tG\tT\tconsensus\n")
        for row in result.coverage_rows:
            handle.write("\t".join(map(str, row)) + "\n")
    low = [(f"uncalled_{i:03d}", start, end, end - start + 1) for i, (start, end) in enumerate(interval_runs([base == "N" for base in result.sequence]), start=1)]
    write_intervals(low, out_prefix.with_name(out_prefix.name + ".low_or_uncalled_intervals.tsv"))
    write_key_values(
        out_prefix.with_name(out_prefix.name + ".summary.tsv"),
        [
            ("reference", reference.name),
            ("reference_length", len(reference.sequence)),
            ("alignments_seen", result.alignments_seen),
            ("alignments_used", result.alignments_used),
            ("min_depth", result.min_depth),
            ("min_majority", result.min_majority),
            ("min_mapq", result.min_mapq),
            ("covered_positions", result.covered_positions),
            ("covered_fraction", f"{result.covered_positions / len(reference.sequence):.4f}"),
            ("callable_positions", result.callable_positions),
            ("callable_fraction", f"{result.callable_positions / len(reference.sequence):.4f}"),
            ("N_positions", result.sequence.count("N")),
            ("ambiguous_positions", result.ambiguous_positions),
        ],
    )
    return fasta_path


def merge_scaffold_and_reads(scaffold_sequence: str, read_consensus: str) -> MergeResult:
    if len(scaffold_sequence) != len(read_consensus):
        raise ValueError("Scaffold draft and read consensus have different lengths")
    merged: list[str] = []
    source: list[str] = []
    read_filled = 0
    both_called = 0
    both_called_disagree = 0
    for scaffold_base, read_base in zip(scaffold_sequence, read_consensus):
        scaffold_called = scaffold_base in {"A", "C", "G", "T"}
        read_called = read_base in {"A", "C", "G", "T"}
        if scaffold_called:
            merged.append(scaffold_base)
            source.append("S")
            if read_called:
                both_called += 1
                if scaffold_base != read_base:
                    both_called_disagree += 1
        elif read_called:
            merged.append(read_base)
            source.append("R")
            read_filled += 1
        else:
            merged.append("N")
            source.append("N")
    return MergeResult("".join(merged), "".join(source), read_filled, both_called, both_called_disagree)


def write_merge_outputs(out_prefix: Path, sample: str, result: MergeResult) -> Path:
    fasta_path = out_prefix.with_name(out_prefix.name + ".fasta")
    write_fasta(FastaRecord(f"{sample}_scaffold_read_filled", result.sequence), fasta_path)
    write_intervals(n_intervals(result.sequence), out_prefix.with_name(out_prefix.name + ".remaining_N_intervals.tsv"))
    with out_prefix.with_name(out_prefix.name + ".source_intervals.tsv").open("w") as handle:
        handle.write("source_id\tsource\tstart\tend\tlength\n")
        start = 1
        source_id = 0
        source = result.source
        for i in range(2, len(source) + 2):
            if i == len(source) + 1 or source[i - 1] != source[start - 1]:
                source_id += 1
                handle.write(f"source_{source_id:04d}\t{source[start - 1]}\t{start}\t{i - 1}\t{i - start}\n")
                start = i
    write_key_values(
        out_prefix.with_name(out_prefix.name + ".summary.tsv"),
        [
            ("length", len(result.sequence)),
            ("scaffold_called_positions", result.source.count("S")),
            ("read_filled_positions", result.read_filled),
            ("remaining_N_positions", result.sequence.count("N")),
            ("both_scaffold_and_read_called", result.both_called),
            ("both_called_disagree", result.both_called_disagree),
            ("both_called_disagree_fraction", f"{result.both_called_disagree / result.both_called:.6f}" if result.both_called else "0.000000"),
        ],
    )
    return fasta_path


def open_maybe_gzip(path: Path, mode: str):
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    return path.open(mode)


def iter_fastq(path: Path):
    with open_maybe_gzip(path, "rt") as handle:
        record_number = 0
        while True:
            name = handle.readline()
            if not name:
                break
            record_number += 1
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError(f"Truncated FASTQ record {record_number} in {path}")
            sequence = seq.strip().upper()
            quality = qual.rstrip("\r\n")
            if not name.startswith("@"):
                raise ValueError(f"FASTQ record {record_number} in {path} does not start with '@'")
            if not plus.startswith("+"):
                raise ValueError(f"FASTQ record {record_number} in {path} has an invalid '+' line")
            if len(sequence) != len(quality):
                raise ValueError(
                    f"FASTQ record {record_number} in {path} has sequence and quality lengths "
                    f"{len(sequence)} and {len(quality)}"
                )
            yield name, sequence, plus, qual


def iter_fastq_pairs(reads1: Path, reads2: Path):
    for pair_number, (rec1, rec2) in enumerate(
        zip_longest(iter_fastq(reads1), iter_fastq(reads2)),
        start=1,
    ):
        if rec1 is None or rec2 is None:
            shorter = reads1 if rec1 is None else reads2
            raise ValueError(
                f"Paired FASTQ files contain different numbers of records; {shorter} ended before pair {pair_number}"
            )
        yield rec1, rec2


def write_fastq_record(handle, record) -> None:
    name, seq, plus, qual = record
    handle.write(name)
    handle.write(seq + "\n")
    handle.write(plus)
    handle.write(qual)


def add_kmers(sequence: str, k: int, kmers: set[str]) -> int:
    added = 0
    if len(sequence) < k:
        return 0
    for i in range(0, len(sequence) - k + 1):
        kmer = sequence[i : i + k].upper()
        if "N" in kmer:
            continue
        kmers.add(kmer)
        kmers.add(revcomp(kmer))
        added += 1
    return added


def has_kmer(sequence: str, kmers: set[str], k: int) -> bool:
    if len(sequence) < k or not kmers:
        return False
    for i in range(0, len(sequence) - k + 1):
        if sequence[i : i + k] in kmers:
            return True
    return False


def prefilter_plastome_read_pairs(
    reference: FastaRecord,
    scaffolds: list[FastaRecord],
    reads1: Path,
    reads2: Path,
    out_reads1: Path,
    out_reads2: Path,
    summary_out: Path,
    *,
    k: int,
) -> ReadPrefilterResult:
    if k <= 0:
        raise ValueError("prefilter k-mer size must be positive")

    kmers: set[str] = set()
    source_records = 1 + len(scaffolds)
    source_bases = len(reference.sequence) + sum(len(record.sequence) for record in scaffolds)

    circular_reference = reference.sequence
    if len(reference.sequence) >= k:
        circular_reference += reference.sequence[: k - 1]
    add_kmers(circular_reference, k, kmers)
    for record in scaffolds:
        add_kmers(record.sequence, k, kmers)

    input_pairs = 0
    selected_pairs = 0
    out_reads1.parent.mkdir(parents=True, exist_ok=True)
    with open_maybe_gzip(out_reads1, "wt") as out1, open_maybe_gzip(out_reads2, "wt") as out2:
        for rec1, rec2 in iter_fastq_pairs(reads1, reads2):
            input_pairs += 1
            if has_kmer(rec1[1], kmers, k) or has_kmer(rec2[1], kmers, k):
                selected_pairs += 1
                write_fastq_record(out1, rec1)
                write_fastq_record(out2, rec2)

    result = ReadPrefilterResult(
        input_pairs=input_pairs,
        selected_pairs=selected_pairs,
        selected_fraction=selected_pairs / input_pairs if input_pairs else 0.0,
        k=k,
        unique_kmers_including_revcomp=len(kmers),
        source_records=source_records,
        source_bases=source_bases,
    )
    write_key_values(
        summary_out,
        [
            ("k", result.k),
            ("source_records", result.source_records),
            ("source_bases", result.source_bases),
            ("unique_kmers_including_revcomp", result.unique_kmers_including_revcomp),
            ("input_pairs", result.input_pairs),
            ("selected_pairs", result.selected_pairs),
            ("selected_fraction", f"{result.selected_fraction:.6f}"),
            ("out_reads1", out_reads1),
            ("out_reads2", out_reads2),
        ],
    )
    return result


def extract_gap_flanks_and_reads(
    draft: FastaRecord,
    gaps: list[tuple[str, int, int, int]],
    reads1: Path,
    reads2: Path,
    out_reads1: Path,
    out_reads2: Path,
    flanks_out: Path,
    summary_out: Path,
    *,
    k: int,
    flank: int,
    min_gap: int,
) -> None:
    kmers: set[str] = set()
    flank_records: list[FastaRecord] = []
    gaps_used = 0
    for gap_id, start, end, length in gaps:
        if length < min_gap:
            continue
        left = draft.sequence[max(0, start - 1 - flank) : start - 1]
        right = draft.sequence[end : min(len(draft.sequence), end + flank)]
        if left:
            flank_records.append(FastaRecord(f"{gap_id}_left_{start}_{end}", left))
            add_kmers(left, k, kmers)
        if right:
            flank_records.append(FastaRecord(f"{gap_id}_right_{start}_{end}", right))
            add_kmers(right, k, kmers)
        gaps_used += 1

    flanks_out.parent.mkdir(parents=True, exist_ok=True)
    with flanks_out.open("w") as handle:
        for record in flank_records:
            handle.write(f">{record.name}\n")
            for i in range(0, len(record.sequence), 80):
                handle.write(record.sequence[i : i + 80] + "\n")

    total_pairs = 0
    selected_pairs = 0
    out_reads1.parent.mkdir(parents=True, exist_ok=True)
    with open_maybe_gzip(out_reads1, "wt") as out1, open_maybe_gzip(out_reads2, "wt") as out2:
        for rec1, rec2 in iter_fastq_pairs(reads1, reads2):
            total_pairs += 1
            if has_kmer(rec1[1], kmers, k) or has_kmer(rec2[1], kmers, k):
                selected_pairs += 1
                write_fastq_record(out1, rec1)
                write_fastq_record(out2, rec2)

    write_key_values(
        summary_out,
        [
            ("k", k),
            ("flank", flank),
            ("min_gap", min_gap),
            ("gaps_used", gaps_used),
            ("flank_records", len(flank_records)),
            ("unique_kmers_including_revcomp", len(kmers)),
            ("total_pairs", total_pairs),
            ("selected_pairs", selected_pairs),
            ("selected_fraction", f"{selected_pairs / total_pairs:.6f}" if total_pairs else "0.000000"),
        ],
    )


def boundary_subject_position(row: dict[str, str], query_boundary: int) -> float | None:
    qstart = int(row["qstart"])
    qend = int(row["qend"])
    sstart = int(row["sstart"])
    send = int(row["send"])
    if not (min(qstart, qend) <= query_boundary <= max(qstart, qend)):
        return None
    if qstart == qend:
        return float(sstart)
    fraction = (query_boundary - qstart) / (qend - qstart)
    return sstart + fraction * (send - sstart)


def detect_gap_bridges(blast_tsv: Path, *, min_ident: float, min_len: int, anchor_window: int) -> list[dict[str, str]]:
    hits: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    with blast_tsv.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 14:
                continue
            qid = fields[0]
            match = FLANK_RE.match(qid)
            if not match:
                continue
            gap_id, side, gap_start, gap_end = match.groups()
            row = {
                "qid": qid,
                "gap_id": gap_id,
                "side": side,
                "gap_start": gap_start,
                "gap_end": gap_end,
                "contig": fields[1],
                "pident": fields[2],
                "length": fields[3],
                "qstart": fields[6],
                "qend": fields[7],
                "sstart": fields[8],
                "send": fields[9],
                "bitscore": fields[11],
                "qlen": fields[12],
                "slen": fields[13],
            }
            if float(row["pident"]) < min_ident or int(row["length"]) < min_len:
                continue
            qlen = int(row["qlen"])
            qstart = int(row["qstart"])
            qend = int(row["qend"])
            if side == "left" and max(qstart, qend) < qlen - anchor_window:
                continue
            if side == "right" and min(qstart, qend) > 1 + anchor_window:
                continue
            hits[(gap_id, side, row["contig"])].append(row)

    candidates: list[dict[str, str]] = []
    for gap_id in sorted({key[0] for key in hits}):
        contigs = sorted({key[2] for key in hits if key[0] == gap_id})
        for contig in contigs:
            for left in hits.get((gap_id, "left", contig), []):
                for right in hits.get((gap_id, "right", contig), []):
                    left_strand = "+" if int(left["sstart"]) <= int(left["send"]) else "-"
                    right_strand = "+" if int(right["sstart"]) <= int(right["send"]) else "-"
                    if left_strand != right_strand:
                        continue
                    left_boundary = boundary_subject_position(left, int(left["qlen"]))
                    right_boundary = boundary_subject_position(right, 1)
                    if left_boundary is None or right_boundary is None:
                        continue
                    if left_strand == "+":
                        bridge_len = round(right_boundary - left_boundary - 1)
                        overlap = max(0, round(left_boundary - right_boundary + 1))
                    else:
                        bridge_len = round(left_boundary - right_boundary - 1)
                        overlap = max(0, round(right_boundary - left_boundary + 1))
                    candidates.append(
                        {
                            "gap_id": gap_id,
                            "gap_start": left["gap_start"],
                            "gap_end": left["gap_end"],
                            "reference_gap_len": str(int(left["gap_end"]) - int(left["gap_start"]) + 1),
                            "contig": contig,
                            "strand": left_strand,
                            "left_boundary_on_contig": f"{left_boundary:.1f}",
                            "right_boundary_on_contig": f"{right_boundary:.1f}",
                            "inferred_bridge_len": str(bridge_len),
                            "flank_overlap_len": str(overlap),
                            "left_pident": left["pident"],
                            "left_hsp_len": left["length"],
                            "left_qstart": left["qstart"],
                            "left_qend": left["qend"],
                            "left_sstart": left["sstart"],
                            "left_send": left["send"],
                            "right_pident": right["pident"],
                            "right_hsp_len": right["length"],
                            "right_qstart": right["qstart"],
                            "right_qend": right["qend"],
                            "right_sstart": right["sstart"],
                            "right_send": right["send"],
                        }
                    )
    candidates.sort(key=lambda row: (row["gap_id"], -int(row["inferred_bridge_len"]), row["contig"]))
    return candidates


def write_bridge_candidates(path: Path, rows: list[dict[str, str]]) -> None:
    header = [
        "gap_id",
        "gap_start",
        "gap_end",
        "reference_gap_len",
        "contig",
        "strand",
        "left_boundary_on_contig",
        "right_boundary_on_contig",
        "inferred_bridge_len",
        "flank_overlap_len",
        "left_pident",
        "left_hsp_len",
        "left_qstart",
        "left_qend",
        "left_sstart",
        "left_send",
        "right_pident",
        "right_hsp_len",
        "right_qstart",
        "right_qend",
        "right_sstart",
        "right_send",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def prefix_fasta_records(prefix: str, records: list[FastaRecord]) -> list[FastaRecord]:
    safe_prefix = re.sub(r"[^A-Za-z0-9_.-]+", "_", prefix)
    return [FastaRecord(f"{safe_prefix}__{record.name}", record.sequence) for record in records]


def write_combined_fasta(records: list[FastaRecord], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.name}\n")
            for i in range(0, len(record.sequence), 80):
                handle.write(record.sequence[i : i + 80] + "\n")


def extract_bridge(contig_seq: str, strand: str, left_boundary: int, right_boundary: int) -> str | None:
    if strand == "+":
        if right_boundary < left_boundary:
            return None
        return contig_seq[left_boundary : right_boundary - 1]
    if left_boundary < right_boundary:
        return None
    return revcomp(contig_seq[right_boundary : left_boundary - 1])


def fill_bridged_gaps(
    draft: str,
    contigs: dict[str, str],
    candidates: list[dict[str, str]],
    *,
    max_abs_diff: int,
    max_frac_diff: float,
    allow_overlap_deletions: bool,
    max_overlap_deletion: int,
) -> FillResult:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in candidates:
        bridge_len = int(row["inferred_bridge_len"])
        ref_len = int(row["reference_gap_len"])
        overlap = int(row.get("flank_overlap_len", "0"))
        candidate = dict(row)
        if bridge_len >= 0:
            diff = abs(bridge_len - ref_len)
            if diff > max_abs_diff and diff / ref_len > max_frac_diff:
                continue
            candidate["_action"] = "bridge"
            candidate["_diff"] = str(diff)
            grouped[candidate["gap_id"]].append(candidate)
        elif allow_overlap_deletions and 0 < overlap <= max_overlap_deletion:
            candidate["_action"] = "overlap_delete"
            candidate["_diff"] = str(ref_len + overlap)
            grouped[candidate["gap_id"]].append(candidate)

    selected: dict[str, dict[str, str]] = {}
    for gap_id, rows in grouped.items():
        rows.sort(
            key=lambda row: (
                0 if row["_action"] == "bridge" else 1,
                int(row["_diff"]),
                -min(int(row["left_hsp_len"]), int(row["right_hsp_len"])),
                -float(row["left_pident"]),
                -float(row["right_pident"]),
            )
        )
        selected[gap_id] = rows[0]

    replacements: list[tuple[int, int, str, dict[str, str]]] = []
    for row in selected.values():
        start = int(row["gap_start"])
        end = int(row["gap_end"])
        if row["_action"] == "overlap_delete":
            overlap = int(row["flank_overlap_len"])
            deletion_end = min(len(draft), end + overlap)
            row["_deleted_overlap_bases"] = str(deletion_end - end)
            replacements.append((start, deletion_end, "", row))
            continue
        contig_seq = contigs.get(row["contig"])
        if contig_seq is None:
            continue
        left_boundary = round(float(row["left_boundary_on_contig"]))
        right_boundary = round(float(row["right_boundary_on_contig"]))
        bridge = extract_bridge(contig_seq, row["strand"], left_boundary, right_boundary)
        if bridge is None:
            continue
        row["_deleted_overlap_bases"] = "0"
        replacements.append((start, end, bridge, row))

    replacements.sort(key=lambda item: item[0])
    output_parts: list[str] = []
    cursor = 1
    last_end = 0
    for start, end, bridge, _row in replacements:
        if start <= last_end:
            continue
        output_parts.append(draft[cursor - 1 : start - 1])
        output_parts.append(bridge)
        cursor = end + 1
        last_end = end
    output_parts.append(draft[cursor - 1 :])
    filled = "".join(output_parts)
    used_rows = [row for _start, _end, _bridge, row in replacements]
    return FillResult(
        sequence=filled,
        used_rows=used_rows,
        candidate_rows_seen=sum(len(rows) for rows in grouped.values()),
        filled_reference_n_bases=sum(int(row["reference_gap_len"]) for row in used_rows),
        inserted_bridge_bases=sum(max(0, int(row["inferred_bridge_len"])) for row in used_rows if row["_action"] == "bridge"),
        deleted_overlap_bases=sum(int(row.get("_deleted_overlap_bases", "0")) for row in used_rows),
    )


def write_fill_outputs(out_prefix: Path, sample: str, result: FillResult, input_sequence: str) -> Path:
    fasta_path = out_prefix.with_name(out_prefix.name + ".fasta")
    write_fasta(FastaRecord(f"{sample}_gapclosed_candidate", result.sequence), fasta_path)
    with out_prefix.with_name(out_prefix.name + ".used_bridges.tsv").open("w") as handle:
        handle.write("gap_id\tgap_start\tgap_end\treference_gap_len\tcontig\tstrand\taction\tbridge_len\tflank_overlap_len\tlength_delta\tleft_pident\tright_pident\n")
        for row in result.used_rows:
            ref_len = int(row["reference_gap_len"])
            bridge_len = int(row["inferred_bridge_len"])
            deleted_overlap = int(row.get("_deleted_overlap_bases", "0"))
            if row["_action"] == "bridge":
                length_delta = max(0, bridge_len) - ref_len
            else:
                length_delta = -(ref_len + deleted_overlap)
            handle.write(
                "\t".join(
                    [
                        row["gap_id"],
                        row["gap_start"],
                        row["gap_end"],
                        row["reference_gap_len"],
                        row["contig"],
                        row["strand"],
                        row["_action"],
                        row["inferred_bridge_len"],
                        row["flank_overlap_len"],
                        str(length_delta),
                        row["left_pident"],
                        row["right_pident"],
                    ]
                )
                + "\n"
            )
    write_key_values(
        out_prefix.with_name(out_prefix.name + ".summary.tsv"),
        [
            ("input_length", len(input_sequence)),
            ("input_N", input_sequence.count("N")),
            ("candidate_rows_seen", result.candidate_rows_seen),
            ("gaps_filled", len(result.used_rows)),
            ("filled_reference_N_bases", result.filled_reference_n_bases),
            ("inserted_bridge_bases", result.inserted_bridge_bases),
            ("deleted_overlap_bases", result.deleted_overlap_bases),
            ("output_length", len(result.sequence)),
            ("output_N", result.sequence.count("N")),
            ("length_delta", len(result.sequence) - len(input_sequence)),
        ],
    )
    write_intervals(n_intervals(result.sequence), out_prefix.with_name(out_prefix.name + ".remaining_N_intervals.tsv"))
    return fasta_path


def fill_remaining_ns_from_consensus(draft: str, read_consensus: str) -> tuple[str, int]:
    if len(draft) != len(read_consensus):
        raise ValueError("Draft and read consensus lengths differ")
    output: list[str] = []
    filled = 0
    for draft_base, read_base in zip(draft, read_consensus):
        if draft_base == "N" and read_base in {"A", "C", "G", "T"}:
            output.append(read_base)
            filled += 1
        else:
            output.append(draft_base)
    return "".join(output), filled


def write_validation_summary(
    path: Path,
    final_fasta: Path,
    sequence: str,
    reference: FastaRecord,
    readcheck: ConsensusResult | None,
) -> None:
    rows: list[tuple[str, object]] = [
        ("final_fasta", final_fasta),
        ("final_length_bp", len(sequence)),
        ("final_N_count", sequence.count("N")),
        ("final_non_ACGT_count", sum(1 for base in sequence if base not in "ACGT")),
        ("reference_used", reference.name),
        ("reference_length_bp", len(reference.sequence)),
        ("length_delta_vs_reference", len(sequence) - len(reference.sequence)),
    ]
    if readcheck is not None:
        depths = [row[1] for row in readcheck.coverage_rows]
        rows.extend(
            [
                ("readcheck_alignments_used", readcheck.alignments_used),
                ("readcheck_covered_positions", readcheck.covered_positions),
                ("readcheck_covered_fraction", f"{readcheck.covered_positions / len(sequence):.4f}"),
                ("readcheck_callable_positions", readcheck.callable_positions),
                ("readcheck_callable_fraction", f"{readcheck.callable_positions / len(sequence):.4f}"),
                ("readcheck_ambiguous_positions", readcheck.ambiguous_positions),
                ("read_depth_min", min(depths) if depths else 0),
                ("read_depth_mean", f"{mean(depths):.2f}" if depths else "0.00"),
                ("read_depth_max", max(depths) if depths else 0),
            ]
        )
    write_key_values(path, rows)
