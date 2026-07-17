from __future__ import annotations

import argparse
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__
from .core import (
    blastn,
    build_circular_reference,
    build_reference_guided_draft,
    bwa_consensus,
    detect_gap_bridges,
    extract_gap_flanks_and_reads,
    fill_bridged_gaps,
    fill_remaining_ns_from_consensus,
    make_blast_db,
    minimap2_consensus,
    prefix_fasta_records,
    prefilter_plastome_read_pairs,
    write_bridge_candidates,
    write_combined_fasta,
    write_consensus_outputs,
    write_fill_outputs,
    write_key_values,
    write_merge_outputs,
    write_scaffold_draft_outputs,
    write_validation_summary,
)
from .fasta import FastaRecord, n_intervals, read_fasta, read_reference_one, write_fasta, write_intervals
from .core import merge_scaffold_and_reads


def log(message: str) -> None:
    print(f"[plastome-refiner] {message}", file=sys.stderr)


def safe_sample_name(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._-")
    if not safe:
        raise SystemExit("Sample name must contain at least one ASCII letter or number")
    return safe


def validate_run_args(args: argparse.Namespace) -> str:
    input_paths = {
        "reference": args.reference,
        "scaffolds": args.scaffolds,
        "reads1": args.reads1,
        "reads2": args.reads2,
    }
    for index, path in enumerate(args.extra_contigs, start=1):
        input_paths[f"extra-contigs #{index}"] = path
    for label, path in input_paths.items():
        if not path.is_file():
            raise SystemExit(f"Input file not found for {label}: {path}")

    positive_parameters = {
        "threads": args.threads,
        "memory-gb": args.memory_gb,
        "min-scaffold-len": args.min_scaffold_len,
        "min-depth": args.min_depth,
        "prefilter-k": args.prefilter_k,
        "gap-k": args.gap_k,
        "gap-flank": args.gap_flank,
        "min-gap": args.min_gap,
        "min-bridge-len": args.min_bridge_len,
        "anchor-window": args.anchor_window,
    }
    for label, value in positive_parameters.items():
        if value < 1:
            raise SystemExit(f"--{label} must be at least 1")
    nonnegative_parameters = {
        "rounds": args.rounds,
        "min-mapq": args.min_mapq,
        "prefilter-min-pairs": args.prefilter_min_pairs,
        "max-abs-diff": args.max_abs_diff,
        "max-overlap-deletion": args.max_overlap_deletion,
    }
    for label, value in nonnegative_parameters.items():
        if value < 0:
            raise SystemExit(f"--{label} must be nonnegative")
    for label, value in {
        "min-scaffold-ident": args.min_scaffold_ident,
        "min-bridge-ident": args.min_bridge_ident,
    }.items():
        if not 0 <= value <= 100:
            raise SystemExit(f"--{label} must be between 0 and 100")
    if not 0.5 < args.min_majority <= 1.0:
        raise SystemExit("--min-majority must be greater than 0.5 and at most 1.0")
    if not 0 <= args.max_frac_diff <= 1.0:
        raise SystemExit("--max-frac-diff must be between 0 and 1")
    if args.outdir.exists() and not args.outdir.is_dir():
        raise SystemExit(f"Output path exists and is not a directory: {args.outdir}")

    requested_name = args.sample or args.scaffolds.stem
    sample = safe_sample_name(requested_name)
    if sample != requested_name:
        log(f"sample name normalized for output paths: {requested_name!r} -> {sample!r}")
    return sample


def resolve_executable(name_or_path: str) -> str | None:
    path = Path(name_or_path)
    if path.exists():
        return str(path)
    return shutil.which(name_or_path)


def require_executable(name_or_path: str, label: str) -> str:
    resolved = resolve_executable(name_or_path)
    if resolved is None:
        raise SystemExit(f"Required executable not found for {label}: {name_or_path}")
    return resolved


def optional_executable(name_or_path: str) -> str | None:
    return resolve_executable(name_or_path)


def run_spades(
    spades_cmd: str,
    reads1: Path,
    reads2: Path,
    outdir: Path,
    *,
    threads: int,
    memory_gb: int,
    isolate: bool,
    log_path: Path,
) -> Path:
    outdir.mkdir(parents=True, exist_ok=True)
    command = [
        spades_cmd,
        "-1",
        str(reads1),
        "-2",
        str(reads2),
        "-o",
        str(outdir),
        "-t",
        str(threads),
        "-m",
        str(memory_gb),
    ]
    if isolate:
        command.append("--isolate")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w") as handle:
        completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
    if completed.returncode != 0:
        raise RuntimeError(f"SPAdes failed with exit code {completed.returncode}: {' '.join(command)}")
    contigs = outdir / "contigs.fasta"
    if not contigs.exists():
        raise RuntimeError(f"SPAdes completed but {contigs} was not created")
    return contigs


def write_candidate_table(path: Path, rows: list[dict[str, str]]) -> None:
    write_bridge_candidates(path, rows)


def run_bridge_search_for_source(
    *,
    source_name: str,
    source_fasta: Path,
    flanks_fasta: Path,
    round_dir: Path,
    makeblastdb_cmd: str,
    blastn_cmd: str,
    min_ident: float,
    min_len: int,
    anchor_window: int,
) -> tuple[list[FastaRecord], list[dict[str, str]]]:
    prefixed_records = prefix_fasta_records(source_name, read_fasta(source_fasta))
    prefixed_fasta = round_dir / f"{source_name}.prefixed.fasta"
    write_combined_fasta(prefixed_records, prefixed_fasta)
    db_prefix = round_dir / f"{source_name}.blastdb"
    make_blast_db(makeblastdb_cmd, prefixed_fasta, db_prefix, round_dir / f"{source_name}.makeblastdb.log")
    blast_tsv = round_dir / f"gap_flanks_vs_{source_name}.blast.tsv"
    blastn(
        blastn_cmd,
        flanks_fasta,
        db_prefix,
        blast_tsv,
        include_query_subject_seq=False,
        log_path=round_dir / f"gap_flanks_vs_{source_name}.blast.log",
    )
    candidates = detect_gap_bridges(blast_tsv, min_ident=min_ident, min_len=min_len, anchor_window=anchor_window)
    write_candidate_table(round_dir / f"{source_name}.bridge_candidates.tsv", candidates)
    return prefixed_records, candidates


def command_check_deps(args: argparse.Namespace) -> int:
    tools = {
        "makeblastdb": args.makeblastdb,
        "blastn": args.blastn,
        "minimap2": args.minimap2,
        "bwa": args.bwa,
        "spades": args.spades,
    }
    required = {"makeblastdb", "blastn", args.mapper}
    missing = 0
    for label, command in tools.items():
        resolved = optional_executable(command)
        if resolved is None:
            optional_note = "\trequired" if label in required else "\toptional"
            print(f"{label}\tMISSING\t{command}{optional_note}")
            if label in required:
                missing += 1
        else:
            print(f"{label}\tOK\t{resolved}")
    return 1 if missing else 0


def call_read_consensus(
    *,
    mapper: str,
    minimap2_cmd: str | None,
    bwa_cmd: str | None,
    reference_fasta: Path,
    reads1: Path,
    reads2: Path,
    reference: FastaRecord,
    threads: int,
    min_depth: int,
    min_majority: float,
    min_mapq: int,
    log_path: Path,
):
    if mapper == "minimap2":
        if minimap2_cmd is None:
            raise RuntimeError("minimap2 mapper requested but minimap2 executable was not resolved")
        return minimap2_consensus(
            minimap2_cmd,
            reference_fasta,
            reads1,
            reads2,
            reference,
            threads=threads,
            min_depth=min_depth,
            min_majority=min_majority,
            min_mapq=min_mapq,
            log_path=log_path,
        )
    if mapper == "bwa":
        if bwa_cmd is None:
            raise RuntimeError("bwa mapper requested but bwa executable was not resolved")
        return bwa_consensus(
            bwa_cmd,
            reference_fasta,
            reads1,
            reads2,
            reference,
            threads=threads,
            min_depth=min_depth,
            min_majority=min_majority,
            min_mapq=min_mapq,
            log_path=log_path,
        )
    raise RuntimeError(f"Unsupported mapper: {mapper}")


def command_run(args: argparse.Namespace) -> int:
    sample = validate_run_args(args)
    makeblastdb_cmd = require_executable(args.makeblastdb, "makeblastdb")
    blastn_cmd = require_executable(args.blastn, "blastn")
    minimap2_cmd = optional_executable(args.minimap2)
    bwa_cmd = optional_executable(args.bwa)
    if args.mapper == "minimap2" and minimap2_cmd is None:
        raise SystemExit(f"Required executable not found for minimap2 mapper: {args.minimap2}")
    if args.mapper == "bwa" and bwa_cmd is None:
        raise SystemExit(f"Required executable not found for bwa mapper: {args.bwa}")
    spades_cmd = None if args.skip_spades else optional_executable(args.spades)
    if not args.skip_spades and spades_cmd is None:
        log(f"SPAdes executable was not found ({args.spades}); continuing with scaffolds and --extra-contigs only.")

    outdir = args.outdir.resolve()
    if outdir.exists() and any(outdir.iterdir()):
        log(f"output directory is not empty; existing files may be overwritten: {outdir}")
    data_dir = outdir / "data"
    results_dir = outdir / "results"
    logs_dir = outdir / "logs"
    rounds_dir = outdir / "rounds"
    for directory in (data_dir, results_dir, logs_dir, rounds_dir):
        directory.mkdir(parents=True, exist_ok=True)

    reference = read_reference_one(args.reference)
    log(f"reference: {reference.name}, {len(reference.sequence)} bp")

    reference_fasta = data_dir / "reference.fasta"
    reference_x2 = data_dir / "reference_x2.fasta"
    build_circular_reference(reference, reference_fasta, reference_x2)
    ref_db = data_dir / "reference_x2.blastdb"
    make_blast_db(makeblastdb_cmd, reference_x2, ref_db, logs_dir / "reference_x2.makeblastdb.log")

    scaffolds = read_fasta(args.scaffolds)
    active_reads1 = args.reads1
    active_reads2 = args.reads2
    prefilter_used = False
    prefilter_summary: dict[str, str] = {
        "enabled": str(args.prefilter_reads),
        "used": "False",
        "k": str(args.prefilter_k),
        "min_pairs": str(args.prefilter_min_pairs),
        "input_pairs": "not_run",
        "selected_pairs": "not_run",
        "selected_fraction": "not_run",
        "unique_kmers_including_revcomp": "not_run",
        "source_records": "not_run",
        "source_bases": "not_run",
    }
    if args.prefilter_reads:
        prefiltered_reads1 = data_dir / "prefiltered_plastome_R1.fq.gz"
        prefiltered_reads2 = data_dir / "prefiltered_plastome_R2.fq.gz"
        log(f"prefiltering read pairs with {args.prefilter_k}-mers from reference and scaffolds")
        prefilter_result = prefilter_plastome_read_pairs(
            reference,
            scaffolds,
            args.reads1,
            args.reads2,
            prefiltered_reads1,
            prefiltered_reads2,
            data_dir / "prefiltered_plastome_reads.summary.tsv",
            k=args.prefilter_k,
        )
        prefilter_summary.update(
            {
                "input_pairs": str(prefilter_result.input_pairs),
                "selected_pairs": str(prefilter_result.selected_pairs),
                "selected_fraction": f"{prefilter_result.selected_fraction:.6f}",
                "unique_kmers_including_revcomp": str(prefilter_result.unique_kmers_including_revcomp),
                "source_records": str(prefilter_result.source_records),
                "source_bases": str(prefilter_result.source_bases),
            }
        )
        log(
            "prefilter selected "
            f"{prefilter_result.selected_pairs}/{prefilter_result.input_pairs} read pairs "
            f"({prefilter_result.selected_fraction:.6f})"
        )
        if prefilter_result.selected_pairs >= args.prefilter_min_pairs:
            active_reads1 = prefiltered_reads1
            active_reads2 = prefiltered_reads2
            prefilter_used = True
            prefilter_summary["used"] = "True"
        else:
            log(
                "prefilter selected fewer than "
                f"{args.prefilter_min_pairs} read pairs; falling back to original reads"
            )

    scaffold_blast = results_dir / "scaffolds_vs_reference_x2.withseq.blast.tsv"
    log(f"mapping {len(scaffolds)} scaffold records to doubled circular reference")
    blastn(
        blastn_cmd,
        args.scaffolds,
        ref_db,
        scaffold_blast,
        include_query_subject_seq=True,
        log_path=logs_dir / "scaffolds_vs_reference_x2.blast.log",
    )
    draft, draft_summary, accepted_rows, gap_rows, covered_rows, usage_rows = build_reference_guided_draft(
        reference,
        scaffolds,
        scaffold_blast,
        min_ident=args.min_scaffold_ident,
        min_len=args.min_scaffold_len,
    )
    draft_prefix = results_dir / f"{sample}.ref_guided_draft"
    write_scaffold_draft_outputs(
        draft_prefix,
        sample,
        reference.name,
        draft,
        draft_summary,
        accepted_rows,
        gap_rows,
        covered_rows,
        usage_rows,
    )
    log(f"scaffold draft N bases: {draft.count('N')}")

    log(f"calling read consensus on reference coordinates with {args.mapper}")
    read_consensus = call_read_consensus(
        mapper=args.mapper,
        minimap2_cmd=minimap2_cmd,
        bwa_cmd=bwa_cmd,
        reference_fasta=reference_fasta,
        reads1=active_reads1,
        reads2=active_reads2,
        reference=reference,
        threads=args.threads,
        min_depth=args.min_depth,
        min_majority=args.min_majority,
        min_mapq=args.min_mapq,
        log_path=logs_dir / f"reads_to_reference.{args.mapper}.log",
    )
    write_consensus_outputs(results_dir / f"{sample}.read_consensus", reference, read_consensus)
    merged = merge_scaffold_and_reads(draft, read_consensus.sequence)
    current_sequence = merged.sequence
    write_merge_outputs(results_dir / f"{sample}.scaffold_read_filled", sample, merged)
    log(f"after read filling N bases: {current_sequence.count('N')}")

    source_paths: list[tuple[str, Path]] = [("getorganelle_scaffolds", args.scaffolds)]
    for index, extra in enumerate(args.extra_contigs or [], start=1):
        source_paths.append((f"extra_contigs_{index}", extra))

    for round_index in range(1, args.rounds + 1):
        gaps = n_intervals(current_sequence)
        if not gaps:
            log(f"round {round_index}: no N gaps remain")
            break
        round_dir = rounds_dir / f"round_{round_index:02d}"
        round_dir.mkdir(parents=True, exist_ok=True)
        write_intervals(gaps, round_dir / "input_N_intervals.tsv")
        draft_record = FastaRecord(f"{sample}_round_{round_index:02d}_input", current_sequence)
        round_input_fasta = round_dir / "input_draft.fasta"
        write_fasta(draft_record, round_input_fasta)
        flank_reads1 = round_dir / "gapflank_R1.fq.gz"
        flank_reads2 = round_dir / "gapflank_R2.fq.gz"
        flanks_fasta = round_dir / "gap_flanks.fasta"
        log(f"round {round_index}: extracting gap-flank reads from {len(gaps)} N intervals")
        extract_gap_flanks_and_reads(
            draft_record,
            gaps,
            active_reads1,
            active_reads2,
            flank_reads1,
            flank_reads2,
            flanks_fasta,
            round_dir / "gapflank_extract.summary.tsv",
            k=args.gap_k,
            flank=args.gap_flank,
            min_gap=args.min_gap,
        )

        round_sources = list(source_paths)
        if spades_cmd is not None:
            log(f"round {round_index}: running SPAdes on selected gap-flank reads")
            spades_contigs = run_spades(
                spades_cmd,
                flank_reads1,
                flank_reads2,
                round_dir / "spades",
                threads=args.threads,
                memory_gb=args.memory_gb,
                isolate=args.spades_isolate,
                log_path=round_dir / "spades.log",
            )
            round_sources.append((f"spades_round_{round_index:02d}", spades_contigs))

        combined_records: list[FastaRecord] = []
        combined_candidates: list[dict[str, str]] = []
        for source_name, source_fasta in round_sources:
            log(f"round {round_index}: searching bridges in {source_name}")
            records, candidates = run_bridge_search_for_source(
                source_name=source_name,
                source_fasta=source_fasta,
                flanks_fasta=flanks_fasta,
                round_dir=round_dir,
                makeblastdb_cmd=makeblastdb_cmd,
                blastn_cmd=blastn_cmd,
                min_ident=args.min_bridge_ident,
                min_len=args.min_bridge_len,
                anchor_window=args.anchor_window,
            )
            combined_records.extend(records)
            combined_candidates.extend(candidates)

        combined_fasta = round_dir / "combined_bridge_sources.fasta"
        combined_tsv = round_dir / "combined_bridge_candidates.tsv"
        write_combined_fasta(combined_records, combined_fasta)
        write_bridge_candidates(combined_tsv, combined_candidates)
        contig_map = {record.name: record.sequence for record in combined_records}
        fill_result = fill_bridged_gaps(
            current_sequence,
            contig_map,
            combined_candidates,
            max_abs_diff=args.max_abs_diff,
            max_frac_diff=args.max_frac_diff,
            allow_overlap_deletions=not args.no_overlap_deletions,
            max_overlap_deletion=args.max_overlap_deletion,
        )
        write_fill_outputs(round_dir / "gapclosed", sample, fill_result, current_sequence)
        log(
            f"round {round_index}: filled {len(fill_result.used_rows)} gaps; "
            f"N {current_sequence.count('N')} -> {fill_result.sequence.count('N')}"
        )
        if fill_result.sequence == current_sequence:
            log(f"round {round_index}: no sequence change; stopping bridge rounds")
            break
        current_sequence = fill_result.sequence

    final_pre_consensus = FastaRecord(f"{sample}_pre_final", current_sequence)
    pre_final_fasta = results_dir / f"{sample}.pre_final_gapclosed.fasta"
    write_fasta(final_pre_consensus, pre_final_fasta)

    log("running final readcheck and filling any remaining N positions supported by reads")
    pre_readcheck = call_read_consensus(
        mapper=args.mapper,
        minimap2_cmd=minimap2_cmd,
        bwa_cmd=bwa_cmd,
        reference_fasta=pre_final_fasta,
        reads1=active_reads1,
        reads2=active_reads2,
        reference=final_pre_consensus,
        threads=args.threads,
        min_depth=args.min_depth,
        min_majority=args.min_majority,
        min_mapq=args.min_mapq,
        log_path=logs_dir / f"reads_to_pre_final.{args.mapper}.log",
    )
    write_consensus_outputs(results_dir / f"{sample}.pre_final_readcheck", final_pre_consensus, pre_readcheck)
    final_sequence, consensus_filled = fill_remaining_ns_from_consensus(current_sequence, pre_readcheck.sequence)
    final_fasta = results_dir / f"{sample}.plastome_refined.fasta"
    write_fasta(FastaRecord(f"{sample}_plastome_refined", final_sequence), final_fasta)
    write_key_values(
        results_dir / f"{sample}.final_consensus_fill.summary.tsv",
        [
            ("input_N", current_sequence.count("N")),
            ("read_consensus_filled_N", consensus_filled),
            ("output_N", final_sequence.count("N")),
        ],
    )

    final_record = FastaRecord(f"{sample}_plastome_refined", final_sequence)
    log("running final readcheck on refined plastome")
    final_readcheck = call_read_consensus(
        mapper=args.mapper,
        minimap2_cmd=minimap2_cmd,
        bwa_cmd=bwa_cmd,
        reference_fasta=final_fasta,
        reads1=active_reads1,
        reads2=active_reads2,
        reference=final_record,
        threads=args.threads,
        min_depth=args.min_depth,
        min_majority=args.min_majority,
        min_mapq=args.min_mapq,
        log_path=logs_dir / f"reads_to_final.{args.mapper}.log",
    )
    write_consensus_outputs(results_dir / f"{sample}.final_readcheck", final_record, final_readcheck)
    validation_summary = results_dir / f"{sample}.validation_summary.tsv"
    write_validation_summary(validation_summary, final_fasta, final_sequence, reference, final_readcheck)
    write_key_values(
        outdir / "run_manifest.tsv",
        [
            ("plastome_refiner_version", __version__),
            ("command", shlex.join(sys.argv)),
            ("sample", sample),
            ("reference_input", args.reference.resolve()),
            ("reference", reference.name),
            ("reference_length", len(reference.sequence)),
            ("scaffolds_input", args.scaffolds.resolve()),
            ("reads1_input", args.reads1.resolve()),
            ("reads2_input", args.reads2.resolve()),
            ("mapper", args.mapper),
            ("threads", args.threads),
            ("memory_gb", args.memory_gb),
            ("read_prefilter_enabled", args.prefilter_reads),
            ("read_prefilter_used", prefilter_used),
            ("read_prefilter_k", prefilter_summary["k"]),
            ("read_prefilter_min_pairs", prefilter_summary["min_pairs"]),
            ("read_prefilter_input_pairs", prefilter_summary["input_pairs"]),
            ("read_prefilter_selected_pairs", prefilter_summary["selected_pairs"]),
            ("read_prefilter_selected_fraction", prefilter_summary["selected_fraction"]),
            ("read_prefilter_unique_kmers_including_revcomp", prefilter_summary["unique_kmers_including_revcomp"]),
            ("read_prefilter_source_records", prefilter_summary["source_records"]),
            ("read_prefilter_source_bases", prefilter_summary["source_bases"]),
            ("active_reads1", active_reads1),
            ("active_reads2", active_reads2),
            ("final_fasta", final_fasta),
            ("validation_summary", validation_summary),
            ("final_length", len(final_sequence)),
            ("final_N_count", final_sequence.count("N")),
            ("final_non_ACGT_count", sum(1 for base in final_sequence if base not in "ACGT")),
            ("rounds_requested", args.rounds),
        ],
    )
    log(f"final FASTA: {final_fasta}")
    log(f"final N bases: {final_sequence.count('N')}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="plastome-refiner",
        description="Complete GetOrganelle plastome scaffolds by reference-guided placement, short-read consensus, and local gap bridging.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    dep = subparsers.add_parser("check-deps", help="Check external executables.")
    dep.add_argument("--makeblastdb", default="makeblastdb")
    dep.add_argument("--blastn", default="blastn")
    dep.add_argument("--minimap2", default="minimap2")
    dep.add_argument("--bwa", default="bwa")
    dep.add_argument("--mapper", choices=["minimap2", "bwa"], default="minimap2")
    dep.add_argument("--spades", default="spades.py")
    dep.set_defaults(func=command_check_deps)

    run = subparsers.add_parser("run", help="Run the full reference-guided plastome refinement pipeline.")
    run.add_argument("--reference", type=Path, required=True, help="Complete plastome reference in FASTA or GenBank format.")
    run.add_argument("--scaffolds", type=Path, required=True, help="GetOrganelle plastome scaffold FASTA.")
    run.add_argument("--reads1", type=Path, required=True, help="Paired-end read 1 FASTQ(.gz).")
    run.add_argument("--reads2", type=Path, required=True, help="Paired-end read 2 FASTQ(.gz).")
    run.add_argument("--outdir", type=Path, required=True, help="Output directory.")
    run.add_argument("--sample", default=None, help="Sample name used for output files.")
    run.add_argument("--extra-contigs", type=Path, action="append", default=[], help="Additional contig FASTA files to search for gap bridges. May be used multiple times.")
    run.add_argument("--rounds", type=int, default=2, help="Number of gap-bridging rounds.")
    run.add_argument("--threads", type=int, default=8)
    run.add_argument("--memory-gb", type=int, default=16)
    run.add_argument("--makeblastdb", default="makeblastdb")
    run.add_argument("--blastn", default="blastn")
    run.add_argument("--minimap2", default="minimap2")
    run.add_argument("--bwa", default="bwa")
    run.add_argument("--mapper", choices=["minimap2", "bwa"], default="minimap2", help="Short-read mapper used for read consensus.")
    run.add_argument("--spades", default="spades.py")
    run.add_argument("--skip-spades", action="store_true", help="Do not run SPAdes; use scaffolds and --extra-contigs only for bridge search.")
    run.add_argument("--spades-isolate", action="store_true", help="Pass --isolate to SPAdes.")
    run.add_argument("--min-scaffold-ident", type=float, default=95.0)
    run.add_argument("--min-scaffold-len", type=int, default=300)
    run.add_argument("--min-depth", type=int, default=3)
    run.add_argument("--min-majority", type=float, default=0.70)
    run.add_argument("--min-mapq", type=int, default=0)
    run.add_argument(
        "--prefilter-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Prefilter input read pairs with reference/scaffold k-mers before mapping and gap-flank extraction.",
    )
    run.add_argument("--prefilter-k", type=int, default=31, help="K-mer size used by --prefilter-reads.")
    run.add_argument(
        "--prefilter-min-pairs",
        type=int,
        default=1000,
        help="Fall back to original reads if prefiltering selects fewer paired reads than this threshold.",
    )
    run.add_argument("--gap-k", type=int, default=31)
    run.add_argument("--gap-flank", type=int, default=1000)
    run.add_argument("--min-gap", type=int, default=1)
    run.add_argument("--min-bridge-ident", type=float, default=90.0)
    run.add_argument("--min-bridge-len", type=int, default=40)
    run.add_argument("--anchor-window", type=int, default=250)
    run.add_argument("--max-abs-diff", type=int, default=60)
    run.add_argument("--max-frac-diff", type=float, default=0.35)
    run.add_argument("--max-overlap-deletion", type=int, default=50)
    run.add_argument("--no-overlap-deletions", action="store_true", help="Disable overlap-aware deletions for negative bridge candidates.")
    run.set_defaults(func=command_run)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)
