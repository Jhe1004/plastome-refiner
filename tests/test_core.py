from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from plastome_refiner.core import (
    fill_bridged_gaps,
    fill_remaining_ns_from_consensus,
    iter_fastq,
    iter_fastq_pairs,
    prefilter_plastome_read_pairs,
    read_key_values,
)
from plastome_refiner.fasta import FastaRecord, read_genbank_one, write_fasta


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")


class BridgeFillTests(unittest.TestCase):
    def test_positive_bridge_replaces_ns(self) -> None:
        draft = "AAAANNNNTTTT"
        contigs = {"ctg1": "AAAACCCCTTTT"}
        candidates = [
            {
                "gap_id": "gap_001",
                "gap_start": "5",
                "gap_end": "8",
                "reference_gap_len": "4",
                "contig": "ctg1",
                "strand": "+",
                "left_boundary_on_contig": "4.0",
                "right_boundary_on_contig": "9.0",
                "inferred_bridge_len": "4",
                "flank_overlap_len": "0",
                "left_pident": "100.000",
                "left_hsp_len": "4",
                "right_pident": "100.000",
                "right_hsp_len": "4",
            }
        ]
        result = fill_bridged_gaps(
            draft,
            contigs,
            candidates,
            max_abs_diff=60,
            max_frac_diff=0.35,
            allow_overlap_deletions=True,
            max_overlap_deletion=50,
        )
        self.assertEqual(result.sequence, "AAAACCCCTTTT")
        self.assertEqual(result.sequence.count("N"), 0)

    def test_zero_length_bridge_deletes_gap(self) -> None:
        draft = "AAAANNNNTTTT"
        contigs = {"ctg1": "AAAATTTT"}
        candidates = [
            {
                "gap_id": "gap_001",
                "gap_start": "5",
                "gap_end": "8",
                "reference_gap_len": "4",
                "contig": "ctg1",
                "strand": "+",
                "left_boundary_on_contig": "4.0",
                "right_boundary_on_contig": "5.0",
                "inferred_bridge_len": "0",
                "flank_overlap_len": "0",
                "left_pident": "100.000",
                "left_hsp_len": "4",
                "right_pident": "100.000",
                "right_hsp_len": "4",
            }
        ]
        result = fill_bridged_gaps(
            draft,
            contigs,
            candidates,
            max_abs_diff=60,
            max_frac_diff=0.35,
            allow_overlap_deletions=True,
            max_overlap_deletion=50,
        )
        self.assertEqual(result.sequence, "AAAATTTT")

    def test_negative_bridge_deletes_gap_and_overlap(self) -> None:
        draft = "TAAACNNNNCTAG"
        contigs = {"ctg1": "TAAACTAG"}
        candidates = [
            {
                "gap_id": "gap_001",
                "gap_start": "6",
                "gap_end": "9",
                "reference_gap_len": "4",
                "contig": "ctg1",
                "strand": "+",
                "left_boundary_on_contig": "5.0",
                "right_boundary_on_contig": "5.0",
                "inferred_bridge_len": "-1",
                "flank_overlap_len": "1",
                "left_pident": "100.000",
                "left_hsp_len": "5",
                "right_pident": "100.000",
                "right_hsp_len": "4",
            }
        ]
        result = fill_bridged_gaps(
            draft,
            contigs,
            candidates,
            max_abs_diff=60,
            max_frac_diff=0.35,
            allow_overlap_deletions=True,
            max_overlap_deletion=50,
        )
        self.assertEqual(result.sequence, "TAAACTAG")
        self.assertEqual(result.deleted_overlap_bases, 1)

    def test_fill_remaining_ns_from_consensus(self) -> None:
        filled, count = fill_remaining_ns_from_consensus("AANNT", "AACGT")
        self.assertEqual(filled, "AACGT")
        self.assertEqual(count, 2)


class ReferenceParsingTests(unittest.TestCase):
    def test_read_genbank_origin(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "ref.gb"
            path.write_text(
                "LOCUS       TESTREF       8 bp    DNA     circular PLN 01-JAN-2000\n"
                "ACCESSION   ABC123\n"
                "ORIGIN\n"
                "        1 acgt acgt\n"
                "//\n"
            )
            record = read_genbank_one(path)
            self.assertEqual(record.name, "ABC123")
            self.assertEqual(record.sequence, "ACGTACGT")

    def test_write_fasta_roundtrip_shape(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "seq.fa"
            write_fasta(FastaRecord("x", "ACGT"), path)
            self.assertIn(">x", path.read_text())


class ReadPrefilterTests(unittest.TestCase):
    def test_fastq_rejects_sequence_quality_length_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "bad.fq"
            path.write_text("@read1\nACGT\n+\nIII\n")
            with self.assertRaisesRegex(ValueError, "sequence and quality lengths"):
                list(iter_fastq(path))

    def test_paired_fastq_rejects_different_record_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            reads1 = workdir / "reads_R1.fq"
            reads2 = workdir / "reads_R2.fq"
            write_fastq(reads1, [("pair1/1", "ACGT"), ("pair2/1", "ACGT")])
            write_fastq(reads2, [("pair1/2", "ACGT")])
            with self.assertRaisesRegex(ValueError, "different numbers of records"):
                list(iter_fastq_pairs(reads1, reads2))

    def test_prefilter_keeps_pairs_matching_reference_or_scaffold_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            reads1 = workdir / "reads_R1.fq"
            reads2 = workdir / "reads_R2.fq"
            out1 = workdir / "prefiltered_R1.fq.gz"
            out2 = workdir / "prefiltered_R2.fq.gz"
            summary = workdir / "summary.tsv"
            write_fastq(
                reads1,
                [
                    ("pair1/1", "TTTACGTAAA"),
                    ("pair2/1", "ATATATAT"),
                    ("pair3/1", "ATATATAT"),
                ],
            )
            write_fastq(
                reads2,
                [
                    ("pair1/2", "ATATATAT"),
                    ("pair2/2", "TATATATA"),
                    ("pair3/2", "GGGGTATA"),
                ],
            )

            result = prefilter_plastome_read_pairs(
                FastaRecord("ref", "ACGTACGTACGT"),
                [FastaRecord("scaffold", "GGGGTTTT")],
                reads1,
                reads2,
                out1,
                out2,
                summary,
                k=4,
            )

            kept_names = [record[0].strip() for record in iter_fastq(out1)]
            values = read_key_values(summary)
            self.assertEqual(result.input_pairs, 3)
            self.assertEqual(result.selected_pairs, 2)
            self.assertEqual(kept_names, ["@pair1/1", "@pair3/1"])
            self.assertEqual(values["selected_pairs"], "2")
            self.assertEqual(values["input_pairs"], "3")

    def test_prefilter_uses_circular_reference_junction_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            reads1 = workdir / "reads_R1.fq"
            reads2 = workdir / "reads_R2.fq"
            out1 = workdir / "prefiltered_R1.fq.gz"
            out2 = workdir / "prefiltered_R2.fq.gz"
            summary = workdir / "summary.tsv"
            write_fastq(reads1, [("junction/1", "TTCCCCAT")])
            write_fastq(reads2, [("junction/2", "ATATATAT")])

            result = prefilter_plastome_read_pairs(
                FastaRecord("circular_ref", "AAAACCCC"),
                [],
                reads1,
                reads2,
                out1,
                out2,
                summary,
                k=5,
            )

            self.assertEqual(result.selected_pairs, 1)
            self.assertEqual([record[0].strip() for record in iter_fastq(out1)], ["@junction/1"])


if __name__ == "__main__":
    unittest.main()
