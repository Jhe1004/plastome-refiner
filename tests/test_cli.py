from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from plastome_refiner.cli import build_parser, safe_sample_name, validate_run_args


class CliValidationTests(unittest.TestCase):
    def test_safe_sample_name_normalizes_path_unsafe_characters(self) -> None:
        self.assertEqual(safe_sample_name("R. micranthum/2026042001"), "R._micranthum_2026042001")

    def test_validate_run_args_rejects_nonpositive_threads(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            paths = []
            for name in ("reference.fa", "scaffolds.fa", "reads1.fq", "reads2.fq"):
                path = workdir / name
                path.touch()
                paths.append(path)
            parser = build_parser()
            args = parser.parse_args(
                [
                    "run",
                    "--reference",
                    str(paths[0]),
                    "--scaffolds",
                    str(paths[1]),
                    "--reads1",
                    str(paths[2]),
                    "--reads2",
                    str(paths[3]),
                    "--outdir",
                    str(workdir / "output"),
                    "--threads",
                    "0",
                ]
            )
            with self.assertRaisesRegex(SystemExit, "--threads must be at least 1"):
                validate_run_args(args)

    def test_check_deps_accepts_mapper_selection(self) -> None:
        parser = build_parser()
        args = parser.parse_args(["check-deps", "--mapper", "bwa"])
        self.assertEqual(args.mapper, "bwa")


if __name__ == "__main__":
    unittest.main()
