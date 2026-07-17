# Changelog

All notable changes are documented in this file. The project follows [Semantic Versioning](https://semver.org/).

## [0.2.0] - 2026-07-17

### Added

- K-mer prefiltering of plastome-like read pairs with automatic fallback to the complete library.
- Reuse of the selected read set for consensus calling, gap-flank extraction, and final validation.
- Explicit FASTQ structure and paired-file consistency checks.
- Input and parameter validation, safe output names, and a reproducible run manifest.
- Conda environment, deterministic example data, validation documentation, and GitHub Actions checks.

### Changed

- Dependency checks now treat the selected mapper as required and the alternative mapper as optional.
- Packaging metadata now follows current `pyproject.toml` and SPDX license conventions.

## [0.1.0] - 2026-07-09

### Added

- Initial reference-guided scaffold placement, read-consensus filling, local bridge search, and final readcheck workflow.

[0.2.0]: https://github.com/Jhe1004/plastome-refiner/releases/tag/v0.2.0
[0.1.0]: https://github.com/Jhe1004/plastome-refiner/releases/tag/v0.1.0
