# Contributing

Please open an issue before making a substantial change so that the expected biological behavior and validation data can be agreed on first.

## Development setup

```bash
git clone https://github.com/Jhe1004/plastome-refiner.git
cd plastome-refiner
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
```

Before submitting a pull request, run:

```bash
ruff check src tests examples
pytest
python -m build
twine check dist/*
```

New behavior should include a focused test. Changes that affect scaffold placement, consensus calling, bridge acceptance, or sequence output should also include a small reproducible example or a documented real-data regression. Do not commit private reads, unpublished assemblies, absolute server paths, BLAST databases, or full pipeline output directories.
