# Release checklist

## Repository

- [ ] Create the public repository `Jhe1004/plastome-refiner` without an auto-generated README or license.
- [ ] Add this local repository as `origin` and push the `main` branch.
- [ ] Confirm that the CI workflow passes on Python 3.10-3.13.
- [ ] Review the rendered README, links, citation metadata, and issue form on GitHub.

## Version

- [ ] Confirm that `pyproject.toml`, `src/plastome_refiner/__init__.py`, `CITATION.cff`, and `CHANGELOG.md` contain the same version.
- [ ] Run `ruff check src tests examples` and `pytest`.
- [ ] Run the toy-data workflow and confirm a 1,200 bp result with zero `N` bases.
- [ ] Run `python -m build` and `twine check dist/*`.

## Publication

- [ ] Push the annotated tag `v0.2.0`; the release workflow will attach the source distribution and wheel.
- [ ] Connect the GitHub repository to Zenodo and archive the tagged release.
- [ ] Add the Zenodo DOI and associated article citation to `CITATION.cff`, `README.md`, and the manuscript data-availability statement.
