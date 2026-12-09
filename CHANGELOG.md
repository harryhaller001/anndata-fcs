# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog][],
and this project adheres to [Semantic Versioning][].

[keep a changelog]: https://keepachangelog.com/
[semantic versioning]: https://semver.org/

## [Unreleased]

## [0.3.1] - 2026-12-09

### Changed

- **Breaking:** `write_fcs` takes the target file first, following `anndata`'s `write_*` functions: `write_fcs(filepath, adata)`.
- **Breaking:** renamed the first argument of `read_fcs` from `file` to `filename` and of `write_fcs` from `file` to `filepath`.
- Project tooling follows the [cookiecutter-scverse][] template.
- Documentation is hosted on [Read the Docs](https://anndata-fcs.readthedocs.io/) and uses the scverse theme.

### Added

- CITE-seq preprocessing tutorial in the documentation.
- `session-info2` dependency for version information in bug reports.

### Removed

- Support for Python 3.11.

[cookiecutter-scverse]: https://github.com/scverse/cookiecutter-scverse

## [0.3.0] - 2026-11-15

Rework of the package around reading and writing FCS files with consistent metadata.

### Added

- `read_fcs` and `write_fcs` to convert between FCS files and `AnnData` objects.
- Per-channel keywords are stored as `var` columns (`$PnS`, `$PnR`, …), global keywords in `uns["fcs"]` (`FCSMetadata`).
- `obs` and `var` of `AnnData` objects are embedded in written FCS files and restored on reading.
- Optional preprocessed layer with gain, log and time scaling applied (`read_fcs(..., preprocess=True)`).
- `FCSConversionWarning` for information that cannot be stored in an FCS file.
- Keyword parsing according to the FCS 3.1 standard.

### Removed

- **Breaking:** `fcs_to_anndata`, `anndata_to_fcs`, `fcs_to_dataframe`, `gate_polygon`, `gate_polygon_subset` and `scatter`.

## [0.2.1] - 2026-11-13

### Added

- Support for Python 3.14.

### Changed

- Updated dependencies and CI.

## [0.2.0] - 2026-02-28

### Changed

- Build with `uv_build` and manage the development environment with `uv`.
- Type checking with `ty`.

### Removed

- Support for Python 3.10.

## [0.1.1] - 2025-05-17

### Added

- Support for `flowio` 1.4.0, with a legacy mode for older versions.
- Coverage reports with Codecov.

### Changed

- Documentation uses `sphinx-book-theme`.
- Documentation and data are excluded from the source distribution.

## [0.1.0] - 2025-01-24

### Added

- Conversion between `flowio.FlowData` and `AnnData` objects.
- Polygon gating and scatter plots.

[unreleased]: https://github.com/harryhaller001/anndata-fcs/compare/0.3.1...HEAD
[0.3.1]: https://github.com/harryhaller001/anndata-fcs/compare/0.3.0...0.3.1
[0.3.0]: https://github.com/harryhaller001/anndata-fcs/compare/0.2.1...0.3.0
[0.2.1]: https://github.com/harryhaller001/anndata-fcs/compare/0.2.0...0.2.1
[0.2.0]: https://github.com/harryhaller001/anndata-fcs/compare/0.1.1...0.2.0
[0.1.1]: https://github.com/harryhaller001/anndata-fcs/compare/0.1.0...0.1.1
[0.1.0]: https://github.com/harryhaller001/anndata-fcs/releases/tag/0.1.0
