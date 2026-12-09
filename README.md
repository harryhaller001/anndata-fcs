# anndata-fcs

[![Tests][badge-tests]][tests]
[![Coverage][badge-coverage]][coverage]
[![Documentation][badge-docs]][documentation]
[![PyPI][badge-pypi]][pypi]
[![Python versions][badge-python]][pypi]
[![License][badge-license]][license]

[badge-tests]: https://img.shields.io/github/actions/workflow/status/harryhaller001/anndata-fcs/testing.yml?branch=main
[badge-coverage]: https://codecov.io/gh/harryhaller001/anndata-fcs/branch/main/graph/badge.svg
[badge-docs]: https://app.readthedocs.org/projects/anndata-fcs/badge/
[badge-pypi]: https://img.shields.io/pypi/v/anndata-fcs
[badge-python]: https://img.shields.io/pypi/pyversions/anndata-fcs
[badge-license]: https://img.shields.io/pypi/l/anndata-fcs

Converting between FCS files and `AnnData` objects without losing metadata. Per-channel FCS keywords are stored as `var`
columns (`$PnS`, `$PnR`, …) and global keywords in `uns["fcs"]`, and `obs` and `var` of `AnnData` objects are embedded
in FCS files. For reading and writing FCS files, `anndata-fcs` uses the [FlowIO][] package.

## Getting started

```python
from anndata_fcs import read_fcs, write_fcs

adata = read_fcs("input.fcs")
write_fcs("output.fcs", adata)
```

Please refer to the [documentation][], in particular the [quickstart][], the [data model][] and the
[API documentation][].

## Installation

Install `anndata-fcs` from [PyPI][]:

```bash
uv add anndata-fcs  # or: pip install anndata-fcs
```

For the development version and the dependencies, see the [installation][] section in the docs. To work on
`anndata-fcs` itself, see the [contributing guide][].

## Release notes

See the [changelog][].

## Contact

For questions and help requests, you can reach out in the [scverse discourse][]. If you found a bug, please use the
[issue tracker][].

## License

[MIT][license]

[flowio]: https://flowio.readthedocs.io/
[pypi]: https://pypi.org/project/anndata-fcs
[license]: https://github.com/harryhaller001/anndata-fcs/blob/main/LICENSE
[scverse discourse]: https://discourse.scverse.org/
[issue tracker]: https://github.com/harryhaller001/anndata-fcs/issues
[tests]: https://github.com/harryhaller001/anndata-fcs/actions/workflows/testing.yml
[coverage]: https://codecov.io/gh/harryhaller001/anndata-fcs
[documentation]: https://anndata-fcs.readthedocs.io
[quickstart]: https://anndata-fcs.readthedocs.io/page/quickstart.html
[data model]: https://anndata-fcs.readthedocs.io/page/data_model.html
[installation]: https://anndata-fcs.readthedocs.io/page/installation.html
[contributing guide]: https://anndata-fcs.readthedocs.io/page/contributing.html
[changelog]: https://anndata-fcs.readthedocs.io/page/changelog.html
[api documentation]: https://anndata-fcs.readthedocs.io/page/api.html
