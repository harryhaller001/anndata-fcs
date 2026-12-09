# Installation

anndata-fcs needs Python {{ requires_python }}.
We recommend [uv][], which installs Python for you and keeps each project’s dependencies in their own virtual environment.

## PyPI

Install the latest release from [PyPI][]:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add anndata-fcs
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install anndata-fcs
```
::::
:::::

## Development version

Install the latest development version from GitHub:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add git+https://github.com/harryhaller001/anndata-fcs.git
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install git+https://github.com/harryhaller001/anndata-fcs.git
```
::::
:::::

To work on anndata-fcs itself, see {doc}`contributing`.

## Dependencies

anndata-fcs reads and writes FCS files with [FlowIO][], and builds on {mod}`anndata`, {mod}`numpy` and {mod}`pandas`.

[uv]: https://docs.astral.sh/uv/
[pypi]: https://pypi.org/project/anndata-fcs
[flowio]: https://flowio.readthedocs.io/
