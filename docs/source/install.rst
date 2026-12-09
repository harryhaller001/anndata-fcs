
.. Licensed under the MIT License
.. _install:


============
Installation
============

.. highlight:: console
.. _setuptools: https://pypi.org/project/setuptools/


For installation of this package you need to have Python 3.12 or newer installed. You can install ``anndata-fcs`` with ``uv``::

    uv add anndata-fcs


Development
-----------

Install development version of ``anndata-fcs`` with::

    git clone https://github.com/harryhaller001/anndata-fcs.git


Install `hatch <https://hatch.pypa.io/>`_ and the git hooks::

    uv tool install hatch
    uvx prek install


Development tasks run in hatch environments defined in ``pyproject.toml``::

    # Run unit tests with the newest supported Python version
    hatch test

    # Run unit tests with all supported Python versions, with coverage
    hatch test --all --cover

    # Run type checks with ty
    hatch check types

    # Run linting and formatting
    hatch check --fix

    # Build the documentation
    hatch run docs:build


Dependencies
------------

Required dependencies:

- `flowio>=1.4` (Documentation: https://flowio.readthedocs.io/en/latest)
- `anndata` (Documentation: https://anndata.readthedocs.io/en/latest)
- `numpy`, `pandas`
