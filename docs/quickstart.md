# Quickstart

anndata-fcs converts between FCS files and {class}`~anndata.AnnData` objects {cite:p}`Virshup_2023`:
{func}`~anndata_fcs.read_fcs` reads an FCS file into an AnnData object and {func}`~anndata_fcs.write_fcs` writes one back.

```python
from anndata_fcs import read_fcs, write_fcs

# Read FCS file
adata = read_fcs("input.fcs")

# Per-channel keywords are var columns, e.g. the marker labels
adata.var["$PnS"]

# Global keywords are stored in uns
adata.uns["fcs"]["text"]

# Write FCS file
write_fcs("output.fcs", adata)
```

The {doc}`data_model` describes where each piece of FCS metadata is stored,
the {doc}`tutorials <notebooks/vignette>` go into more detail and the {doc}`API reference <api>` lists every function.
