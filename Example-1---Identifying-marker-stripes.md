# Identifying marker stripes

This tutorial identifies cell-type-specific marker stripes from a per-cell stripe-score matrix.

## Input

- `stripe_score_<celltype>.tsv`: output from `scstripe score-cells`.
- `cell_metadata.tsv`: rows are cells and the `cell_type` column contains cell-type labels.

## Analysis

```python
import numpy as np
import pandas as pd
import scanpy as sc

score_table = pd.read_csv(
    "stripe_score_Blood.tsv",
    sep="\t",
)

# The first nine columns contain stripe coordinates and annotations
stripe_info = score_table.iloc[:, :9].copy()
scores = score_table.iloc[:, 9:].copy()
scores.index = (
    stripe_info["chr"].astype(str) + ":"
    + stripe_info["pos1"].astype(str) + "-"
    + stripe_info["pos2"].astype(str) + "|"
    + stripe_info["chr2"].astype(str) + ":"
    + stripe_info["pos3"].astype(str) + "-"
    + stripe_info["pos4"].astype(str)
)

metadata = pd.read_csv(
    "cell_metadata.tsv",
    sep="\t",
    index_col=0,
)

# Match cells
cells = scores.columns[scores.columns.isin(metadata.index)]
scores = scores.loc[:, cells]
metadata = metadata.loc[cells].copy()
metadata["cell_type"] = metadata["cell_type"].astype("category")

# A score of 1 indicates no enrichment over the matched flanks
scores = scores.mask(scores == 1, 0)

adata = sc.AnnData(
    X=scores.T.to_numpy(dtype=float),
    obs=metadata,
)
adata.obs_names = scores.columns.astype(str)
adata.var_names = scores.index.astype(str)

# Filter cells and stripes
adata = adata[np.count_nonzero(adata.X, axis=1) >= 3000].copy()
adata = adata[:, np.count_nonzero(adata.X, axis=0) >= 300].copy()

# Normalize and identify marker stripes
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.tl.rank_genes_groups(
    adata,
    groupby="cell_type",
    method="t-test",
    only_positive=True,
)

markers = sc.get.rank_genes_groups_df(adata, group=None)
markers = markers[
    (markers["pvals_adj"] < 0.05)
    & (markers["logfoldchanges"] > 0)
].rename(columns={
    "names": "stripe_id",
    "group": "cell_type",
})

markers.to_csv("marker_stripes.tsv", sep="\t", index=False)
```

## Output

`marker_stripes.tsv` contains the significant marker stripes for each cell type.

