# Stripe-score UMAP

This tutorial uses genome-wide per-cell stripe scores to visualize cell populations with UMAP.

## Input

- A concatenated stripe-score table containing all cells.
- A metadata table containing cell type, cell-cycle phase, and developmental stage.

## Analysis

```python
import numpy as np
import pandas as pd
import scanpy as sc

score_file = "all_stripe_signal_ratios_all_celltypes_concatenated.tsv"
metadata_file = "cell_metadata.tsv"

scores = pd.read_csv(score_file, sep="\t", index_col=0)
scores = scores.loc[scores["pvalue"].le(1)]

# The cell-by-stripe matrix follows the first 12 columns.
matrix = scores.iloc[:, 12:-1].astype(float)
matrix.columns = matrix.columns.astype(str)
matrix = matrix.mask(np.isclose(matrix, 1.0), 0.0)

metadata = pd.read_csv(metadata_file, sep="\t")
metadata["Cellname"] = metadata["Cellname"].astype(str)
metadata = metadata.set_index("Cellname")

common_cells = matrix.columns.intersection(metadata.index)
matrix = matrix.loc[:, common_cells]
metadata = metadata.loc[common_cells].copy()

metadata["celltype"] = (
    metadata["Cell type"].astype(str).str.replace(" ", "_")
)

embryonic_types = {
    "early_mesenchyme", "early_mesoderm", "intermediate_mesoderm",
    "mix_late_mesenchyme", "myocytes", "neural_ectoderm",
    "neural_tube", "early_neurons", "radial_glias",
    "oligodendrocytes_and_progenitors", "notochord", "NMP",
    "epithelial_cells", "epiblast_and_PS", "mitosis",
    "ExE_mesoderm", "endoderm", "schwann_cell_precursors",
}

metadata["maincelltype"] = "other"
metadata.loc[
    metadata["celltype"].isin(embryonic_types), "maincelltype"
] = "embryonic_tissues"

for label in ["ExE_endoderm", "ExE_ectoderm", "blood"]:
    metadata.loc[
        metadata["celltype"].eq(label), "maincelltype"
    ] = label

keep = metadata["maincelltype"].isin([
    "embryonic_tissues", "ExE_endoderm", "ExE_ectoderm", "blood",
])
matrix = matrix.loc[:, keep]
metadata = metadata.loc[keep]

adata = sc.AnnData(matrix.T)
adata.obs = metadata.loc[adata.obs_names].copy()

sc.pp.filter_cells(adata, min_genes=5000)
sc.pp.filter_genes(adata, min_cells=500)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.scale(adata, max_value=10)

sc.tl.pca(adata, n_comps=min(100, adata.n_obs - 1, adata.n_vars))
sc.pp.neighbors(adata, n_neighbors=35, n_pcs=20)
sc.tl.louvain(
    adata, resolution=1.0, random_state=0, key_added="cluster"
)
sc.tl.umap(adata, min_dist=0.01, spread=5, random_state=0)

sc.pl.umap(adata, color="maincelltype")
sc.pl.umap(adata, color="celltype")
sc.pl.umap(adata, color="Cellcycle phase")
sc.pl.umap(adata, color="Stage")
sc.pl.umap(adata, color="cluster")
```

## Output

The analysis produces a UMAP based on genome-wide stripe-score profiles across embryonic tissues, extraembryonic endoderm, extraembryonic ectoderm, and blood cells.
