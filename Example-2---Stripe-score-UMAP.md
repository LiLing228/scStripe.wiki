This tutorial uses genome-wide per-cell stripe scores to visualize the major cell populations, cell types, cell-cycle phases, and developmental stages in the HiRES embryo dataset.

It uses the complete stripe-by-cell matrix generated in [[Example 1 - Identifying marker stripes]]:

```text
stripe_scores/all_stripe_scores.tsv
GSE223917_HiRES_emb_metadata.tsv
```

Unlike the marker-stripe heatmap in Example 1, this analysis does not binarize stripe scores.

## 1. Prepare the stripe-score matrix

Set scores equal to 1 to 0, corresponding to no enrichment relative to the matched flanks. Values below or above 1 are retained. Cells with fewer than 3,000 non-zero stripes and stripes detected in fewer than 300 cells are removed.

```python
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

output_dir = Path("stripe_score_umap")
output_dir.mkdir(exist_ok=True)

score_table = pd.read_csv(
    "stripe_scores/all_stripe_scores.tsv",
    sep="\t",
    index_col="stripe_id",
)
metadata = pd.read_csv(
    "GSE223917_HiRES_emb_metadata.tsv",
    sep="\t",
).set_index("Cellname")

score_table.columns = score_table.columns.astype(str)
metadata.index = metadata.index.astype(str)

# Identify cell columns by matching them to metadata cell IDs.
common_cells = [
    cell for cell in score_table.columns
    if cell in metadata.index
]
if not common_cells:
    raise ValueError("No cell IDs are shared by the score table and metadata")

stripe_scores = score_table.loc[:, common_cells].apply(
    pd.to_numeric,
    errors="raise",
)
metadata = metadata.loc[common_cells].copy()

# A score of 1 indicates no enrichment relative to the matched flanks.
stripe_scores = stripe_scores.mask(
    np.isclose(stripe_scores, 1.0),
    0.0,
)

adata = sc.AnnData(
    X=stripe_scores.T,
    obs=metadata,
)

sc.pp.filter_cells(adata, min_genes=3000)
sc.pp.filter_genes(adata, min_cells=300)
```

For visualization, group the detailed annotations into the four major populations used in the analysis.

```python
adata.obs["celltype"] = (
    adata.obs["Cell type"]
    .astype("string")
    .str.replace(" ", "_", regex=False)
)

embryonic_types = {
    "early_mesenchyme",
    "early_mesoderm",
    "intermediate_mesoderm",
    "mix_late_mesenchyme",
    "myocytes",
    "neural_ectoderm",
    "neural_tube",
    "early_neurons",
    "radial_glias",
    "oligodendrocytes_and_progenitors",
    "notochord",
    "NMP",
    "epithelial_cells",
    "epiblast_and_PS",
    "mitosis",
    "ExE_mesoderm",
    "endoderm",
    "schwann_cell_precursors",
}

adata.obs["main_population"] = "Other"
adata.obs.loc[
    adata.obs["celltype"].isin(embryonic_types),
    "main_population",
] = "Embryonic tissues"

major_groups = {
    "ExE_endoderm": "ExE endoderm",
    "ExE_ectoderm": "ExE ectoderm",
    "blood": "Blood",
}
for celltype, label in major_groups.items():
    adata.obs.loc[
        adata.obs["celltype"] == celltype,
        "main_population",
    ] = label

adata = adata[
    adata.obs["main_population"] != "Other"
].copy()
```

## 2. Calculate and plot the UMAP

Normalize the stripe-score signal per cell, apply `log1p`, and scale the matrix. The first 20 principal components are used to build a 35-nearest-neighbor graph, followed by Louvain clustering and UMAP.

```python
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.scale(adata, max_value=10)

max_pcs = min(100, adata.n_obs - 1, adata.n_vars)
sc.tl.pca(
    adata,
    n_comps=max_pcs,
    svd_solver="arpack",
)

sc.pp.neighbors(
    adata,
    n_neighbors=35,
    n_pcs=20,
)
sc.tl.louvain(
    adata,
    resolution=1.0,
    random_state=0,
    key_added="cluster",
)
sc.tl.umap(
    adata,
    min_dist=0.01,
    spread=5,
    random_state=0,
)

adata.write(output_dir / "stripe_score_umap.h5ad")
```

Plot the same embedding using four annotations:

```python
plot_keys = [
    ("main_population", "Four major populations"),
    ("celltype", "Cell types"),
    ("Cellcycle phase", "Cell-cycle phase"),
    ("Stage", "Developmental stage"),
]

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

for ax, (key, title) in zip(axes.flat, plot_keys):
    sc.pl.umap(
        adata,
        color=key,
        ax=ax,
        show=False,
        frameon=False,
        size=8,
        title=title,
    )

fig.tight_layout()
fig.savefig(
    output_dir / "stripe_score_umap.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close(fig)
```

## Expected result

The major populations should occupy distinct regions of the stripe-score UMAP. The same embedding can then be inspected by detailed cell type, cell-cycle phase, and developmental stage.

![Stripe-score UMAP](images/stripe_score_umap.png)

The analysis produces:

```text
stripe_score_umap/
├── stripe_score_umap.h5ad
└── stripe_score_umap.png
```
