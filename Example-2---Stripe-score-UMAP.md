This tutorial uses genome-wide per-cell stripe scores to visualize the major cell populations, cell types, cell-cycle phases, and developmental stages in the HiRES embryo dataset.

It uses the complete stripe-by-cell matrix generated in [[Example 1 - Identifying marker stripes]]:

```text
stripe_scores/all_stripe_scores.tsv
GSE223917_HiRES_emb_metadata.tsv
```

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

Plot the four major populations, cell-cycle phases, and Louvain clusters as separate views of the same embedding:

```python
def save_umap(color, title, filename):
    sc.pl.umap(
        adata,
        color=color,
        show=False,
        frameon=False,
        size=8,
        title=title,
    )
    plt.savefig(
        output_dir / filename,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()

save_umap(
    "main_population",
    "Four major populations",
    "umap_main_population.png",
)
save_umap(
    "Cellcycle phase",
    "Cell-cycle phase",
    "umap_cellcycle_phase.png",
)
save_umap(
    "cluster",
    "Louvain clusters",
    "umap_cluster.png",
)
```

Finally, split the cells by developmental stage and color each panel by detailed cell type. This shows lineage composition across stages without adding a separate all-cell-type UMAP.

```python
from matplotlib.lines import Line2D

stage_order = ["E70", "E75", "E80", "E85", "E95", "EX05", "EX15"]
celltypes = sorted(adata.obs["celltype"].dropna().unique())
colors = list(plt.cm.tab20.colors) + list(plt.cm.tab20b.colors)
celltype_colors = dict(zip(celltypes, colors))

fig, axes = plt.subplots(
    1,
    len(stage_order),
    figsize=(2.2 * len(stage_order), 2.5),
    sharex=True,
    sharey=True,
)

for ax, stage in zip(axes, stage_order):
    stage_mask = adata.obs["Stage"].astype(str) == stage

    for celltype in celltypes:
        mask = stage_mask & (adata.obs["celltype"] == celltype)
        ax.scatter(
            adata.obsm["X_umap"][mask, 0],
            adata.obsm["X_umap"][mask, 1],
            s=5,
            color=celltype_colors[celltype],
            linewidth=0,
        )

    ax.set_title(stage)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_frame_on(False)

handles = [
    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="",
        markersize=5,
        color=celltype_colors[celltype],
        label=celltype.replace("_", " "),
    )
    for celltype in celltypes
]
fig.legend(
    handles=handles,
    loc="center left",
    bbox_to_anchor=(1.0, 0.5),
    frameon=False,
)
fig.tight_layout()
fig.savefig(
    output_dir / "umap_celltype_by_stage.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close(fig)
```

## Expected result

The four major populations should occupy distinct regions of the stripe-score UMAP. The same coordinates are shown by cell-cycle phase and Louvain cluster, while the stage panels show the detailed cell-type composition at each developmental stage.

![Stripe-score UMAP](images/umap_main_population.png)

![Cell types by developmental stage](images/stripe_score_umap/umap_celltype_by_stage.png)

The analysis produces:

```text
stripe_score_umap/
├── stripe_score_umap.h5ad
├── umap_main_population.png
├── umap_cellcycle_phase.png
├── umap_celltype_by_stage.png
└── umap_cluster.png
```
