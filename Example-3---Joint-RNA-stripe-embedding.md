# Joint RNA and stripe-score embedding

This tutorial compares an RNA-only embedding with a joint RNA–stripe embedding.

## Input

Three tab-separated files are required:

- `gene_expression_matrix.tsv`: genes × cells.
- `stripe_score_matrix.tsv`: stripes × cells.
- `cell_metadata.tsv`: cell annotations containing `Cellname` and `Cell type`.

Cell identifiers must match across the three files.

## Analysis

```python
import numpy as np
import pandas as pd
import scanpy as sc

MIN_FEATURES = 2500
MIN_CELLS = 300
N_TOP_FEATURES = 5000
TOTAL_DIM = 35
GENE_DIM = 20
STRIPE_DIM = 15

genes = pd.read_csv("gene_expression_matrix.tsv", sep="\t", index_col=0)
stripes = pd.read_csv("stripe_score_matrix.tsv", sep="\t", index_col=0)
metadata = pd.read_csv("cell_metadata.tsv", sep="\t")

metadata["Cellname"] = metadata["Cellname"].astype(str)
metadata["celltype"] = (
    metadata["Cell type"].astype(str).str.replace(" ", "_")
)
metadata = metadata.set_index("Cellname")

target_celltypes = {
    "early_mesenchyme", "early_mesoderm", "intermediate_mesoderm",
    "mix_late_mesenchyme", "myocytes", "neural_ectoderm",
    "neural_tube", "early_neurons", "radial_glias",
    "oligodendrocytes_and_progenitors", "notochord", "NMP",
    "epithelial_cells", "epiblast_and_PS", "mitosis",
    "ExE_mesoderm", "endoderm", "schwann_cell_precursors",
    "ExE_endoderm", "ExE_ectoderm", "blood",
}
metadata = metadata[metadata["celltype"].isin(target_celltypes)]

common_cells = genes.columns.intersection(stripes.columns).intersection(
    metadata.index
)
genes = genes.loc[:, common_cells].astype(float)
stripes = stripes.loc[:, common_cells].astype(float)
metadata = metadata.loc[common_cells]

# A stripe score of 1 is treated as missing signal.
stripes = stripes.mask(stripes.eq(1), 0.0)


def preprocess(matrix):
    adata = sc.AnnData(matrix.T)
    adata.var_names = matrix.index.astype(str)

    sc.pp.filter_cells(adata, min_genes=MIN_FEATURES)
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=min(N_TOP_FEATURES, adata.n_vars),
        flavor="seurat",
    )
    adata = adata[:, adata.var["highly_variable"]].copy()

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(
        adata,
        n_comps=min(128, adata.n_obs - 1, adata.n_vars),
        svd_solver="arpack",
        random_state=0,
    )
    return adata


gene_adata = preprocess(genes)
stripe_adata = preprocess(stripes)

shared_cells = gene_adata.obs_names.intersection(stripe_adata.obs_names)
gene_pca = gene_adata[shared_cells].obsm["X_pca"]
stripe_pca = stripe_adata[shared_cells].obsm["X_pca"]

# RNA only: 35 RNA PCs
rna_embedding = gene_adata.obsm["X_pca"][:, :TOTAL_DIM]

# Joint: 20 RNA PCs and 15 stripe PCs
joint_embedding = np.concatenate(
    [stripe_pca[:, :STRIPE_DIM], gene_pca[:, :GENE_DIM]],
    axis=1,
)


def run_umap(embedding, cells):
    adata = sc.AnnData(embedding)
    adata.obs_names = cells
    adata.obs["celltype"] = metadata.loc[cells, "celltype"]

    sc.pp.neighbors(adata, n_neighbors=35, use_rep="X")
    sc.tl.louvain(
        adata, resolution=1.5, random_state=0, key_added="cluster"
    )
    sc.tl.umap(adata, min_dist=0.01, spread=5, random_state=0)
    return adata


rna_result = run_umap(rna_embedding, gene_adata.obs_names)
joint_result = run_umap(joint_embedding, shared_cells)

sc.pl.umap(rna_result, color="celltype", title="RNA only")
sc.pl.umap(joint_result, color="celltype", title="RNA + stripe")
```

## Output

The analysis compares two 35-dimensional representations:

- RNA only: 35 RNA principal components.
- RNA + stripe: 20 RNA principal components and 15 stripe principal components.

Both representations use 35 nearest neighbors, Louvain resolution 1.5, and the same UMAP parameters.