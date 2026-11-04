# Example 1: Identifying marker stripes

This tutorial scores the 21 cell-type stripe catalogs generated in [[Example 0 - Preparing HiRES data and detecting stripes]] across all HiRES embryo cells, identifies marker stripes, and draws a marker-stripe heatmap.

Complete Example 0 first. This tutorial requires:

```text
hires_embryo_example/
├── txt/                                  # one contact-pair file per cell
├── GSE223917_HiRES_emb_metadata.tsv      # embryo cells
└── stripe_catalogs/                      # cell-type stripe catalogs
```

Run the following commands from `hires_embryo_example/`.

## 1. Score every stripe catalog in all cells

Score each cell-type catalog across all cells:

```bash
#!/usr/bin/env bash
set -euo pipefail

PAIRS_DIR="txt"
METADATA_FILE="GSE223917_HiRES_emb_metadata.tsv"
STRIPE_DIR="stripe_catalogs"
OUTPUT_DIR="stripe_scores"
N_JOBS=8

mkdir -p "${OUTPUT_DIR}"

for stripe_file in \
  "${STRIPE_DIR}"/*_scStripe_results/resolution_10000/processed_results_add_stripiness_pvalue.tsv
do
  catalog_dir=$(basename "$(dirname "$(dirname "${stripe_file}")")")
  celltype="${catalog_dir%_scStripe_results}"
  echo "Scoring the ${celltype} stripe catalog"

  scstripe score-cells \
    --q1 0 \
    --q2 0.50 \
    --n-jobs "${N_JOBS}" \
    --celltype ALL \
    --pairs-dir "${PAIRS_DIR}" \
    --meta-file "${METADATA_FILE}" \
    --stripe-file "${stripe_file}" \
    --output-dir "${OUTPUT_DIR}" \
    --chr1-col 1 --pos1-col 2 --chr2-col 3 --pos2-col 4

  source_file="${OUTPUT_DIR}/stripe_score_ALL.tsv"
  output_file="${OUTPUT_DIR}/stripe_score_${celltype}.tsv"

  if [[ ! -s "${source_file}" ]]; then
    echo "ERROR: expected output was not created for ${celltype}" >&2
    exit 1
  fi
  mv "${source_file}" "${output_file}"
done
```

Here, `--celltype ALL` scores every catalog in all cells. Adjust `N_JOBS` to the available CPU resources.

## 2. Identify marker stripes

### Merge the stripe-score tables

First combine the score tables and assign a unique ID to every stripe. Rows are stripes, while columns matching metadata cell IDs contain the per-cell scores.

```python
from pathlib import Path
import pandas as pd

score_dir = Path("stripe_scores")
score_files = sorted(score_dir.glob("stripe_score_*.tsv"))
if not score_files:
    raise FileNotFoundError("No stripe score files were found")

score_table = pd.concat(
    [pd.read_csv(path, sep="\t") for path in score_files],
    ignore_index=True,
)
score_table.insert(
    0,
    "stripe_id",
    [f"stripe-{i + 1}" for i in range(len(score_table))],
)
score_table.to_csv(
    score_dir / "all_stripe_scores.tsv",
    sep="\t",
    index=False,
)
```

### Match cells and binarize stripe scores

Next, match score columns to the metadata. For each stripe, scores above its median across all cells are set to 1 and the remaining scores to 0. Stripes positive in 5% or fewer, or 95% or more, of cells are removed. 

```python
import scanpy as sc

output_dir = Path("marker_stripe_results")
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
metadata.index = metadata.index.astype(str)
metadata["celltype"] = (
    metadata["Cell type"]
    .astype("string")
    .str.replace(" ", "_", regex=False)
)

# Identify score columns by matching their names to metadata cell IDs.
score_table.columns = score_table.columns.astype(str)
common_cells = [c for c in score_table.columns if c in metadata.index]
if not common_cells:
    raise ValueError("No cell IDs are shared by the score table and metadata")

stripe_scores = score_table.loc[:, common_cells].apply(
    pd.to_numeric,
    errors="raise",
)
metadata = metadata.loc[common_cells].copy()

# Binarize each stripe by its median across all cells.
binary_scores = stripe_scores.gt(
    stripe_scores.median(axis=1),
    axis=0,
).astype("float32")

# Retain stripes detected in 5%-95% of cells.
fraction_positive = binary_scores.mean(axis=1)
binary_scores = binary_scores.loc[
    (fraction_positive > 0.05) & (fraction_positive < 0.95)
]
if binary_scores.empty:
    raise ValueError("No stripes passed the 5%-95% prevalence filter")

# Cells are observations and stripes are variables.
adata = sc.AnnData(X=binary_scores.T, obs=metadata)
adata.obs["celltype"] = adata.obs["celltype"].astype("category")
adata = adata[~adata.obs["celltype"].isna()].copy()
adata.obs["celltype"] = adata.obs["celltype"].cat.remove_unused_categories()
```

### Test marker stripes

Use a t-test to compare each cell type with the remaining cells directly on the binary matrix. Significant stripes require an adjusted *P* value below 0.05 and a positive log fold change; up to ten stripes per cell type are selected for the heatmap.

```python
sc.tl.rank_genes_groups(
    adata,
    groupby="celltype",
    method="t-test",
    only_positive=True,
    use_raw=False,
)

markers = sc.get.rank_genes_groups_df(adata, group=None)
markers = markers.loc[
    (markers["pvals_adj"] < 0.05)
    & (markers["logfoldchanges"] > 0)
].rename(columns={"names": "stripe_id", "group": "celltype"})
markers.to_csv(
    output_dir / "marker_stripes.tsv",
    sep="\t",
    index=False,
)

# Select up to ten marker stripes per cell type.
top10 = (
    markers.sort_values(["celltype", "pvals_adj"])
    .groupby("celltype", observed=True)
    .head(10)
)
top10.to_csv(
    output_dir / "top10_marker_stripes.tsv",
    sep="\t",
    index=False,
)

top_stripes = top10["stripe_id"].drop_duplicates().tolist()
if not top_stripes:
    raise ValueError("No significant marker stripes were found")
```

### Plot the heatmap

Normalization and log transformation are used only for visualization. Normalize the complete binary stripe matrix, apply `log1p`, then subset and scale the selected marker stripes before drawing the heatmap.

```python
import matplotlib.pyplot as plt

plot_data = adata.copy()
sc.pp.normalize_total(plot_data, target_sum=1e4)
sc.pp.log1p(plot_data)
plot_data = plot_data[:, top_stripes].copy()
sc.pp.scale(plot_data, zero_center=True, max_value=5)

sc.pl.heatmap(
    plot_data,
    var_names=top_stripes,
    groupby="celltype",
    use_raw=False,
    swap_axes=True,
    dendrogram=False,
    cmap="YlGnBu",
    vmin=-3,
    vmax=3,
    figsize=(12, 4),
    show=False,
)
plt.savefig(
    output_dir / "marker_stripe_heatmap.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close()
```

## Expected result

The heatmap displays cell types as columns and their top marker stripes as rows. 

![scStripe workflow](https://github.com/LiLing228/scStripe/blob/main/image/marker_stripe_heatmap.png?raw=true)

```text
marker_stripe_results/
├── marker_stripes.tsv
├── top10_marker_stripes.tsv
└── marker_stripe_heatmap.png
```

`marker_stripes.tsv` contains all significant results; `top10_marker_stripes.tsv` contains the stripes displayed in the heatmap.
