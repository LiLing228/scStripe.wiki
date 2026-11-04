# Example 1: Identifying marker stripes

This tutorial scores cell-type-specific stripe catalogs in all cells and identifies stripes with higher scores in each cell type. The example uses 21 cell types from the HiRES mouse embryo dataset.

## Download the example data

Replace the following placeholders with the public links for the example dataset.

```bash
wget "PAIRS_ARCHIVE_URL" -O embryo_pairs.tar.gz
wget "METADATA_URL" -O cell_metadata.tsv
wget "STRIPE_CATALOGS_ARCHIVE_URL" -O stripe_catalogs.tar.gz

tar -xzf embryo_pairs.tar.gz
tar -xzf stripe_catalogs.tar.gz
```

The working directory should contain:

```text
example1_marker_stripes/
├── embryo_pairs/
│   ├── cell_001.tsv
│   └── ...
├── cell_metadata.tsv
└── stripe_catalogs/
    ├── blood.tsv
    ├── ExE_ectoderm.tsv
    └── ...
```

Each contact file contains one contact per row:

```text
read_id    chr1    pos1    chr2    pos2
read_001   chr1    120000  chr1    340000
read_002   chr1    150000  chr1    360000
```

Column numbers passed to scStripe use zero-based indexing. Because `read_id` is column 0, the coordinate columns are `1, 2, 3, 4`. Cell identifiers in the metadata must match the per-cell contact files.

## Score every stripe catalog in all cells

Each stripe catalog was detected from one cell type. We set `--celltype ALL` so that every catalog is scored across all cells, allowing stripe scores to be compared among cell types.

Save this as `score_all_catalogs.sh`:

```bash
#!/usr/bin/env bash
set -euo pipefail

celltypes=(
  blood
  ExE_ectoderm early_mesenchyme early_mesoderm early_neurons endoderm
  epiblast_and_PS epithelial_cells ExE_endoderm ExE_mesoderm
  intermediate_mesoderm mitosis mix_late_mesenchyme myocytes
  neural_ectoderm neural_tube NMP notochord
  oligodendrocytes_and_progenitors radial_glias schwann_cell_precursors
)

PAIRS_DIR="embryo_pairs"
METADATA_FILE="cell_metadata.tsv"
STRIPE_DIR="stripe_catalogs"
OUTPUT_DIR="stripe_scores"
N_JOBS=8

mkdir -p "${OUTPUT_DIR}"

for celltype in "${celltypes[@]}"; do
  echo "Scoring the ${celltype} stripe catalog"

  scstripe score-cells \
    --q1 0 \
    --q2 0.50 \
    --n-jobs "${N_JOBS}" \
    --celltype ALL \
    --pairs-dir "${PAIRS_DIR}" \
    --meta-file "${METADATA_FILE}" \
    --stripe-file "${STRIPE_DIR}/${celltype}.tsv" \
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

Run it with:

```bash
bash score_all_catalogs.sh
```

Here, `--q1 0 --q2 0.50` scores the first half of each stripe body. Adjust `N_JOBS` to the available CPU resources.

## Merge the score files

```python
from pathlib import Path
import pandas as pd

score_dir = Path("stripe_scores")
score_files = sorted(score_dir.glob("stripe_score_*.tsv"))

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
print(f"Merged {len(score_files)} files and {len(score_table)} stripes")
```

## Identify marker stripes

For each stripe, scores are converted to 1 when they are above that stripe's median across all cells and to 0 otherwise. Stripes present in no more than 5% or at least 95% of cells are removed. Marker stripes are then tested between each cell type and the remaining cells using Scanpy's t-test.

Median binarization follows the analysis code used for this example; it is a downstream analysis choice and is not part of `scstripe score-cells`.

```python
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

output_dir = Path("marker_stripe_results")
output_dir.mkdir(exist_ok=True)

score_table = pd.read_csv(
    "stripe_scores/all_stripe_scores.tsv",
    sep="\t",
    index_col="stripe_id",
)
metadata = pd.read_csv("cell_metadata.tsv", sep="\t")

# Change these names if your metadata uses different headers.
CELL_ID_COLUMN = "Cellname"
CELL_TYPE_COLUMN = "Cell type"

metadata = metadata.set_index(CELL_ID_COLUMN)
metadata.index = metadata.index.astype(str)
metadata["celltype"] = (
    metadata[CELL_TYPE_COLUMN]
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

# Test markers on the binary matrix; transform a copy for visualization.
adata.raw = adata.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.tl.rank_genes_groups(
    adata,
    groupby="celltype",
    method="t-test",
    only_positive=True,
    use_raw=True,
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

# Plot one reproducible heatmap.
plot_data = adata[:, top_stripes].copy()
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

The heatmap displays cell types as columns and their top marker stripes as rows. A successful analysis should show localized blocks of higher scaled stripe scores rather than uniformly high or low rows.

![Marker-stripe heatmap](images/marker_stripes/marker_stripe_heatmap.png)

Add the `marker_stripe_heatmap.png` generated from the downloadable example data to `images/marker_stripes/` in the Wiki repository.

```text
marker_stripe_results/
├── marker_stripes.tsv
├── top10_marker_stripes.tsv
└── marker_stripe_heatmap.png
```

`marker_stripes.tsv` contains all significant results; `top10_marker_stripes.tsv` contains the stripes displayed in the heatmap.

