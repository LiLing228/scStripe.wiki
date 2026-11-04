# Example 0: Preparing HiRES data and detecting stripes

This tutorial prepares the public HiRES mouse embryo data, builds cell-type pseudobulk contact maps, and detects stripes with scStripe. The outputs are used in [[Example 1 - Identifying marker stripes]].

## Data source

The data are from:

> Liu Z, Chen Y, Xia Q, et al. [Linking genome structures to functions by simultaneous single-cell Hi-C and RNA-seq](https://doi.org/10.1126/science.adg3797). *Science*. 2023;380:1070-1076.

Download `GSE223917_RAW.tar` and `GSE223917_HiRES_emb_metadata.xlsx` from [GEO: GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917).

## 1. Prepare the single-cell inputs

Convert the metadata and create one cell list per cell type:

```python
from pathlib import Path
import pandas as pd

metadata = pd.read_excel("GSE223917_HiRES_emb_metadata.xlsx")
metadata.to_csv(
    "GSE223917_HiRES_emb_metadata.tsv",
    sep="\t",
    index=False,
)

list_dir = Path("pseudobulk_cell_lists")
list_dir.mkdir(exist_ok=True)

for celltype, group in metadata.groupby("Cell type", sort=False):
    group[["Cellname"]].to_csv(
        list_dir / f"{celltype}.txt",
        sep="\t",
        index=False,
        header=False,
    )
```

The workflow uses the `Cellname` and `Cell type` columns and produces:

```text
Cellname       Cell type
GasaE751001    ExE ectoderm

pseudobulk_cell_lists/
├── blood.txt
├── early mesenchyme.txt
├── ExE ectoderm.txt
└── ...
```

Extract the PAIRS files:

```bash
mkdir -p gz
tar -xf GSE223917_RAW.tar \
  -C gz \
  --wildcards --no-anchored '*.pairs.gz'

mkdir -p txt
cat pseudobulk_cell_lists/*.txt | sort -u > embryo_cell_ids.txt

while read -r cellname; do
  source_file=$(find gz -type f \
    -name "*_${cellname}.pairs.gz" -print -quit)

  if [[ -z "${source_file}" ]]; then
    echo "WARNING: no PAIRS file found for ${cellname}" >&2
    continue
  fi

  gzip -cd "${source_file}" \
    | grep -v '^#' \
    > "txt/${cellname}.txt"
done < embryo_cell_ids.txt
```

Each output contains at least five tab-delimited columns in this order:

```text
column 0   column 1   column 2   column 3   column 4
read_id    chr1       pos1       chr2       pos2
...        chr1       3012478    chr1       4879153
...        chr2       1628401    chr7       9182634
```


## 2. Build cell-type pseudobulk contact maps

Combine all per-cell PAIRS files belonging to each cell type.

```bash
#!/usr/bin/env bash
set -euo pipefail

PAIRS_DIR="gz"
LIST_DIR="pseudobulk_cell_lists"
OUTPUT_DIR="pseudobulk_pairs"
mkdir -p "${OUTPUT_DIR}"

for cell_list in "${LIST_DIR}"/*.txt; do
  celltype=$(basename "${cell_list}" .txt)
  output_file="${OUTPUT_DIR}/${celltype}.pairs.gz"
  tmpfile=$(mktemp)
  header_printed=false
  matched_cells=0

  while read -r cellname; do
    pairs_file=$(find "${PAIRS_DIR}" -type f \
      -name "*_${cellname}.pairs.gz" -print -quit)

    if [[ -z "${pairs_file}" ]]; then
      echo "WARNING: no PAIRS file found for ${cellname}" >&2
      continue
    fi

    if [[ "${header_printed}" == false ]]; then
      gzip -cd "${pairs_file}" | grep '^#' >> "${tmpfile}" || true
      header_printed=true
    fi

    gzip -cd "${pairs_file}" | grep -v '^#' >> "${tmpfile}" || true
    matched_cells=$((matched_cells + 1))
  done < "${cell_list}"

  if (( matched_cells == 0 )); then
    rm -f "${tmpfile}"
    echo "ERROR: no cells were found for ${celltype}" >&2
    exit 1
  fi

  gzip -c "${tmpfile}" > "${output_file}"
  rm -f "${tmpfile}"
  echo "Completed ${celltype}: ${matched_cells} cells"
done
```

This produces:

```text
pseudobulk_pairs/
├── blood.pairs.gz
├── early mesenchyme.pairs.gz
├── ExE ectoderm.pairs.gz
└── ...
```

Convert the pseudobulk PAIRS files into balanced 10 kb Cooler matrices:

```bash
#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="pseudobulk_pairs"
OUTPUT_DIR="pseudobulk_cool"
CHROM_SIZES="chrom.sizes.txt"
RESOLUTION=10000
mkdir -p "${OUTPUT_DIR}"

if [[ ! -s "${CHROM_SIZES}" ]]; then
  wget \
    https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes \
    -O "${CHROM_SIZES}"
fi

build_cool() {
  input_file="$1"
  filename=$(basename "${input_file}" .pairs.gz)
  label="${filename// /_}"
  output_file="${OUTPUT_DIR}/${label}_10kb.cool"

  cooler cload pairs \
    -c1 2 -p1 3 -c2 4 -p2 5 \
    "${CHROM_SIZES}:${RESOLUTION}" \
    "${input_file}" \
    "${output_file}"

  cooler balance "${output_file}"
  echo "Completed ${label}"
}

export -f build_cool
export OUTPUT_DIR CHROM_SIZES RESOLUTION
parallel -j 5 build_cool ::: "${INPUT_DIR}"/*.pairs.gz
```

The column numbers supplied to `cooler cload pairs` are one-based, unlike the zero-based indices used by scStripe.

Example output:

```text
pseudobulk_cool/
├── blood_10kb.cool
├── early_mesenchyme_10kb.cool
├── ExE_ectoderm_10kb.cool
└── ...
```

## 3. Detect stripes

Run scStripe on chromosomes 1-19 of every pseudobulk contact map:

```bash
#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

COOL_DIR="pseudobulk_cool"
OUTPUT_ROOT="stripe_catalogs"
RESOLUTION=10000
SPLIT_LENGTH=200
STEP_SIZE=50
MAX_WIDTH=8
MIN_LENGTH=20
N_CHROM_JOBS=10

for input_cool in "${COOL_DIR}"/*_10kb.cool; do
  filename=$(basename "${input_cool}" _10kb.cool)
  output_dir="${OUTPUT_ROOT}/${filename}_scStripe_results/resolution_${RESOLUTION}"
  mkdir -p "${output_dir}"

  for chromosome in {1..19}; do
    printf '%s\n' "scstripe detect \
      --input '${input_cool}' \
      --chrom 'chr${chromosome}' \
      --norm weight \
      --output '${output_dir}' \
      --split-length '${SPLIT_LENGTH}' \
      --step-size '${STEP_SIZE}' \
      --max-width '${MAX_WIDTH}' \
      --min-length '${MIN_LENGTH}'"
  done | xargs -P "${N_CHROM_JOBS}" -I CMD bash -c "CMD"

  scstripe postprocess \
    --results-dir "${output_dir}" \
    --resolution "${RESOLUTION}" \
    --split-length "${SPLIT_LENGTH}" \
    --step-size "${STEP_SIZE}"

  scstripe add-stripiness \
    --cool "${input_cool}" \
    --stripe-file "${output_dir}/processed_results.tsv" \
    --output "${output_dir}/processed_results_add_stripiness_pvalue.tsv" \
    --cool-norm weight
done
```

The final stripe catalogs are:

```text
stripe_catalogs/
├── blood_scStripe_results/
│   └── resolution_10000/
│       └── processed_results_add_stripiness_pvalue.tsv
├── ExE_ectoderm_scStripe_results/
│   └── resolution_10000/
│       └── processed_results_add_stripiness_pvalue.tsv
└── ...
```

Each row represents one stripe:

```text
chr    pos1     pos2     chr2   pos3     pos4     length   width   split_mat_id   pvalue   Stripiness
chr1   4930001  5010000  chr1   4400001  5010000  610000   80000   9              0.002    1.84
```

The files in `txt/`, the metadata table, and the stripe catalogs are the inputs for [[Example 1 - Identifying marker stripes]].
