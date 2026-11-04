# Example 0: Preparing HiRES data and detecting stripes

This tutorial prepares the public HiRES mouse embryo data, constructs cell-type pseudobulk contact maps, and detects stripes with scStripe. Its outputs are used directly in [[Example 1 - Identifying marker stripes]].

## Data source

The HiRES data were generated in:

> Liu Z, Chen Y, Xia Q, et al. [Linking genome structures to functions by simultaneous single-cell Hi-C and RNA-seq](https://doi.org/10.1126/science.adg3797). *Science*. 2023;380:1070-1076.

The public data are deposited in [NCBI GEO under accession GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917). The GEO record provides:

- `GSE223917_RAW.tar`: approximately 75 GB; contains per-cell PAIRS files and other raw files for embryo and brain cells.
- `GSE223917_HiRES_emb_metadata.xlsx`: metadata for the embryo cells.

Because the raw archive is very large, it is not duplicated in the scStripe repository. Download it directly from GEO. The cell-type stripe catalogs used below are not files supplied by the HiRES study: they are generated with scStripe from 21 cell-type pseudobulk contact maps.

## Prepare the inputs

### Download the HiRES data

The following commands download the raw archive and embryo metadata from GEO. The raw archive is approximately 75 GB, so check the available disk space before starting and use `--continue` to allow an interrupted download to resume.

```bash
wget --continue \
  "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE223917&format=file" \
  -O GSE223917_RAW.tar

wget --continue \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223917/suppl/GSE223917_HiRES_emb_metadata.xlsx" \
  -O GSE223917_HiRES_emb_metadata.xlsx
```

Extract the compressed PAIRS files while retaining the original archive:

```bash
mkdir -p gz
tar -xf GSE223917_RAW.tar \
  -C gz \
  --wildcards --no-anchored '*.pairs.gz'
```

Confirm that files were extracted before continuing:

```bash
find gz -type f -name '*.pairs.gz' | head
find gz -type f -name '*.pairs.gz' | wc -l
```

### 1. Per-cell contact pairs

Extract the embryo PAIRS files from `GSE223917_RAW.tar`, decompress them, remove any PAIRS header lines beginning with `#`, and save one text file per embryo cell in `txt/`.

For GEO filenames of the form `GSMxxxxxx_Cellname.pairs.gz`, the following script creates the uncompressed files used by `scstripe score-cells`:

```bash
mkdir -p txt

find gz -type f -name '*.pairs.gz' -print0 |
while IFS= read -r -d '' source_file; do
  filename=$(basename "${source_file}")
  cellname="${filename#*_}"
  cellname="${cellname%.pairs.gz}"

  gzip -cd "${source_file}" \
    | grep -v '^#' \
    > "txt/${cellname}.txt"
done
```

The filename, without `.txt`, must match a `Cellname` value in the metadata:

```text
txt/
├── GasaE751001.txt
├── GasaE751002.txt
└── ...
```

Each file must be tab-delimited and contain at least five columns in the following order. The prepared files do not require a header row.

```text
column 0                         column 1   column 2   column 3   column 4
read_id                          chr1       pos1       chr2       pos2
GasaE751001_read_0000001         chr1       3012478    chr1       4879153
GasaE751001_read_0000002         chr2       1628401    chr7       9182634
```

The example values above only illustrate the format. scStripe uses zero-based column indices. Since `read_id` is column 0, the coordinate arguments are:

```bash
--chr1-col 1 --pos1-col 2 --chr2-col 3 --pos2-col 4
```

Check a prepared file before continuing:

```bash
head -n 2 txt/GasaE751001.txt
find txt -type f -name '*.txt' | wc -l
```

### 2. Embryo metadata

Convert the GEO Excel file to a tab-delimited table:

```python
import pandas as pd

metadata = pd.read_excel("GSE223917_HiRES_emb_metadata.xlsx")
metadata.to_csv(
    "GSE223917_HiRES_emb_metadata.tsv",
    sep="\t",
    index=False,
)
```

The complete file contains additional quality-control and cell-cycle columns. The two fields required in this tutorial are `Cellname` and `Cell type`:

```text
Cellname       Cell type
GasaE751001    ExE ectoderm
GasaE751002    ExE ectoderm
```

There are 7,469 embryo cells plus one header row in the metadata file. Verify that its cell identifiers correspond to the files in `txt/`.

### 3. Cell-type pseudobulk contact maps

Keep the compressed PAIRS files extracted from the GEO archive in `gz/`. Their filenames contain both the GEO sample accession and the cell identifier:

```text
gz/
├── GSM6998595_GasaE751001.pairs.gz
├── GSM6998596_GasaE751002.pairs.gz
└── ...
```

First create one cell list per cell type directly from the metadata:

```python
from pathlib import Path
import pandas as pd

metadata = pd.read_csv(
    "GSE223917_HiRES_emb_metadata.tsv",
    sep="\t",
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

The resulting files contain one cell identifier per line:

```text
pseudobulk_cell_lists/
├── blood.txt
├── early mesenchyme.txt
├── ExE ectoderm.txt
└── ...
```

Next, combine the per-cell PAIRS files belonging to each cell type. PAIRS header lines beginning with `#` are copied only from the first cell; all contact records are retained.

```bash
#!/usr/bin/env bash
set -euo pipefail

celltypes=(
  "blood"
  "early mesenchyme"
  "early mesoderm"
  "early neurons"
  "endoderm"
  "epiblast and PS"
  "epithelial cells"
  "ExE ectoderm"
  "ExE endoderm"
  "ExE mesoderm"
  "intermediate mesoderm"
  "mitosis"
  "mix late mesenchyme"
  "myocytes"
  "neural ectoderm"
  "neural tube"
  "NMP"
  "notochord"
  "oligodendrocytes and progenitors"
  "radial glias"
  "schwann cell precursors"
)

PAIRS_DIR="gz"
LIST_DIR="pseudobulk_cell_lists"
OUTPUT_DIR="pseudobulk_pairs"
mkdir -p "${OUTPUT_DIR}"

for celltype in "${celltypes[@]}"; do
  cell_list="${LIST_DIR}/${celltype}.txt"
  output_file="${OUTPUT_DIR}/${celltype}.pairs.gz"
  tmpfile=$(mktemp)
  header_printed=false
  matched_cells=0

  while IFS=$'\t' read -r cellname _; do
    pairs_file=$(find "${PAIRS_DIR}" -type f \
      -name "*_${cellname}.pairs.gz" -print -quit)

    if [[ -n "${pairs_file}" && -f "${pairs_file}" ]]; then
      if [[ "${header_printed}" == false ]]; then
        gzip -cd "${pairs_file}" | grep '^#' >> "${tmpfile}" || true
        header_printed=true
      fi
      gzip -cd "${pairs_file}" | grep -v '^#' >> "${tmpfile}" || true
      matched_cells=$((matched_cells + 1))
    else
      echo "WARNING: no PAIRS file found for ${cellname}" >&2
    fi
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

This produces one compressed PAIRS file per cell type:

```text
pseudobulk_pairs/
├── blood.pairs.gz
├── early mesenchyme.pairs.gz
├── early mesoderm.pairs.gz
├── ExE ectoderm.pairs.gz
└── ...
```

Convert these cell-type PAIRS files into balanced 10 kb Cooler matrices:

`chrom.sizes.txt` is a two-column, tab-delimited file for the same mouse genome assembly used to generate the PAIRS files:

```text
chr1    195471971
chr2    182113224
chr3    160039680
...
```

```bash
#!/usr/bin/env bash
set -euo pipefail

celltypes=(
  "blood"
  "early mesenchyme"
  "early mesoderm"
  "early neurons"
  "endoderm"
  "epiblast and PS"
  "epithelial cells"
  "ExE ectoderm"
  "ExE endoderm"
  "ExE mesoderm"
  "intermediate mesoderm"
  "mitosis"
  "mix late mesenchyme"
  "myocytes"
  "neural ectoderm"
  "neural tube"
  "NMP"
  "notochord"
  "oligodendrocytes and progenitors"
  "radial glias"
  "schwann cell precursors"
)

INPUT_DIR="pseudobulk_pairs"
OUTPUT_DIR="pseudobulk_cool"
CHROM_SIZES="chrom.sizes.txt"
RESOLUTION=10000
mkdir -p "${OUTPUT_DIR}"

process_celltype() {
  celltype="$1"
  # Input filenames follow the labels in the metadata; output filenames use
  # underscores so that they match the stripe-detection script below.
  label="${celltype// /_}"
  input_file="${INPUT_DIR}/${celltype}.pairs.gz"
  output_file="${OUTPUT_DIR}/${label}_10kb.cool"

  if [[ ! -s "${input_file}" ]]; then
    echo "WARNING: missing ${input_file}; skipping" >&2
    return
  fi

  cooler cload pairs \
    -c1 2 -p1 3 -c2 4 -p2 5 \
    "${CHROM_SIZES}:${RESOLUTION}" \
    "${input_file}" \
    "${output_file}"

  cooler balance "${output_file}"
  echo "Completed: ${celltype}"
}

export -f process_celltype
export INPUT_DIR OUTPUT_DIR CHROM_SIZES RESOLUTION
parallel -j 5 process_celltype ::: "${celltypes[@]}"
```

The PAIRS column numbers supplied to `cooler cload pairs` are one-based: read ID is column 1, followed by `chr1`, `pos1`, `chr2`, and `pos2` in columns 2-5. This differs from the zero-based column arguments used by `scstripe score-cells`.

The command produces:

```text
pseudobulk_cool/
├── blood_10kb.cool
├── early_mesenchyme_10kb.cool
├── early_mesoderm_10kb.cool
├── ExE_ectoderm_10kb.cool
└── ...
```

Each output is a standard Cooler contact matrix with 10 kb bins and a balancing-weight column named `weight`. Check one file with:

```bash
cooler info pseudobulk_cool/blood_10kb.cool
```

### 4. Detect stripes in each cell type

The following script runs scStripe on chromosomes 1-19 of every pseudobulk contact map. It then combines the chromosome-level results and calculates stripiness and its associated p-value.

```bash
#!/usr/bin/env bash
set -euo pipefail

# Prevent each parallel job from starting additional BLAS threads.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

celltypes=(
  blood
  early_mesenchyme early_mesoderm early_neurons endoderm
  epiblast_and_PS epithelial_cells
  ExE_ectoderm ExE_endoderm ExE_mesoderm
  intermediate_mesoderm mitosis mix_late_mesenchyme myocytes
  neural_ectoderm neural_tube NMP notochord
  oligodendrocytes_and_progenitors radial_glias
  schwann_cell_precursors
)

COOL_DIR="pseudobulk_cool"
OUTPUT_ROOT="stripe_catalogs"
RESOLUTION=10000
SPLIT_LENGTH=200
STEP_SIZE=50
MAX_WIDTH=8
MIN_LENGTH=20
N_CHROM_JOBS=10

for celltype in "${celltypes[@]}"; do
  input_cool="${COOL_DIR}/${celltype}_10kb.cool"
  output_dir="${OUTPUT_ROOT}/${celltype}_scStripe_results/resolution_${RESOLUTION}"
  mkdir -p "${output_dir}"

  if [[ ! -s "${input_cool}" ]]; then
    echo "ERROR: missing ${input_cool}" >&2
    exit 1
  fi

  # Detect stripes independently on autosomes, using ten parallel jobs.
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

The generated stripe catalogs have the following layout:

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

Each row describes one stripe. The first nine columns are produced by `scstripe postprocess`; `pvalue` and `Stripiness` are added by `scstripe add-stripiness`:

```text
chr    pos1     pos2     chr2   pos3     pos4     length   width   split_mat_id   pvalue   Stripiness
chr1   4930001  5010000  chr1   4400001  5010000  610000   80000   9              0.002    1.84
```

The example row illustrates the file structure; the generated catalogs contain the actual coordinates and statistics.

After preparation, the tutorial directory should contain:

```text
hires_embryo_example/
├── gz/
├── txt/
├── GSE223917_HiRES_emb_metadata.tsv
├── chrom.sizes.txt
├── pseudobulk_cell_lists/
├── pseudobulk_pairs/
├── pseudobulk_cool/
└── stripe_catalogs/
```


The main outputs used in the next tutorial are the per-cell contact files in `txt/`, the embryo metadata table, and the 21 files named `processed_results_add_stripiness_pvalue.tsv` under `stripe_catalogs/`.

Continue to [[Example 1 - Identifying marker stripes]].
