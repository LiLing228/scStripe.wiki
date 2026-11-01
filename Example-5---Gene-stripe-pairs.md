# Gene-stripe pairs

This tutorial identifies cell-type-specific associations between per-cell stripe scores and matched gene expression.

## Input

- A 10x scRNA-seq matrix: `matrix.mtx`, `genes.tsv`, and `barcodes.tsv`.
- Cell metadata containing `Cellname` and `Cell type`.
- Gene coordinates containing gene name, chromosome, strand, start, and end.
- One `stripe_score_<celltype>.tsv` file per cell type.


## RNA preprocessing

Genes detected in fewer than 10% of all annotated cells are removed. RNA counts are normalized to 10,000 counts per cell and log-transformed before the data are divided by cell type.

```python
sc.pp.filter_genes(adata, min_cells=int(0.1 * adata.n_obs))
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
```

## Identify proximal gene-stripe combinations

A gene is proximal when its TSS lies within the directional span of a stripe and within 50 kb of its anchor.

```python
def proximal_interval(pos1, pos2, pos3, pos4, window=50_000):
    if pos1 == pos3:
        return pos1, pos2 + window
    if pos2 == pos4:
        return max(0, pos1 - window), pos2
    return max(0, pos1 - window), pos2 + window

start, end = proximal_interval(pos1, pos2, pos3, pos4)
is_proximal = stripe_chr == gene_chr and start <= gene_tss <= end
```

## Define gene-stripe pairs

For each proximal combination within one cell type, cells are ordered by stripe score. The top group contains cells with stripe score >= 2, with a minimum of 10 cells and a maximum of 30% of that cell type. The bottom group contains the same number of cells with the lowest scores.

```python
import numpy as np

def split_cells(stripe_scores, threshold=2.0):
    scores = np.asarray(stripe_scores, dtype=float)
    order = np.argsort(-scores)

    n_top = int(np.sum(scores[order] >= threshold))
    if n_top < 10:
        return None, None

    n_top = min(n_top, max(10, int(np.floor(0.30 * len(scores)))))
    if 2 * n_top > len(scores):
        return None, None

    return order[:n_top], order[-n_top:]


def expression_fold_change(log_expression, top, bottom, eps=1e-8):
    expression = np.expm1(np.asarray(log_expression, dtype=float))
    mean_top = expression[top].mean()
    mean_bottom = expression[bottom].mean()
    return (mean_top + eps) / (mean_bottom + eps)
```

Calculate the expression fold change for every candidate, rank candidates within each cell type, and retain the top 25% as gene-stripe pairs. The bottom 25% can be used as the background for motif enrichment.

```python
q25 = pairs["fold_change"].quantile(0.25)
q75 = pairs["fold_change"].quantile(0.75)

gene_stripe_pairs = pairs[pairs["fold_change"] >= q75]
background_pairs = pairs[pairs["fold_change"] <= q25]
```

The analysis can be repeated with stripe-score thresholds of 1.5 and 2.5 to evaluate robustness.

## Output

```text
ALL_valid_pairs.<celltype>.tsv
gene_stripe_pairs.TOP25.<celltype>.tsv
background_pairs.BOTTOM25.<celltype>.tsv
```

Each result records the gene, stripe coordinates, group sizes, mean expression in the top and bottom groups, and expression fold change.

## Motif enrichment

Use the top 25% pairs as foreground and the bottom 25% as background. Analyze stripe anchors and distal regions separately. The distal region is the 20 kb interval extending inward from the distal end along the stripe axis.

Before running HOMER:

- divide anchor and distal regions into 200 bp bins;
- remove duplicate intervals;
- remove intervals shared between foreground and background.

```bash
findMotifsGenome.pl foreground.bed mm10 homer_output \
  -bg background.bed \
  -size given \
  -mask \
  -len 8,10,12
```
