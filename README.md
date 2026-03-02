# SeuratUnchull

**SeuratUnchull** is an R package that brings smooth non-convex group contours
to [Seurat](https://satijalab.org/seurat/) UMAP plots by providing a thin,
convenient wrapper around the
[ggunchull](https://github.com/sajuukLyu/ggunchull) package by
[@sajuukLyu](https://github.com/sajuukLyu).

---

## Motivation

[ggunchull](https://github.com/sajuukLyu/ggunchull) provides `stat_unchull`,
a ggplot2 extension that draws smooth, **non-convex** hulls around arbitrary
groups of points. It works by:

1. Partitioning the space around each group into angular sectors
2. Estimating the hull edge per sector (at a configurable quantile)
3. Extending and simplifying the boundary
4. Smoothing it with iterative convolution

This produces visually clean, biologically interpretable cluster boundaries
that adapt to non-convex shapes — ideal for single-cell UMAP plots.

`SeuratUnchull` removes the need to manually extract embeddings and metadata
from a Seurat object every time you want this effect. Pass your Seurat object
directly, optionally supply a lineage map, and get a publication-ready ggplot
back.

---

## Installation

### 1. Install ggunchull (dependency)

```r
devtools::install_github("sajuukLyu/ggunchull", type = "source")
```

### 2. Install SeuratUnchull

```r
devtools::install_github("Landau1994/SeuratUnchull")
```

### 3. Optional: install ggnewscale

Required only when using `plot_umap_dual()` with `show_border = TRUE`
(independent colour scales for lineage border and cell-type points):

```r
install.packages("ggnewscale")
```

### All-in-one

```r
# Install all dependencies at once
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("sajuukLyu/ggunchull", type = "source")
devtools::install_github("Landau1994/SeuratUnchull")
install.packages("ggnewscale")  # optional, for show_border = TRUE
```

---

## Functions

### `plot_umap_unchull()` — single-level contours

Draws `stat_unchull` contours coloured by **one** meta.data variable.

```r
plot_umap_unchull(
  seurat_obj,
  reduction  = "umap",
  group_by   = "seurat_clusters",
  delta_r    = 0.03,   # hull expansion (fraction of x-axis range)
  th_r       = 0.03,   # simplification threshold
  n          = 5,      # smoothing iterations
  point_size = 0.3,
  alpha      = 0.3,    # contour fill transparency
  colors     = NULL,   # named colour vector, NULL = ggplot2 defaults
  title      = NULL
)
```

### `plot_umap_dual()` — lineage + cell-type dual annotation

Draws lineage-level hulls (border and/or fill) as background, with points
coloured by cell type. The two layers use independent colour scales via
`ggnewscale`.

```r
plot_umap_dual(
  seurat_obj,
  reduction        = "umap",
  celltype_col     = "celltype",
  lineage_col      = NULL,        # use pre-computed column, or supply lineage_map
  lineage_map      = NULL,        # named vector: cell type -> lineage
  lineage_delta_r  = 0.07,
  th_r             = 0.03,
  n                = 5,
  point_size       = 1,
  border_alpha     = 0.9,
  fill_alpha       = 0.15,
  show_border      = TRUE,        # draw lineage hull border (needs ggnewscale)
  show_fill        = FALSE,       # fill lineage hull
  celltype_colors  = NULL,
  lineage_colors   = NULL,
  show_contour_key = TRUE,        # show/hide lineage entry in legend
  title            = NULL
)
```

---

## Usage

### Single-level contours (`plot_umap_unchull`)

```r
library(SeuratUnchull)
library(SeuratData)

data(pbmc3k.final)
seu <- Seurat::UpdateSeuratObject(pbmc3k.final)
seu$celltype <- seu$seurat_annotations

# Contours coloured by cell type
p <- plot_umap_unchull(seu, group_by = "celltype",
                       title = "PBMC 3k — cell type")
print(p)

# Contours coloured by cluster (default group_by)
p <- plot_umap_unchull(seu)

# Custom hull parameters
p <- plot_umap_unchull(
  seu,
  group_by   = "celltype",
  delta_r    = 0.05,   # looser contour expansion
  th_r       = 0.02,
  n          = 8,      # smoother contours
  point_size = 0.5,
  alpha      = 0.2,
  title      = "Cell Type UMAP"
)
ggsave("umap_unchull.pdf", p, width = 7, height = 6)
```

### Lineage-level contours

Collapse related cell types into broader lineages and draw one hull per lineage:

```r
lineage_map <- c(
  "Naive CD4 T"  = "T cell",
  "Memory CD4 T" = "T cell",
  "CD8 T"        = "T cell",
  "CD14+ Mono"   = "Monocyte",
  "FCGR3A+ Mono" = "Monocyte",
  "B"            = "B cell",
  "NK"           = "NK cell",
  "DC"           = "DC",
  "Platelet"     = "Platelet"
)

seu$lineage <- plyr::mapvalues(
  seu$celltype,
  from = names(lineage_map),
  to   = unname(lineage_map)
)
seu$lineage <- factor(seu$lineage,
                      levels = c("T cell", "Monocyte", "B cell",
                                 "NK cell", "DC", "Platelet"))

p <- plot_umap_unchull(seu, group_by = "lineage",
                       title = "PBMC 3k — lineage")
print(p)
```

### Dual annotation — lineage contour + cell-type points (`plot_umap_dual`)

Overlay lineage hulls behind cell-type-coloured points in a single plot:

```r
# Border only (default) — requires ggnewscale
p <- plot_umap_dual(
  seu,
  celltype_col     = "celltype",
  lineage_col      = "lineage",
  show_contour_key = FALSE,
  title            = "PBMC 3k — lineage border + cell-type points"
)
print(p)

# Supply the map directly without pre-computing seu$lineage
p <- plot_umap_dual(
  seu,
  celltype_col = "celltype",
  lineage_map  = lineage_map
)

# Fill only — no ggnewscale needed
p <- plot_umap_dual(
  seu,
  celltype_col = "celltype",
  lineage_col  = "lineage",
  show_border  = FALSE,
  show_fill    = TRUE
)

# Border + fill simultaneously
p <- plot_umap_dual(
  seu,
  celltype_col = "celltype",
  lineage_col  = "lineage",
  show_border  = TRUE,
  show_fill    = TRUE,
  border_alpha = 0.8,
  fill_alpha   = 0.1
)
```

---

## How the contours work

`SeuratUnchull` delegates all hull geometry to `ggunchull::stat_unchull`.
The key parameters exposed in this package (`delta_r`, `th_r`, `n`) are
computed relative to the x-axis range of your UMAP so that they scale
automatically across datasets:

| Parameter | Maps to | Effect |
|-----------|---------|--------|
| `delta_r × range(x)` | `delta` in `stat_unchull` | Outward expansion of the hull |
| `th_r × range(x)` | `th` in `stat_unchull` | Simplification of the hull boundary |
| `n` | `n` in `stat_unchull` | Smoothing iterations (higher = smoother) |

For full control over all `stat_unchull` parameters (`nbin`, `nsm`, `addsm`,
`qval`, `sfac`), use `ggunchull` directly.

---

## Dependencies

| Package | Role |
|---------|------|
| [Seurat](https://satijalab.org/seurat/) | Source of UMAP embeddings and metadata |
| [ggplot2](https://ggplot2.tidyverse.org/) | Plot construction |
| [ggunchull](https://github.com/sajuukLyu/ggunchull) | Non-convex hull geometry (`stat_unchull`) |
| [ggnewscale](https://eliocamp.github.io/ggnewscale/) | Independent colour scales (suggested; needed for `show_border = TRUE`) |

---

## Acknowledgements

The hull algorithm and `stat_unchull` are entirely the work of
[@sajuukLyu](https://github.com/sajuukLyu) in the
[ggunchull](https://github.com/sajuukLyu/ggunchull) package.
`SeuratUnchull` simply provides a Seurat-aware interface on top of it.
