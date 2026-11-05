# SeuratUnchull

**SeuratUnchull** is an R package that draws smooth, density-based group
contours on [Seurat](https://satijalab.org/seurat/) UMAP (or other
dimensionality-reduction) plots.

For each group a 2-D kernel density estimate (KDE) is computed via
`MASS::kde2d` and the chosen iso-density contour is drawn as a polygon.
The contour follows the actual point distribution — elongated, concave,
or multi-island clusters are all handled correctly.

---

## What's new in v0.3.2

- **Lineage order fix** (`plot_umap_dual()`): contour draw order and the
  contour legend previously fell back to alphabetical order when the lineage
  column was a character vector. Order is now resolved as:
  explicit `lineage_levels` argument > factor levels of the lineage column >
  `names(lineage_colors)` > alphabetical.

---

## What's new in v0.3.1

- **Border styling** (`plot_umap_dual()`): new `border_linetype` and
  `border_linewidth` parameters — the lineage contour can now be drawn as a
  dashed/dotted line (e.g. `border_linetype = "dashed"`), and its width is
  tunable (default `0.8`).

---

## What's new in v0.3.0

- **Island merging** (`merge_islands = TRUE`):
  When a group has several disconnected contour islands, they can now be
  automatically bridged into connected outlines via a morphological close
  operation (dilate → union → erode), powered by the `sf` package.
  The `smoothr` package is used for post-smoothing when available.

---

## Installation

```r
# Install from GitHub
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
devtools::install_github("Landau1994/SeuratUnchull")
```

### Optional packages

| Package | When needed |
|---------|-------------|
| [ggnewscale](https://eliocamp.github.io/ggnewscale/) | `plot_umap_dual()` with `show_border = TRUE` |
| [sf](https://r-spatial.github.io/sf/) | `merge_islands = TRUE` |
| [smoothr](https://strimas.com/smoothr/) | Smoother bridges when merging islands |

```r
install.packages(c("ggnewscale", "sf", "smoothr"))
```

---

## Functions

### `plot_umap_unchull()` — single-level KDE contours

Draws KDE density contours coloured by **one** `meta.data` variable.

```r
plot_umap_unchull(
  seurat_obj,
  reduction     = "umap",
  group_by      = "seurat_clusters",
  level         = 0.1,    # fraction of peak density (lower = more generous)
  n_grid        = 200,    # KDE grid resolution (higher = smoother)
  point_size    = 0.3,
  alpha         = 0.3,    # contour fill transparency
  colors        = NULL,   # named colour vector; NULL = ggplot2 defaults
  title         = NULL,
  merge_islands = FALSE,  # bridge disconnected islands (requires sf)
  merge_dist    = NULL    # buffer distance; NULL = auto (5% of range)
)
```

### `plot_umap_dual()` — lineage contour + cell-type points

Draws lineage-level KDE contours (border and/or fill) as background,
with points coloured by cell type.  Uses `ggnewscale` for independent
colour scales when `show_border = TRUE`.

```r
plot_umap_dual(
  seurat_obj,
  reduction        = "umap",
  celltype_col     = "celltype",
  lineage_col      = NULL,        # pre-computed column, or supply lineage_map
  lineage_map      = NULL,        # named vector: cell type -> lineage
  level            = 0.1,
  n_grid           = 200,
  point_size       = 1,
  border_alpha     = 0.9,
  fill_alpha       = 0.15,
  show_border      = TRUE,        # draw lineage hull border (needs ggnewscale)
  show_fill        = FALSE,       # fill lineage hull
  celltype_colors  = NULL,
  lineage_colors   = NULL,
  show_contour_key = TRUE,
  title            = NULL,
  merge_islands    = FALSE,
  merge_dist       = NULL
)
```

---

## Usage

### Single-level contours

```r
library(SeuratUnchull)
library(SeuratData)

data(pbmc3k.final)
seu <- Seurat::UpdateSeuratObject(pbmc3k.final)
seu$celltype <- seu$seurat_annotations

# Default: contours by cell type
p <- plot_umap_unchull(seu, group_by = "celltype",
                       title = "PBMC 3k — cell type")
print(p)

# Tighter contour (only the densest core)
p <- plot_umap_unchull(seu, group_by = "celltype", level = 0.3)

# More generous contour
p <- plot_umap_unchull(seu, group_by = "celltype", level = 0.05)
```

### Merging disconnected islands

When lowering `level` produces too many small fragments, use
`merge_islands = TRUE` to bridge nearby islands of the same group:

```r
# Auto merge_dist (5% of UMAP range)
p <- plot_umap_unchull(seu, group_by = "celltype",
                       level = 0.1, merge_islands = TRUE)

# Manual merge_dist for finer control
p <- plot_umap_unchull(seu, group_by = "celltype",
                       level = 0.1,
                       merge_islands = TRUE, merge_dist = 1.5)
```

The merging works via a morphological close: each contour polygon is
buffered outward by `merge_dist`, overlapping polygons are unioned,
then the result is eroded back.  Gaps up to approximately 2 ×
`merge_dist` can be bridged.

### Lineage-level contours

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
```

### Dual annotation — lineage contour + cell-type points

```r
p <- plot_umap_dual(
  seu,
  celltype_col     = "celltype",
  lineage_col      = "lineage",
  show_contour_key = FALSE,
  title            = "Lineage border + cell-type points"
)

# With island merging
p <- plot_umap_dual(
  seu,
  celltype_col  = "celltype",
  lineage_col   = "lineage",
  merge_islands = TRUE,
  title         = "Merged lineage contours"
)
```

---

## How the contours work

For each group the following pipeline runs:

1. **KDE** — `MASS::kde2d` computes a 2-D kernel density on the
   embedding coordinates (grid resolution controlled by `n_grid`).
2. **Contour extraction** — `grDevices::contourLines` extracts the
   iso-density contour at the specified `level` (fraction of peak
   density, normalised to [0, 1]).
3. **Island merging** (optional) — when `merge_islands = TRUE`,
   disconnected contour polygons are bridged via `sf::st_buffer` →
   `sf::st_union` → negative `sf::st_buffer`.  `smoothr::smooth` is
   applied if available.

| Parameter | Effect |
|-----------|--------|
| `level` | Density threshold — lower = more generous boundary; higher = tighter core |
| `n_grid` | KDE resolution — higher = smoother contours |
| `merge_islands` | Bridge disconnected islands of the same group |
| `merge_dist` | Buffer radius for island bridging; `NULL` = 5 % of embedding range |

---

## Dependencies

| Package | Role | Required |
|---------|------|----------|
| [Seurat](https://satijalab.org/seurat/) | UMAP embeddings and metadata | Yes |
| [ggplot2](https://ggplot2.tidyverse.org/) | Plot construction | Yes |
| [MASS](https://cran.r-project.org/package=MASS) | 2-D kernel density estimation | Yes |
| [ggnewscale](https://eliocamp.github.io/ggnewscale/) | Independent colour scales in `plot_umap_dual` | Suggested |
| [sf](https://r-spatial.github.io/sf/) | Island merging geometry | Suggested |
| [smoothr](https://strimas.com/smoothr/) | Post-merge smoothing | Suggested |
