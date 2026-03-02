#' Plot UMAP with lineage ggunchull contours and cell-type point colouring
#'
#' Draws lineage-level hulls (border and/or fill) as background, with points
#' coloured by cell type. When `show_border = TRUE`, `ggnewscale` is used to
#' allow independent colour scales for the lineage border and the cell-type
#' points.
#'
#' @param seurat_obj        A Seurat object.
#' @param reduction         Dimensional reduction name (default: `"umap"`).
#' @param celltype_col      `meta.data` column for cell-type labels (point colour).
#' @param lineage_col       `meta.data` column for lineage labels.
#'   If `NULL`, `lineage_map` must be supplied.
#' @param lineage_map       Named character vector mapping cell type -> lineage,
#'   used to derive lineage when `lineage_col` is `NULL`.
#' @param lineage_delta_r   Lineage hull expansion as a fraction of the x-axis
#'   range (default: `0.07`).
#' @param th_r              Simplification threshold as a fraction of the x-axis
#'   range (default: `0.03`).
#' @param n                 Number of smoothing iterations (default: `5`).
#' @param point_size        Point size (default: `1`).
#' @param border_alpha      Lineage hull border transparency (default: `0.9`).
#' @param fill_alpha        Lineage hull fill transparency (default: `0.15`).
#' @param show_border       Draw lineage hull border (default: `TRUE`).
#'   Requires the `ggnewscale` package.
#' @param show_fill         Draw lineage hull fill (default: `FALSE`).
#' @param celltype_colors   Named colour vector for cell types; `NULL` uses
#'   ggplot2 defaults.
#' @param lineage_colors    Named colour vector for lineages; `NULL` uses
#'   ggplot2 defaults.
#' @param show_contour_key  Show the lineage contour entry in the legend
#'   (default: `TRUE`).
#' @param title             Plot title.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point labs theme element_blank element_line
#'   scale_color_manual scale_fill_manual scale_color_discrete scale_fill_discrete
#' @importFrom ggunchull stat_unchull
#' @importFrom Seurat Embeddings
#'
#' @examples
#' \dontrun{
#' seurat_obj <- readRDS("your_seurat.rds")
#'
#' # Define lineage map
#' lineage_map <- c(
#'   "Naive CD4 T"  = "T cell", "Memory CD4 T" = "T cell", "CD8 T" = "T cell",
#'   "CD14+ Mono"   = "Monocyte", "FCGR3A+ Mono" = "Monocyte",
#'   "B"            = "B cell",
#'   "NK"           = "NK cell",
#'   "DC"           = "DC",
#'   "Platelet"     = "Platelet"
#' )
#'
#' # Border only (default)
#' p <- plot_umap_dual(seurat_obj, celltype_col = "celltype",
#'                     lineage_map = lineage_map)
#'
#' # Fill only
#' p <- plot_umap_dual(seurat_obj, celltype_col = "celltype",
#'                     lineage_map = lineage_map,
#'                     show_border = FALSE, show_fill = TRUE)
#'
#' # Both border and fill
#' p <- plot_umap_dual(seurat_obj, celltype_col = "celltype",
#'                     lineage_map = lineage_map,
#'                     show_border = TRUE, show_fill = TRUE)
#'
#' # Pre-computed lineage column, hide contour legend
#' seurat_obj$lineage <- lineage_map[as.character(seurat_obj$celltype)]
#' p <- plot_umap_dual(seurat_obj, celltype_col = "celltype",
#'                     lineage_col = "lineage", show_contour_key = FALSE)
#' }
plot_umap_dual <- function(seurat_obj,
                           reduction        = "umap",
                           celltype_col     = "celltype",
                           lineage_col      = NULL,
                           lineage_map      = NULL,
                           lineage_delta_r  = 0.07,
                           th_r             = 0.03,
                           n                = 5,
                           point_size       = 1,
                           border_alpha     = 0.9,
                           fill_alpha       = 0.15,
                           show_border      = TRUE,
                           show_fill        = FALSE,
                           celltype_colors  = NULL,
                           lineage_colors   = NULL,
                           show_contour_key = TRUE,
                           title            = NULL) {

  if (!show_border && !show_fill)
    stop("At least one of 'show_border' or 'show_fill' must be TRUE.")

  if (show_border && !requireNamespace("ggnewscale", quietly = TRUE))
    stop("Package 'ggnewscale' is required when show_border = TRUE.\n",
         "Install with: install.packages('ggnewscale')")

  # -- resolve lineage column --------------------------------------------------
  if (is.null(lineage_col)) {
    if (is.null(lineage_map))
      stop("Provide either 'lineage_col' (meta.data column) or 'lineage_map' (named vector).")
    lineage_col <- ".lineage_derived"
    seurat_obj[[lineage_col]] <- lineage_map[as.character(seurat_obj[[celltype_col, drop = TRUE]])]
  }

  # -- extract coordinates + both annotation columns --------------------------
  coords         <- extract_umap_data(seurat_obj, reduction, celltype_col)
  coords$lineage <- seurat_obj[[lineage_col, drop = TRUE]][rownames(coords)]

  x_range       <- diff(range(coords$UMAP_1))
  delta_lineage <- x_range * lineage_delta_r
  th            <- x_range * th_r

  # -- build hull layer -------------------------------------------------------
  if (show_border && show_fill) {
    hull_aes   <- ggplot2::aes(color = lineage, fill = lineage)
    hull_fixed <- list(alpha = border_alpha)
  } else if (show_border) {
    hull_aes   <- ggplot2::aes(color = lineage)
    hull_fixed <- list(fill = NA, alpha = border_alpha)
  } else {
    hull_aes   <- ggplot2::aes(fill = lineage)
    hull_fixed <- list(color = NA, alpha = fill_alpha)
  }

  hull_layer <- do.call(
    ggunchull::stat_unchull,
    c(list(mapping = hull_aes, n = n, delta = delta_lineage, th = th,
           show.legend = show_contour_key),
      hull_fixed)
  )

  # -- assemble plot -----------------------------------------------------------
  p <- ggplot2::ggplot(coords, ggplot2::aes(x = UMAP_1, y = UMAP_2)) + hull_layer

  # Lineage colour scales (registered before new_scale_color())
  if (show_border) {
    p <- p + if (!is.null(lineage_colors))
      ggplot2::scale_color_manual(name = lineage_col, values = lineage_colors)
    else
      ggplot2::scale_color_discrete(name = lineage_col)

    p <- p + ggnewscale::new_scale_color()
  }

  if (show_fill) {
    p <- p + if (!is.null(lineage_colors))
      ggplot2::scale_fill_manual(name = lineage_col, values = lineage_colors,
                                 alpha = if (show_border) fill_alpha else 1)
    else
      ggplot2::scale_fill_discrete(name = lineage_col)
  }

  # Points: cell-type colour (independent scale after new_scale_color())
  p <- p +
    ggplot2::geom_point(ggplot2::aes(color = group), size = point_size, shape = 16) +
    ggplot2::labs(title = title, color = celltype_col) +
    ggplot2::theme(
      aspect.ratio     = 1,
      panel.background = ggplot2::element_blank(),
      panel.grid       = ggplot2::element_blank(),
      axis.line        = ggplot2::element_line()
    )

  if (!is.null(celltype_colors))
    p <- p + ggplot2::scale_color_manual(name = celltype_col, values = celltype_colors)

  p
}
