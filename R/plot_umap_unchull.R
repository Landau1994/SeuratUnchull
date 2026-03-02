#' Plot UMAP with ggunchull group contours for a Seurat object
#'
#' Draws smooth `stat_unchull` contours around each group of cells on a UMAP,
#' coloured by a single meta.data variable.
#'
#' @param seurat_obj  A Seurat object.
#' @param reduction   Dimensional reduction name (default: `"umap"`).
#' @param group_by    `meta.data` column used for grouping
#'   (default: `"seurat_clusters"`).
#' @param delta_r     Contour expansion as a fraction of the x-axis range
#'   (default: `0.03`).
#' @param th_r        Simplification threshold as a fraction of the x-axis range
#'   (default: `0.03`).
#' @param n           Number of smoothing iterations (default: `5`).
#' @param point_size  Size of scatter points (default: `0.3`).
#' @param alpha       Fill transparency of contours (default: `0.3`).
#' @param colors      Named colour vector for groups; `NULL` uses ggplot2 defaults.
#' @param title       Plot title.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point labs theme element_blank element_line
#'   scale_color_manual scale_fill_manual
#' @importFrom ggunchull stat_unchull
#' @importFrom Seurat Embeddings
#'
#' @examples
#' \dontrun{
#' seurat_obj <- readRDS("your_seurat.rds")
#'
#' # Minimal call
#' p <- plot_umap_unchull(seurat_obj)
#'
#' # Group by cell type
#' p <- plot_umap_unchull(seurat_obj, group_by = "celltype")
#'
#' # Custom parameters
#' p <- plot_umap_unchull(
#'   seurat_obj,
#'   group_by   = "celltype",
#'   delta_r    = 0.05,
#'   n          = 8,
#'   alpha      = 0.2,
#'   title      = "Cell Type UMAP"
#' )
#' }
plot_umap_unchull <- function(seurat_obj,
                              reduction  = "umap",
                              group_by   = "seurat_clusters",
                              delta_r    = 0.03,
                              th_r       = 0.03,
                              n          = 5,
                              point_size = 0.3,
                              alpha      = 0.3,
                              colors     = NULL,
                              title      = NULL) {

  plot_data <- extract_umap_data(seurat_obj, reduction, group_by)

  x_range <- diff(range(plot_data$UMAP_1))
  delta   <- x_range * delta_r
  th      <- x_range * th_r

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = UMAP_1, y = UMAP_2)) +
    ggplot2::geom_point(ggplot2::aes(color = group), size = point_size, shape = 16) +
    ggunchull::stat_unchull(
      ggplot2::aes(color = group, fill = group),
      alpha = alpha,
      n     = n,
      delta = delta,
      th    = th
    ) +
    ggplot2::labs(title = title, color = group_by, fill = group_by) +
    ggplot2::theme(
      aspect.ratio     = 1,
      panel.background = ggplot2::element_blank(),
      panel.grid       = ggplot2::element_blank(),
      axis.line        = ggplot2::element_line()
    )

  if (!is.null(colors)) {
    p <- p +
      ggplot2::scale_color_manual(values = colors) +
      ggplot2::scale_fill_manual(values = colors)
  }

  p
}
