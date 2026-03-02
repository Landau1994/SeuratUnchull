# Internal helper -----------------------------------------------------------
# Convert sf geometry back to a contour data.frame(x, y, piece).
# Handles POLYGON, MULTIPOLYGON, and GEOMETRYCOLLECTION from st_buffer ops.
.sf_to_contour_df <- function(geom) {
  sfc <- if (inherits(geom, "sfc")) geom else sf::st_sfc(geom)
  polys <- tryCatch(
    suppressWarnings(sf::st_cast(sfc, "POLYGON")),
    error = function(e) sf::st_collection_extract(sfc, "POLYGON")
  )
  polys <- polys[!sf::st_is_empty(polys)]
  if (length(polys) == 0L) return(NULL)

  do.call(rbind, lapply(seq_along(polys), function(i) {
    coords <- sf::st_coordinates(polys[[i]])
    ext <- if ("L1" %in% colnames(coords))
      coords[coords[, "L1"] == 1, , drop = FALSE]
    else
      coords
    data.frame(x = ext[, "X"], y = ext[, "Y"], piece = i)
  }))
}

# Merge disconnected contour islands of the same group via morphological
# close (dilate → union → erode).  Nearby islands are bridged together.
#
# @param contour_df  data.frame(x, y, piece) from .density_contour().
# @param buffer_dist Buffer radius for the dilation step.  Gaps up to
#                    ~2× this distance can be bridged.
# @param shrink_ratio Fraction of buffer_dist used for the erosion step
#                     (< 1 keeps bridges alive; default 0.7).
.merge_contour_islands <- function(contour_df, buffer_dist,
                                   shrink_ratio = 0.7) {
  if (!requireNamespace("sf", quietly = TRUE))
    stop("Package 'sf' is required for merge_islands.\n",
         "Install with: install.packages('sf')")

  if (is.null(contour_df) || nrow(contour_df) == 0) return(contour_df)

  pieces <- split(contour_df, contour_df$piece)
  if (length(pieces) <= 1L) return(contour_df)

  poly_list <- lapply(pieces, function(p) {
    coords <- as.matrix(p[, c("x", "y")])
    if (sum((coords[1, ] - coords[nrow(coords), ])^2) > .Machine$double.eps)
      coords <- rbind(coords, coords[1, , drop = FALSE])
    tryCatch(sf::st_polygon(list(coords)), error = function(e) NULL)
  })
  poly_list <- Filter(Negate(is.null), poly_list)
  if (length(poly_list) == 0L) return(contour_df)

  sfc    <- sf::st_make_valid(sf::st_sfc(poly_list))
  merged <- sf::st_buffer(
    sf::st_union(sf::st_buffer(sfc, dist = buffer_dist)),
    dist = -buffer_dist * shrink_ratio
  )

  if (all(sf::st_is_empty(merged))) return(contour_df)

  if (requireNamespace("smoothr", quietly = TRUE))
    merged <- smoothr::smooth(merged, method = "ksmooth", smoothness = 2)

  out <- .sf_to_contour_df(merged)
  if (is.null(out)) contour_df else out
}

# ---------------------------------------------------------------------------
# Extract density contour polygon(s) for one group via 2-D KDE.
# Returns a data.frame(x, y, piece) ready for geom_polygon, or NULL.
#
# @param x,y    Numeric vectors of point coordinates.
# @param level  Fraction of the max density at which to draw the contour
#               (default 0.1).  Lower = more generous boundary;
#               higher = tighter, only the densest core.
# @param n_grid KDE grid resolution (higher = smoother, default 200).
.density_contour <- function(x, y, level = 0.1, n_grid = 200) {
  if (length(x) < 5L) return(NULL)

  # Extend grid 20 % beyond the data range so contours can close properly.
  x_ext <- diff(range(x)) * 0.2
  y_ext <- diff(range(y)) * 0.2

  kde <- MASS::kde2d(
    x, y, n = n_grid,
    lims = c(range(x) + c(-x_ext, x_ext),
             range(y) + c(-y_ext, y_ext))
  )

  # Normalise to [0, 1] so `level` is always on the same scale.
  contours <- grDevices::contourLines(
    kde$x, kde$y, kde$z / max(kde$z),
    levels = level
  )
  if (length(contours) == 0L) return(NULL)

  # Stack all pieces (handles multi-island groups automatically).
  do.call(rbind, lapply(seq_along(contours), function(i)
    data.frame(x = contours[[i]]$x,
               y = contours[[i]]$y,
               piece = i)
  ))
}
# ---------------------------------------------------------------------------


#' Plot UMAP with density-based group contours for a Seurat object
#'
#' For each group a 2-D kernel density estimate (KDE) is computed and the
#' chosen iso-density contour is drawn.  Because the contour follows the
#' actual point distribution it is elongated / concave where the data is,
#' without unnecessary inflation in any direction.  Disconnected islands of
#' the same group each produce their own contour polygon automatically.
#'
#' @param seurat_obj  A Seurat object.
#' @param reduction   Dimensional reduction name (default: `"umap"`).
#' @param group_by    `meta.data` column used for grouping
#'   (default: `"seurat_clusters"`).
#' @param level       Density contour level as a fraction of the group's peak
#'   density (default: `0.1`).  Lower values give a more generous boundary
#'   that captures outlier cells; higher values give a tight core contour.
#' @param n_grid      KDE grid resolution (default: `200`).  Higher values
#'   produce smoother contours at the cost of speed.
#' @param point_size    Size of scatter points (default: `0.3`).
#' @param alpha         Fill transparency of contours (default: `0.3`).
#' @param colors        Named colour vector for groups; `NULL` uses ggplot2 defaults.
#' @param title         Plot title.
#' @param merge_islands Logical; merge disconnected contour islands of the
#'   same group into connected outlines via morphological close (default:
#'   `FALSE`).  Requires the `sf` package; uses `smoothr` if available.
#' @param merge_dist    Buffer distance for island merging.  Gaps up to ~2×
#'   this distance can be bridged.  `NULL` (default) auto-calculates as 5 %%
#'   of the embedding range.
#'
#' @return A `ggplot` object.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_polygon labs theme
#'   element_blank element_line scale_color_manual scale_fill_manual
#' @importFrom MASS kde2d
#' @importFrom Seurat Embeddings
#'
#' @examples
#' \dontrun{
#' seurat_obj <- readRDS("your_seurat.rds")
#'
#' # Default call
#' p <- plot_umap_unchull(seurat_obj)
#'
#' # Tighter contour (only the densest 5 % core)
#' p <- plot_umap_unchull(seurat_obj, level = 0.3)
#'
#' # More generous contour that includes sparse outlier cells
#' p <- plot_umap_unchull(seurat_obj, level = 0.05)
#'
#' # Merge disconnected islands per group
#' p <- plot_umap_unchull(seurat_obj, level = 0.1, merge_islands = TRUE)
#' p <- plot_umap_unchull(seurat_obj, level = 0.1,
#'                        merge_islands = TRUE, merge_dist = 1.5)
#' }
plot_umap_unchull <- function(seurat_obj,
                              reduction     = "umap",
                              group_by      = "seurat_clusters",
                              level         = 0.1,
                              n_grid        = 200,
                              point_size    = 0.3,
                              alpha         = 0.3,
                              colors        = NULL,
                              title         = NULL,
                              merge_islands = FALSE,
                              merge_dist    = NULL) {

  if (!requireNamespace("MASS", quietly = TRUE))
    stop("Package 'MASS' is required. Install with: install.packages('MASS')")

  plot_data <- extract_umap_data(seurat_obj, reduction, group_by)

  if (merge_islands && is.null(merge_dist)) {
    merge_dist <- max(diff(range(plot_data$UMAP_1)),
                      diff(range(plot_data$UMAP_2))) * 0.05
  }

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = UMAP_1, y = UMAP_2)) +
    ggplot2::geom_point(ggplot2::aes(color = group), size = point_size, shape = 16)

  groups <- levels(factor(plot_data$group))
  for (grp in groups) {
    grp_data <- plot_data[plot_data$group == grp, ]

    hull <- .density_contour(grp_data$UMAP_1, grp_data$UMAP_2,
                             level = level, n_grid = n_grid)
    if (is.null(hull)) next

    if (merge_islands)
      hull <- .merge_contour_islands(hull, buffer_dist = merge_dist)

    hull$group    <- grp
    hull$poly_id  <- paste(grp, hull$piece, sep = ".")

    p <- p + ggplot2::geom_polygon(
      data        = hull,
      mapping     = ggplot2::aes(x = x, y = y,
                                 group = poly_id,
                                 fill  = group,
                                 color = group),
      alpha       = alpha,
      inherit.aes = FALSE
    )
  }

  p <- p +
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
