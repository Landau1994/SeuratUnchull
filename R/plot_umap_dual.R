#' Plot UMAP with lineage density contours and cell-type point colouring
#'
#' Draws lineage-level KDE density contours as background, with points
#' coloured by cell type. When `show_border = TRUE`, `ggnewscale` is used to
#' allow independent colour scales for the lineage border and the cell-type
#' points.  Each lineage contour follows the actual point distribution, so
#' elongated or multi-island lineages are handled correctly.
#'
#' @param seurat_obj        A Seurat object.
#' @param reduction         Dimensional reduction name (default: `"umap"`).
#' @param celltype_col      `meta.data` column for cell-type labels (point colour).
#' @param lineage_col       `meta.data` column for lineage labels.
#'   If `NULL`, `lineage_map` must be supplied.
#' @param lineage_map       Named character vector mapping cell type -> lineage,
#'   used to derive lineage when `lineage_col` is `NULL`.
#' @param level             KDE density contour level as a fraction of each
#'   lineage's peak density (default: `0.1`).  Lower = more generous boundary;
#'   higher = tight core.
#' @param n_grid            KDE grid resolution (default: `200`).
#' @param point_size        Point size (default: `1`).
#' @param border_alpha      Lineage hull border transparency (default: `0.9`).
#' @param border_linetype   Line type for the lineage hull border (default:
#'   `"solid"`). Any value accepted by ggplot2 (e.g. `"dashed"`, `"dotted"`,
#'   or a custom string like `"22"`) can be used.
#' @param border_linewidth  Line width for the lineage hull border (default:
#'   `0.8`).
#' @param fill_alpha        Lineage hull fill transparency (default: `0.15`).
#' @param show_border       Draw lineage hull border (default: `TRUE`).
#'   Requires the `ggnewscale` package.
#' @param show_fill         Draw lineage hull fill (default: `FALSE`).
#' @param celltype_colors   Named colour vector for cell types; `NULL` uses
#'   ggplot2 defaults.
#' @param lineage_colors    Named colour vector for lineages; `NULL` uses
#'   ggplot2 defaults.
#' @param lineage_levels    Optional character vector fixing the order of the
#'   lineage levels (contour draw order + contour legend order). If `NULL`,
#'   order is taken from the lineage column when it is a factor, then from
#'   `names(lineage_colors)`, then alphabetically.
#' @param show_contour_key  Show the lineage contour entry in the legend
#'   (default: `TRUE`).
#' @param title             Plot title.
#' @param merge_islands     Logical; merge disconnected contour islands of the
#'   same lineage via morphological close (default: `FALSE`).  Requires `sf`.
#' @param merge_dist        Buffer distance for island merging (`NULL` =
#'   auto 5 %% of embedding range).
#'
#' @return A `ggplot` object.
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_polygon labs theme
#'   element_blank element_line scale_color_manual scale_fill_manual
#'   scale_color_discrete scale_fill_discrete
#' @importFrom MASS kde2d
#' @importFrom Seurat Embeddings
plot_umap_dual <- function(seurat_obj,
                           reduction        = "umap",
                           celltype_col     = "celltype",
                           lineage_col      = NULL,
                           lineage_map      = NULL,
                           level            = 0.1,
                           n_grid           = 200,
                           point_size       = 1,
                           border_alpha     = 0.9,
                           border_linetype  = "solid",
                           border_linewidth = 0.8,
                           fill_alpha       = 0.15,
                           show_border      = TRUE,
                           show_fill        = FALSE,
                           celltype_colors  = NULL,
                           lineage_colors   = NULL,
                           lineage_levels   = NULL,
                           show_contour_key = TRUE,
                           title            = NULL,
                           merge_islands    = FALSE,
                           merge_dist       = NULL) {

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

  if (merge_islands && is.null(merge_dist)) {
    merge_dist <- max(diff(range(coords$UMAP_1)),
                      diff(range(coords$UMAP_2))) * 0.05
  }

  # -- base plot (hull layers are added first so points sit on top) -----------
  p <- ggplot2::ggplot(coords, ggplot2::aes(x = UMAP_1, y = UMAP_2))

  # -- resolve lineage level order (contour draw + legend order) --------------
  # Priority: explicit lineage_levels > factor column levels >
  # names(lineage_colors) > alphabetical
  lin_chars <- as.character(coords$lineage)
  if (!is.null(lineage_levels)) {
    missing_lv <- setdiff(unique(lin_chars[!is.na(lin_chars)]), lineage_levels)
    if (length(missing_lv) > 0L)
      stop("lineage_levels is missing: ", paste(missing_lv, collapse = ", "))
    lin_order <- lineage_levels
  } else if (is.factor(coords$lineage)) {
    lin_order <- levels(droplevels(coords$lineage))
  } else if (!is.null(lineage_colors)) {
    lin_order <- c(intersect(names(lineage_colors), unique(lin_chars)),
                   setdiff(unique(lin_chars), names(lineage_colors)))
  } else {
    lin_order <- levels(factor(lin_chars))
  }
  coords$lineage <- factor(lin_chars, levels = lin_order)
  lineages <- lin_order

  # -- KDE contour per lineage ------------------------------------------------
  for (lin in lineages) {
    lin_data <- coords[!is.na(coords$lineage) & coords$lineage == lin, ]
    if (nrow(lin_data) < 5L) next

    hull <- .density_contour(lin_data$UMAP_1, lin_data$UMAP_2,
                             level = level, n_grid = n_grid)
    if (is.null(hull)) next

    if (merge_islands)
      hull <- .merge_contour_islands(hull, buffer_dist = merge_dist)

    hull$lineage <- factor(lin, levels = lineages)
    hull$poly_id <- paste(lin, hull$piece, sep = ".")

    if (show_border && show_fill) {
      p <- p + ggplot2::geom_polygon(
        data        = hull,
        mapping     = ggplot2::aes(x = x, y = y, group = poly_id,
                                   color = lineage, fill = lineage),
        alpha       = border_alpha,
        linetype    = border_linetype,
        linewidth   = border_linewidth,
        inherit.aes = FALSE,
        show.legend = show_contour_key
      )
    } else if (show_border) {
      p <- p + ggplot2::geom_polygon(
        data        = hull,
        mapping     = ggplot2::aes(x = x, y = y, group = poly_id,
                                   color = lineage),
        fill        = NA,
        alpha       = border_alpha,
        linetype    = border_linetype,
        linewidth   = border_linewidth,
        inherit.aes = FALSE,
        show.legend = show_contour_key
      )
    } else {
      p <- p + ggplot2::geom_polygon(
        data        = hull,
        mapping     = ggplot2::aes(x = x, y = y, group = poly_id,
                                   fill = lineage),
        color       = NA,
        alpha       = fill_alpha,
        inherit.aes = FALSE,
        show.legend = show_contour_key
      )
    }
  }

  # -- lineage colour scales (registered before new_scale_color()) ------------
  if (show_border) {
    p <- p + if (!is.null(lineage_colors))
      ggplot2::scale_color_manual(name = lineage_col, values = lineage_colors)
    else
      ggplot2::scale_color_discrete(name = lineage_col)

    p <- p + ggnewscale::new_scale_color()
  }

  if (show_fill) {
    p <- p + if (!is.null(lineage_colors))
      ggplot2::scale_fill_manual(name = lineage_col, values = lineage_colors)
    else
      ggplot2::scale_fill_discrete(name = lineage_col)
  }

  # -- points: cell-type colour (independent scale) ---------------------------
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

