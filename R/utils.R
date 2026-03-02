# Internal helper — not exported

#' Extract UMAP embeddings and a grouping variable from a Seurat object
#'
#' @param seurat_obj  A Seurat object
#' @param reduction   Name of the dimensional reduction to use (default: "umap")
#' @param group_by    Column name in meta.data used for grouping
#' @return data.frame with columns UMAP_1, UMAP_2, and group
#' @keywords internal
extract_umap_data <- function(seurat_obj,
                              reduction = "umap",
                              group_by  = "seurat_clusters") {

  if (!reduction %in% names(seurat_obj@reductions)) {
    stop(sprintf(
      "Reduction '%s' not found. Available reductions: %s",
      reduction,
      paste(names(seurat_obj@reductions), collapse = ", ")
    ))
  }

  if (!group_by %in% colnames(seurat_obj@meta.data)) {
    stop(sprintf(
      "Column '%s' not found in meta.data. Available columns: %s",
      group_by,
      paste(colnames(seurat_obj@meta.data), collapse = ", ")
    ))
  }

  coords <- as.data.frame(Seurat::Embeddings(seurat_obj, reduction = reduction))
  colnames(coords)[1:2] <- c("UMAP_1", "UMAP_2")
  coords$group <- seurat_obj@meta.data[[group_by]]
  coords
}
