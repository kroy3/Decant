## estimate_ambient.R
## ambient_global(): one soup profile per sample, the normalised aggregate of
## that sample's empty droplets (the assumption SoupX and DecontX share).

#' Global soup profile: normalised aggregate of the empty-droplet pool.
#' @param empty genes x droplets matrix of background counts (dense or sparse),
#'   or a [soup_summary()] of them.
#' @return length-G probability vector.
#' @export
ambient_global <- function(empty) {
  p <- .soup_gene_sums(empty)
  if (sum(p) == 0) stop("empty droplets contain no counts", call. = FALSE)
  p / sum(p)
}
