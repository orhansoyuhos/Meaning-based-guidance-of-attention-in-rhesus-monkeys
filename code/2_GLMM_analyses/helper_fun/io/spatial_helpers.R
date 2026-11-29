# helper_fun/io/spatial_helpers.R

#' Compute a center-proximity map for an image
#'
#' Creates a matrix where each pixel is assigned a proximity-to-center value
#' in [0, 1], with 1 at the center and 0 at the corners. Optionally applies a
#' falloff exponent to adjust how quickly proximity decreases with distance.
#'
#' @param image_size Numeric vector of length 2: c(height, width).
#' @param falloff_factor Numeric. Exponent applied to the normalized distance
#'   before inversion. Values > 1 increase falloff; values < 1 decrease falloff.
#'
#' @return A numeric matrix of size [height x width] with center proximity values.
#'
#' @examples
#' \dontrun{
#' cp <- center_proximity_map_r(c(768, 1024))
#' }
center_proximity_map_r <- function(image_size, falloff_factor = 1.0) {
  H <- image_size[1]
  W <- image_size[2]
  if (H <= 0 || W <= 0) stop("Image dimensions must be positive.")
  
  # Build 0-based coordinate grids
  y_idx <- matrix(0:(H - 1), nrow = H, ncol = W)
  x_idx <- matrix(0:(W - 1), nrow = H, ncol = W, byrow = TRUE)
  
  # Compute distances from center
  cy <- H / 2
  cx <- W / 2
  dist <- sqrt((y_idx - cy)^2 + (x_idx - cx)^2)
  
  # Normalize by max possible distance (center to corner)
  max_dist <- sqrt((H / 2)^2 + (W / 2)^2)
  norm_dist <- dist / max_dist
  
  # Apply falloff and invert to get proximity
  if (falloff_factor != 1.0) {
    norm_dist <- norm_dist^falloff_factor
  }
  proximity <- 1 - norm_dist
  
  return(proximity)
}
