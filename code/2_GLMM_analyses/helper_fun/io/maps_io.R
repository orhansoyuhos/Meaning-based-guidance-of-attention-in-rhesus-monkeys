# helper_fun/io/maps_io.R

#' Load an NPZ map (optionally smooth) and return as a data.frame
#'
#' Loads a 2D array from an `.npz` file (NumPy archive) and converts it into a
#' long-format data.frame suitable for ggplot2 raster plotting. Optionally applies
#' Gaussian smoothing via `imager::isoblur()` and checks dimensions against
#' expected height/width.
#'
#' @param map_dir_path Directory containing the map files.
#' @param scene_name Scene name used to construct the map filename.
#' @param ext File extension for the map file (e.g., ".npz").
#' @param key Array key inside the NPZ archive (e.g., "array").
#' @param expected_h Expected height of the map/image.
#' @param expected_w Expected width of the map/image.
#' @param smoothing_sigma Numeric. If > 0, applies Gaussian blur with this sigma.
#'
#' @return A data.frame with columns `x`, `y`, and `value`.
#'
#' @examples
#' \dontrun{
#' df <- load_npz_map("maps/salience", "scene_001", ".npz", "array", 768, 1024)
#' }
load_npz_map <- function(map_dir_path, scene_name, ext, key,
                         expected_h, expected_w, smoothing_sigma = 0) {
  map_file <- file.path(map_dir_path, paste0(scene_name, ext))
  if (!file.exists(map_file)) stop("Map file not found: ", map_file)
  
  npz_data <- NULL
  out_df <- tryCatch({
    npz_data <- np$load(map_file)
    files   <- npz_data$files
    if (length(files) == 0) stop("No arrays in NPZ: ", map_file)
    if (!key %in% files) {
      stop("Key '", key, "' not in ", map_file, 
           ". Available: ", paste(files, collapse = ", "))
    }
    
    mat <- npz_data[[key]]
    if ("close" %in% names(npz_data)) npz_data$close()
    
    original_dim <- dim(mat)
    if (length(original_dim) != 2) {
      stop("NPZ data is not 2D: ", map_file)
    }
    
    if (smoothing_sigma > 0) {
      if (!requireNamespace("imager", quietly = TRUE)) {
        stop("Install 'imager' to smooth maps.")
      }
      cimg    <- imager::as.cimg(mat)
      blurred <- imager::isoblur(cimg, sigma = smoothing_sigma)
      mat     <- as.matrix(blurred)
    }
    
    if (original_dim[1] != expected_h || original_dim[2] != expected_w) {
      warning(sprintf(
        "Map %s dims (%d×%d) vs. expected (%d×%d); may misalign.",
        basename(map_file), original_dim[1], original_dim[2],
        expected_h, expected_w
      ))
    }
    
    df <- reshape2::melt(mat, varnames = c("y_idx", "x_idx"),
                         value.name = "value")
    df <- df %>%
      mutate(
        x = x_idx - 1,
        y = expected_h - y_idx
      ) %>%
      select(x, y, value)
    
    df
    
  }, error = function(e) {
    # ensure file is closed on error
    if (!is.null(npz_data) && "close" %in% names(npz_data)) {
      tryCatch(npz_data$close(), error = function(err) NULL)
    }
    stop(e)
  })
  
  out_df
}


#' Read one array from a NumPy .npz archive, without Python
#'
#' An .npz file is a zip archive of .npy files, and an .npy file is a short text
#' header (dtype, memory order and shape) followed by the raw values, so base R
#' can read it directly and the notebook needs no Python environment. Covers the
#' dtypes the maps are stored in: little-endian float64 and float32, and uint8.
#'
#' @param npz_file Path to the .npz file.
#' @param key Name of the array inside the archive.
#'
#' @return A numeric matrix in the array's shape (rows = image height).
read_npz_array <- function(npz_file, key = "array") {
  if (!file.exists(npz_file)) stop("Map file not found: ", npz_file)
  con <- unz(npz_file, paste0(key, ".npy"), open = "rb")
  on.exit(close(con))

  magic <- readBin(con, "raw", 6)
  if (!identical(magic, as.raw(c(0x93, 0x4e, 0x55, 0x4d, 0x50, 0x59)))) {
    stop("'", key, "' in ", npz_file, " is not an .npy array")
  }
  major <- readBin(con, "integer", 1, size = 1, signed = FALSE)
  readBin(con, "integer", 1, size = 1, signed = FALSE)            # minor version
  header_len <- if (major == 1) {
    readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little")
  } else {
    readBin(con, "integer", 1, size = 4, endian = "little")
  }
  header <- rawToChar(readBin(con, "raw", header_len))

  descr   <- sub(".*'descr': *'([^']+)'.*", "\\1", header)
  fortran <- grepl("'fortran_order': *True", header)
  shape   <- sub(".*'shape': *\\(([^)]*)\\).*", "\\1", header)
  shape   <- as.integer(Filter(nzchar, strsplit(shape, "[, ]+")[[1]]))
  if (length(shape) != 2) stop("Expected a 2D array in ", npz_file)

  n <- prod(shape)
  values <- switch(descr,
    "<f8" = readBin(con, "double", n, size = 8, endian = "little"),
    "<f4" = readBin(con, "double", n, size = 4, endian = "little"),
    "|u1" = readBin(con, "integer", n, size = 1, signed = FALSE),
    stop("Unsupported dtype ", descr, " in ", npz_file))
  if (length(values) != n) stop("Truncated array in ", npz_file)

  # NumPy stores arrays row by row (C order) unless fortran_order is set
  matrix(values, nrow = shape[1], ncol = shape[2], byrow = !fortran)
}


#' Read a scene photograph as an RGB array
#'
#' The stimulus set mixes .png and .jpg, so the file is found by scene name. Any
#' alpha channel is dropped.
#'
#' @param scene_dir Directory holding the scene images.
#' @param scene_name Scene name, without extension.
#'
#' @return An integer array [height, width, 3] with values 0-255.
read_scene_image <- function(scene_dir, scene_name) {
  for (ext in c(".png", ".jpg", ".jpeg")) {
    path <- file.path(scene_dir, paste0(scene_name, ext))
    if (file.exists(path)) {
      return(as.integer(magick::image_data(magick::image_read(path),
                                           channels = "rgb")))
    }
  }
  stop("No image for scene ", scene_name, " in ", scene_dir)
}


#' Check that the photographs, and optionally the maps, of some scenes are present
#'
#' The photographs and maps of the familiar scenes are not shared publicly, so the
#' chunks that draw scene content check for them before drawing.
#'
#' @param scene_dir Directory holding the scene images.
#' @param scene_names Scene names, without extension.
#' @param maps_dir Directory holding `meaning_1440x1080/` and `salience_1440x1080/`.
#'   If given, both maps of every scene must be present as well.
#'
#' @return TRUE if every requested file is present, FALSE otherwise.
scene_files_present <- function(scene_dir, scene_names, maps_dir = NULL) {
  scene_names <- unique(scene_names)
  has_photo <- vapply(scene_names, function(sc) {
    any(file.exists(file.path(scene_dir, paste0(sc, c(".png", ".jpg", ".jpeg")))))
  }, logical(1))
  has_maps <- if (is.null(maps_dir)) TRUE else vapply(scene_names, function(sc) {
    all(file.exists(file.path(maps_dir, c("meaning_1440x1080", "salience_1440x1080"),
                              paste0(sc, ".npz"))))
  }, logical(1))
  all(has_photo & has_maps)
}
