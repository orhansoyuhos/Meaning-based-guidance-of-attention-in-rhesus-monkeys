# helper_fun/io/save_plots.R

#' Save a ggplot as PNG and PDF using inch units
#'
#' Saves the provided `plot` to both PNG and PDF files in `dir_path`, using
#' inch-based dimensions. The directory is created if it does not exist.
#'
#' @param plot A ggplot (or ggplot-like) object to save.
#' @param base_filename Base filename (without extension) for the output files.
#' @param width,height Output dimensions in inches.
#' @param dpi Resolution (dots per inch) for the PNG output. Defaults to `dpi_value`
#'   (expected to exist in the calling environment).
#' @param dir_path Directory where files will be saved. Defaults to `figures_dir`
#'   (expected to exist in the calling environment).
#'
#' @return Called for its side effects (writing files). Returns `NULL` invisibly.
#'
#' @examples
#' \dontrun{
#' save_plots_inch(p, "my_plot", width = 7, height = 5)
#' }
save_plots_inch <- function(plot, base_filename,
                            width  = 10,
                            height = 10,
                            dpi    = dpi_value,
                            dir_path = figures_dir) {
  
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
  
  png_file <- file.path(dir_path, paste0(base_filename, ".png"))
  pdf_file <- file.path(dir_path, paste0(base_filename, ".pdf"))
  
  # PNG -------------------------------------------------------------
  ggsave(
    filename = png_file, plot = plot, device = "png",
    width = width, height = height, units = "in", dpi = dpi
  )
  
  # PDF -------------------------------------------------------------
  ggsave(
    filename = pdf_file, plot = plot, device = cairo_pdf,
    width = width, height = height, units = "in"
  )
  
  message(sprintf("Saved PNG to: %s", normalizePath(png_file)))
  message(sprintf("Saved PDF to: %s", normalizePath(pdf_file)))
}


#' Save a ggplot as PNG and PDF using arbitrary units (default mm)
#'
#' Saves the provided `plot` to both PNG and PDF files in `dir_path`, using
#' `ggsave()` dimensions specified by `width`, `height`, and `units`.
#' The directory is created if it does not exist.
#'
#' @param plot A ggplot (or ggplot-like) object to save.
#' @param base_filename Base filename (without extension) for the output files.
#' @param width,height Output dimensions in `units`.
#' @param units Units for `width`/`height` passed to `ggsave()` (e.g., "mm", "in").
#' @param dpi Resolution (dots per inch) for the PNG output. Defaults to `dpi_value`
#'   (expected to exist in the calling environment).
#' @param dir_path Directory where files will be saved. Defaults to `figures_dir`
#'   (expected to exist in the calling environment).
#'
#' @return Called for its side effects (writing files). Returns `NULL` invisibly.
#'
#' @examples
#' \dontrun{
#' save_plots(p, "my_plot", width = 180, height = 100, units = "mm")
#' }
save_plots <- function(plot, base_filename,
                       width  = 180,          
                       height = 100,          
                       units  = "mm",
                       dpi    = dpi_value,
                       dir_path = figures_dir) {
  
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
  
  png_file <- file.path(dir_path, paste0(base_filename, ".png"))
  pdf_file <- file.path(dir_path, paste0(base_filename, ".pdf"))
  
  # PNG
  ggsave(png_file, plot = plot, device = "png",
         width = width, height = height, units = units, dpi = dpi)
  
  # PDF (vector output, so no dpi is passed)
  ggsave(pdf_file, plot = plot, device = cairo_pdf,
         width = width, height = height, units = units)
  
  message(sprintf("Saved PNG to: %s", normalizePath(png_file)))
  message(sprintf("Saved PDF to: %s", normalizePath(pdf_file)))
}
