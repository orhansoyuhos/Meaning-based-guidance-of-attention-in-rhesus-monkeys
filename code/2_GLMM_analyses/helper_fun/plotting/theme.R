# helper_fun/plotting/theme.R

#' Custom ggplot theme used across figures
#'
#' Returns a ggplot2 theme based on `theme_bw()` with consistent sizing,
#' typography, and panel/legend styling.
#'
#' @return A ggplot2 theme object.
#'
#' @examples
#' \dontrun{
#' p + theme_custom()
#' }
theme_custom <- function() {
  theme_bw(base_size = 7) +
    theme(
      plot.title = element_text(size = rel(1.0), hjust = 0.5, margin = margin(b = 15)), 
      strip.text = element_text(size = rel(1.0)),
      axis.title = element_text(size = rel(1.0)),
      axis.text = element_text(size = rel(1.0)),
      legend.text = element_text(size = rel(1.0)), 
      plot.caption = element_text(hjust = 0.5, vjust = 3, size = rel(1.0)),
      
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 5)),
      legend.title = element_blank(),
      legend.position = "right",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.height = unit(0.3, "cm"),
      legend.key.width = unit(0.3, "cm"),
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "gray20", size = 0.3),
      axis.ticks = element_line(color = "gray20", size = 0.3),
      text = element_text(family = "Arial", color = "gray20") 
    )
}
