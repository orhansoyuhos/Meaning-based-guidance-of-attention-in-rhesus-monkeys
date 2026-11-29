# helper_fun/plotting/model_coefficients.R

#' Create a coefficient (fixed effects) plot for a brms model
#'
#' Extracts posterior summaries (mean and 95% HDI) for fixed-effect coefficients
#' from a `brmsfit` object and returns a ggplot showing point estimates and
#' uncertainty intervals. Optionally filters to a subset of parameters and allows
#' custom x-axis breaks/limits.
#'
#' @param fit A fitted brms model (`brmsfit`).
#' @param params_to_plot Optional character vector of fixed-effect term names
#'   (without the "b_" prefix) to include in the plot.
#' @param x_breaks Optional numeric vector of breaks for the x-axis.
#' @param x_limits Optional numeric vector of length 2 giving x-axis limits.
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' p <- create_coefficient_plot(fit, params_to_plot = c("meaning", "salience"))
#' }
create_coefficient_plot <- function(fit, params_to_plot = NULL, x_breaks = NULL, x_limits = NULL) {
  
  if (!inherits(fit, "brmsfit")) {
    stop("Input 'fit' must be a 'brmsfit' object.")
  }
  
  # Extract all fixed effect posteriors
  posterior_summary_all <- fit %>%
    gather_draws(!!!syms(get_variables(fit) %>% str_subset("^b_"))) %>%
    mean_hdi(.width = 0.95) %>%
    rename(term_raw = .variable, mean = .value, lower = .lower, upper = .upper) %>%
    mutate(term = str_remove(term_raw, "^b_"))
  
  # Filter for selected parameters if a list is provided
  if (!is.null(params_to_plot)) {
    posterior_summary <- posterior_summary_all %>%
      filter(term %in% params_to_plot)
    
    if(nrow(posterior_summary) == 0) {
      stop("None of the provided 'params_to_plot' were found in the model's fixed effects.")
    }
  } else {
    posterior_summary <- posterior_summary_all
  }
  
  # Prepare labels for plotting
  plot_data <- posterior_summary %>%
    mutate(
      label = str_replace_all(term, "_", " ") %>%
        str_replace_all(":", " x ") %>%
        tools::toTitleCase()
    )
  
  # Order the coefficients for the y-axis
  if (!is.null(params_to_plot)) {
    plot_data <- plot_data %>%
      mutate(term_ordered = factor(term, levels = rev(params_to_plot)))
  } else {
    plot_data <- plot_data %>%
      mutate(interaction_level = str_count(term, ":")) %>%
      arrange(interaction_level, term) %>%
      mutate(term_ordered = fct_rev(fct_inorder(term)))
  }
  
  # Generate the plot
  p <- ggplot(plot_data, aes(x = mean, y = term_ordered)) +
    geom_vline(xintercept = 0, color = "firebrick", linetype = "solid", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.3, linewidth = 0.3, color = "gray20") +
    geom_point(shape = 23, size = 1.5, fill = "gray20", color = "gray20") +
    scale_y_discrete(labels = setNames(plot_data$label, plot_data$term_ordered)) +
    scale_x_continuous(
      breaks = x_breaks,
      limits = x_limits
    ) +
    labs(
      x = expression(paste("Posterior estimate (", beta, ")")),
      y = NULL
    ) +
    theme_custom() +
    theme(
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "gray90", linetype = "solid")
    )
  
  
  return(p)
}
