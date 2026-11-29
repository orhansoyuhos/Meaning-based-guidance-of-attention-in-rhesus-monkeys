# helper_fun/plotting/verify_triplet_plot.R

#' Verify triplet plot (image + salience/meaning/center proximity maps with overlays)
#'
#' Loads the visual image and corresponding salience/meaning NPZ maps for a given scene,
#' computes a center-proximity map, and produces a combined multi-panel plot showing:
#' the image with fixation/non-fixation overlays, plus salience, meaning, and center
#' proximity heatmaps with overlays. Includes optional smoothing of maps and optional
#' annotation of fixation order.
#'
#' @param fixation_data Data frame containing at least `Scene`, `x`, and `y`.
#' @param current_scene_name Scene identifier used to load image/map files and filter fixations.
#' @param image_dir Directory containing scene images.
#' @param salience_map_dir Directory containing salience NPZ map files.
#' @param meaning_map_dir Directory containing meaning NPZ map files.
#' @param image_ext Character vector of possible image extensions (default c(".png", ".jpg")).
#' @param map_ext Map file extension (default ".npz").
#' @param npz_key Key within the NPZ archive containing the array (default "array").
#' @param window_size Window diameter in pixels: overlay circles have radius
#'   `window_size / 2`, and sampled non-fixated points lie at least `window_size`
#'   from every fixation.
#' @param image_size Optional numeric vector c(H, W) to assert image dimensions.
#' @param salience_map_smoothing_sigma Numeric sigma for optional salience map smoothing.
#' @param meaning_map_smoothing_sigma Numeric sigma for optional meaning map smoothing.
#' @param draw_circles Logical; whether to draw window circles around points.
#' @param plot_fixations Logical; whether to plot fixations (otherwise only maps/image).
#' @param seed Seed for reproducible sampling of non-fixated points (default `seed_n`).
#' @param marker_alpha Alpha used for point markers.
#' @param fixation_ring_idx Index of fixation used for "ring" overlay.
#' @param nonfix_ring_idx Index of the non-fixated point used for the "ring" overlay.
#' @param annotate_fixation_order Logical; whether to label points by order.
#'
#' @return A patchwork combined plot object.
#'
#' @examples
#' \dontrun{
#' p <- verify_triplet_plot(fixation_data, "scene_001",
#'                          image_dir = "images",
#'                          salience_map_dir = "maps/salience",
#'                          meaning_map_dir = "maps/meaning",
#'                          window_size = 64)
#' p
#' }
verify_triplet_plot <- function(fixation_data,
                                current_scene_name,
                                image_dir,
                                salience_map_dir,
                                meaning_map_dir,
                                image_ext = c(".png", ".jpg"),
                                map_ext   = ".npz",
                                npz_key   = "array",
                                window_size,
                                image_size = NULL,
                                salience_map_smoothing_sigma = 0,
                                meaning_map_smoothing_sigma = 0,
                                draw_circles = TRUE,
                                plot_fixations = TRUE,
                                seed = seed_n,
                                marker_alpha = 0.4,
                                fixation_ring_idx = 5,
                                nonfix_ring_idx   = 14,
                                annotate_fixation_order = F) {
  
  ordinal_str <- function(n) {
    if (n %% 10 == 1 && n %% 100 != 11) return(paste0(n, "st"))
    if (n %% 10 == 2 && n %% 100 != 12) return(paste0(n, "nd"))
    if (n %% 10 == 3 && n %% 100 != 13) return(paste0(n, "rd"))
    paste0(n, "th")
  }
  
  # scale-to-[0,1] helper (handles NAs / constant maps)
  scale_01 <- function(v) {
    v <- as.numeric(v)
    ok <- is.finite(v)
    if (!any(ok)) return(v)
    mn <- min(v[ok]); mx <- max(v[ok])
    if (isTRUE(all.equal(mx, mn))) {
      v[ok] <- 0
    } else {
      v[ok] <- (v[ok] - mn) / (mx - mn)
    }
    v
  }
  
  if (is.null(np)) stop("NumPy (np) missing.")
  if (!exists("center_proximity_map_r")) stop("Define center_proximity_map_r first.")
  set.seed(seed)
  stopifnot(all(c("Scene","x","y") %in% names(fixation_data)))
  
  # ------------------------------------------------------------
  # Load image
  # ------------------------------------------------------------
  stopifnot(is.character(image_ext), length(image_ext) >= 1)
  
  candidate_paths <- file.path(image_dir, paste0(current_scene_name, image_ext))
  exists_vec <- file.exists(candidate_paths)
  
  if (!any(exists_vec)) {
    stop(
      "Image not found. Tried:\n",
      paste("  -", candidate_paths, collapse = "\n")
    )
  }
  
  vis_path <- candidate_paths[which(exists_vec)[1]]
  raw_img  <- image_read(vis_path)
  info     <- image_info(raw_img)
  H        <- info$height
  W        <- info$width
  
  if (!is.null(image_size)) {
    stopifnot(is.numeric(image_size), length(image_size)==2)
    if (H != image_size[1] || W != image_size[2]) {
      stop(sprintf("Image dims (%d×%d) ≠ specified (%d×%d).",
                   H, W, image_size[1], image_size[2]))
    }
  }
  
  # Convert raw_img to a data frame with one row per pixel
  img_arr <- as.raster(raw_img)
  img_df <- expand.grid(
    x = 0:(W-1),
    y = 0:(H-1)
  )
  img_df$fill <- as.vector(img_arr)
  
  # Flip y (0 at top) to match the maps
  img_df <- img_df %>% mutate(y = H - 1 - y)
  
  # ------------------------------------------------------------
  # Load maps
  # ------------------------------------------------------------
  salience_map_df <- load_npz_map(
    salience_map_dir, current_scene_name, map_ext, npz_key, H, W,
    smoothing_sigma = salience_map_smoothing_sigma
  )
  
  meaning_map_df <- load_npz_map(
    meaning_map_dir, current_scene_name, map_ext, npz_key, H, W,
    smoothing_sigma = meaning_map_smoothing_sigma
  )
  
  # scale each map's values into [0,1] (per-scene, per-map)
  salience_map_df <- salience_map_df %>% mutate(value = scale_01(value))
  meaning_map_df  <- meaning_map_df  %>% mutate(value = scale_01(value))
  
  cp_mat <- center_proximity_map_r(image_size = c(H, W))
  center_prox_df <- reshape2::melt(cp_mat, varnames=c("y_idx","x_idx"), value.name="value") %>%
    mutate(x = x_idx - 1, y = H - y_idx) %>%
    select(x,y,value)
  
  # Scale center proximity to [0,1] for consistent color mapping
  center_prox_df <- center_prox_df %>% mutate(value = scale_01(value))
  
  # ------------------------------------------------------------
  # Fixations
  # ------------------------------------------------------------
  if (plot_fixations) {
    fix_df <- fixation_data %>% filter(Scene == current_scene_name) %>% select(x,y)
  } else {
    fix_df <- data.frame(x=numeric(), y=numeric())
  }
  
  if (nrow(fix_df) > 0) {
    fix_df$order     <- seq_len(nrow(fix_df))
    fix_df$order_str <- sapply(fix_df$order, ordinal_str)
  } else {
    fix_df$order     <- integer()
    fix_df$order_str <- character()
  }
  
  if (nrow(fix_df) >= fixation_ring_idx && fixation_ring_idx >= 1) {
    fix_df_ring <- fix_df[fixation_ring_idx,,drop=FALSE]
  } else fix_df_ring <- fix_df[0,,drop=FALSE]
  
  if (nrow(fix_df) > 1) {
    fix_df_rest <- fix_df[-fixation_ring_idx,,drop=FALSE]
    if (nrow(fix_df_rest) < 1) fix_df_rest <- fix_df[0,,drop=FALSE]
  } else fix_df_rest <- fix_df[0,,drop=FALSE]
  
  # ------------------------------------------------------------
  # Non-fix sampling
  # ------------------------------------------------------------
  num_nonfix <- nrow(fix_df)
  non_list <- vector("list", num_nonfix)
  
  if (num_nonfix > 0) {
    for (i in seq_len(num_nonfix)) {
      attempts <- 0; chosen <- FALSE
      while (!chosen && attempts < 200) {
        attempts <- attempts+1
        rx <- runif(1, 0, W); ry <- runif(1, 0, H)
        if (all((rx - fix_df$x)^2 + (ry - fix_df$y)^2 >= window_size^2)) {
          non_list[[i]] <- data.frame(x=rx,y=ry)
          chosen <- TRUE
        }
      }
      if (!chosen) warning("Could not sample non-fix point ", i)
    }
  }
  
  non_df <- do.call(rbind, non_list)
  if (is.null(non_df)) non_df <- data.frame(x=numeric(), y=numeric())
  
  non_df$order     <- seq_len(nrow(non_df))
  non_df$order_str <- sapply(non_df$order, ordinal_str)
  
  if (nrow(non_df) >= nonfix_ring_idx && nonfix_ring_idx >= 1) {
    non_df_ring <- non_df[nonfix_ring_idx,,drop=FALSE]
  } else non_df_ring <- non_df[0,,drop=FALSE]
  
  if (nrow(non_df) > 1) {
    non_df_rest <- non_df[-nonfix_ring_idx,,drop=FALSE]
    if (nrow(non_df_rest) < 1) non_df_rest <- non_df[0,,drop=FALSE]
  } else non_df_rest <- non_df[0,,drop=FALSE]
  
  # ------------------------------------------------------------
  # Colors
  # ------------------------------------------------------------
  fixation_color     <- "#00A651"
  non_fixation_color <- "black"
  
  # ------------------------------------------------------------
  # Layers
  # ------------------------------------------------------------
  ring_layers <- function(df, col) {
    if (nrow(df)==0) return(NULL)
    list(
      ggforce::geom_circle(aes(x0=x,y0=y,r=window_size/2),
                           data=df,color="white",fill=NA,linewidth=2),
      ggforce::geom_circle(aes(x0=x,y0=y,r=window_size/2),
                           data=df,color=col,fill=NA,linewidth=1)
    )
  }
  
  point_layer <- function(df, col, alpha=marker_alpha) {
    if (nrow(df)==0) return(NULL)
    list(
      geom_point(aes(x=x,y=y),
                 data=df,
                 shape=21,
                 fill=scales::alpha("white", alpha),
                 colour=col,
                 size=4,
                 stroke=1)
    )
  }
  
  text_layer <- function(df, col) {
    if (nrow(df)==0) return(NULL)
    geom_text(aes(x=x,y=y,label=order_str),
              data=df,
              color=col,
              nudge_y=-10,
              size=4,
              fontface="bold",
              inherit.aes=FALSE)
  }
  
  # ------------------------------------------------------------
  # Overlay stacks
  # ------------------------------------------------------------
  overlay_image <- c(
    if (draw_circles) ring_layers(fix_df_ring, fixation_color),
    if (draw_circles) ring_layers(non_df_ring, non_fixation_color),
    point_layer(fix_df_ring, fixation_color),
    point_layer(fix_df_rest, fixation_color),
    point_layer(non_df_ring, non_fixation_color),
    point_layer(non_df_rest, non_fixation_color)
  )
  
  if (annotate_fixation_order) {
    overlay_image <- c(overlay_image,
                       text_layer(fix_df, fixation_color),
                       text_layer(non_df, non_fixation_color))
  }
  
  overlay_first <- c(
    if (draw_circles) ring_layers(fix_df_ring, fixation_color),
    if (draw_circles) ring_layers(non_df_ring, non_fixation_color),
    point_layer(fix_df_ring, fixation_color),
    point_layer(non_df_ring, non_fixation_color)
  )
  if (annotate_fixation_order) {
    overlay_first <- c(overlay_first,
                       text_layer(fix_df_ring, fixation_color),
                       text_layer(non_df_ring, non_fixation_color))
  }
  
  # ------------------------------------------------------------
  # Panels (no titles)
  # ------------------------------------------------------------
  common_theme <- theme_void() +
    theme(
      plot.background = element_rect(fill="white", colour=NA),
      legend.position = "none"
    )
  
  p_image <- ggplot(img_df, aes(x=x,y=y)) +
    geom_raster(aes(fill=fill)) +
    scale_fill_identity() +
    coord_fixed(xlim=c(-0.5, W-0.5),
                ylim=c(H-0.5, -0.5),
                expand=FALSE) +
    overlay_image +
    common_theme
  
  p_salience <- ggplot(salience_map_df, aes(x=x,y=y,fill=value)) +
    geom_raster() +
    scale_fill_viridis_c(option="inferno", limits=c(0,1), oob=scales::squish) +
    coord_fixed(xlim=c(-.5,W-.5), ylim=c(H-.5,-.5), expand=FALSE) +
    overlay_first +
    common_theme
  
  p_meaning <- ggplot(meaning_map_df, aes(x=x,y=y,fill=value)) +
    geom_raster() +
    scale_fill_viridis_c(option="inferno", limits=c(0,1), oob=scales::squish) +
    coord_fixed(xlim=c(-.5,W-.5), ylim=c(H-.5,-.5), expand=FALSE) +
    overlay_first +
    common_theme
  
  p_center <- ggplot(center_prox_df, aes(x=x,y=y,fill=value)) +
    geom_raster() +
    scale_fill_viridis_c(option="inferno", limits=c(0,1), oob=scales::squish) +
    coord_fixed(xlim=c(-.5,W-.5), ylim=c(H-.5,-.5), expand=FALSE) +
    overlay_first +
    theme_void() +
    theme(
      plot.background = element_rect(fill="white", colour=NA),
      legend.position = "right",
      legend.title = element_blank(),
      legend.justification = "center",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.text = element_text(size = 15)
    ) +
    guides(fill = guide_colorbar(
      barheight = grid::unit(0.85, "npc"),
      barwidth  = grid::unit(0.01, "npc"),
      ticks = TRUE
    ))
  
  
  # ------------------------------------------------------------
  # Combined layout
  #   - guide_area() gets the collected legend
  #   - spacer before guide_area makes the gap match the others
  # ------------------------------------------------------------
  combined <-
    p_image + plot_spacer() +
    p_salience + plot_spacer() +
    p_meaning + plot_spacer() +
    p_center + plot_spacer() +
    patchwork::guide_area() +
    plot_layout(
      ncol = 9,
      widths = c(1, 0.03, 1, 0.03, 1, 0.03, 1, 0.03, 0.08),
      guides = "collect"
    )
  
  combined
}
