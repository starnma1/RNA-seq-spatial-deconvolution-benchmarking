library(ggplot2)
library(tidyr)
library(dplyr)

plot_celltype_heatmaps <- function(coords, P, title = "Cell-type proportions") {
  coords_df <- as.data.frame(coords)
  if (!all(c("x", "y") %in% colnames(coords_df))) {
    stop("coords must contain 'x' and 'y' columns.")
  }
  
  # Align by rownames if both have them; otherwise assume matching row order
  if (!is.null(rownames(coords_df)) && !is.null(rownames(P))) {
    common <- intersect(rownames(coords_df), rownames(P))
    coords_df <- coords_df[common, c("x", "y"), drop = FALSE]
    P <- P[common, , drop = FALSE]
  } else {
    stopifnot(nrow(coords_df) == nrow(P))
    coords_df <- coords_df[, c("x", "y"), drop = FALSE]
  }
  
  df <- cbind(coords_df, as.data.frame(P, check.names = FALSE))
  df$spot_id <- rownames(P)
  
  df_long <- pivot_longer(
    df,
    cols = -c(x, y, spot_id),
    names_to = "cell_type",
    values_to = "proportion"
  )
  
  ggplot(df_long, aes(x = x, y = y, fill = proportion)) +
    geom_tile() +
    facet_wrap(~ cell_type) +
    coord_equal() +
    scale_y_reverse() +  # matches grid row depth if y increases downward
    scale_fill_viridis_c(limits = c(0, 1), na.value = "grey90") +
    labs(title = title, x = "x", y = "y", fill = "Proportion") +
    theme_minimal()
}



## example
baseline <- readRDS("data/GT/baseline_GT.rds")

p <- plot_celltype_heatmaps(baseline$coords, baseline$P, title = "Ground truth (baseline)")
print(p)



complex <- readRDS("data/GT/tumor_9ct_GT.rds")

p <- plot_celltype_heatmaps(complex$coords, complex$P, title = "Ground truth (complex)")
print(p)



