# Circular bar plot of high-weight variant and trait contributions.
# Adapted from gwas-partitioning/bnmf-clustering
# https://github.com/gwas-partitioning/bnmf-clustering

plot_circular_weights <- function(df, title, empty_bar = 1) {
  to_add <- data.frame(matrix(NA, empty_bar * nlevels(df$group), ncol(df)))
  colnames(to_add) <- colnames(df)
  to_add$group <- rep(levels(df$group), each = empty_bar)
  df <- rbind(df, to_add)
  df <- df %>% arrange(group)
  df$id <- seq_len(nrow(df))
  ymax <- max(df$weight, na.rm = TRUE)
  df$weight <- ifelse(df$group == "Neg_Trait", -df$weight, df$weight)

  # Rotate labels on the left half of the circle for readability.
  label_data <- df
  number_of_bar <- nrow(label_data)
  angle <- 90 - 360 * (label_data$id - 0.5) / number_of_bar
  label_data$hjust <- ifelse(angle < -90, 1, 0)
  label_data$angle <- ifelse(angle < -90, angle + 180, angle)

  ggplot(df, aes(x = as.factor(id), y = weight, fill = group)) +
    geom_bar(stat = "identity", alpha = 0.7, width = 0.8) +
    ylim(-20, ymax + 75) +
    theme_minimal() +
    theme(
      legend.position = "top",
      plot.title = element_text(hjust = 0.6, vjust = -30, face = "bold"),
      axis.text = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.margin = unit(rep(-1, 4), "cm")
    ) +
    scale_fill_manual("Legend", values = c(
      "Variant_fetal" = "#009E73",
      "Variant_same" = "#CC79A7",
      "Variant_opposite" = "#6A3D9A",
      "Variant_maternal" = "#E69F00",
      "Variant_unclassified" = "#999999",
      "Neg_Trait" = "#0072B2",
      "Pos_Trait" = "#E21313"
    )) +
    ggtitle(title) +
    coord_polar(clip = "off") +
    geom_text(
      data = label_data,
      aes(x = id, y = ifelse(weight > 0, weight + 5, 7),
          label = name, hjust = hjust,
          fontface = ifelse(grepl("^Variant", group), "italic", "plain")),
      color = "black", alpha = 0.7, size = 4,
      angle = label_data$angle, inherit.aes = FALSE
    )
}
