library(readr)
library(dplyr)
library(ggplot2)
library(grid)

# change directory
# setwd("/Users/tipc/Lab/oroshigane/260319_CLR_raw/08_regression")
setwd("/Users/tipc/Lab/oroshigane/260319_CLR_raw/08_regression_p_fl")

# input
input_file <- "summary_coef.tsv"
df <- read_tsv(input_file, show_col_types = FALSE)

# drug label formatter
format_drug <- function(x) {
  x <- gsub("Five_FU", "5-FU", x)
  x <- gsub("S_1", "S-1", x)
  x <- gsub("_", "-", x)
  x
}

# prevalence_pre >= 0.5
df2 <- df %>%
  filter(prevalence_pre >= 0.5)

# top 10 |coef_ancova_delta|
top_df <- df2 %>%
  group_by(drug) %>%
  slice_max(order_by = abs(coef_ancova_delta), n = 10, with_ties = FALSE) %>%
  ungroup()

# drug order
drug_levels <- unique(top_df$drug)

# x scale for bar plot
max_abs <- max(abs(top_df$coef_ancova_delta), na.rm = TRUE)
pad <- max_abs * 0.18

# plotting data
plot_df <- top_df %>%
  mutate(
    drug = factor(drug, levels = drug_levels),
    drug_label = factor(
      format_drug(as.character(drug)),
      levels = format_drug(drug_levels)
    )
  ) %>%
  group_by(drug_label) %>%
  arrange(coef_ancova_delta, .by_group = TRUE) %>%
  mutate(
    taxon_f = paste(taxon, drug_label, sep = "___"),
    sig_label = case_when(
      is.na(p_fl_delta)  ~ "",
      p_fl_delta < 0.001 ~ "***",
      p_fl_delta < 0.01  ~ "**",
      p_fl_delta < 0.05  ~ "*",
      TRUE               ~ ""
      # is.na(p_ancova_delta)  ~ "",
      # p_ancova_delta < 0.001 ~ "***",
      # p_ancova_delta < 0.01  ~ "**",
      # p_ancova_delta < 0.05  ~ "*",
      # TRUE               ~ ""
    ),
    star_x = if_else(
      coef_ancova_delta >= 0,
      pmin(coef_ancova_delta + pad * 0.45, max_abs + pad * 0.85),
      pmax(coef_ancova_delta - pad * 0.45, -max_abs - pad * 0.85)
    ),
    star_hjust = if_else(coef_ancova_delta >= 0, 0, 1)
  ) %>%
  ungroup()

plot_df$taxon_f <- factor(plot_df$taxon_f, levels = unique(plot_df$taxon_f))

# -------------------------
# bar plot
# -------------------------
p_bar <- ggplot(plot_df, aes(x = coef_ancova_delta, y = taxon_f)) +
  geom_col(aes(fill = coef_ancova_delta), width = 0.7) +
  geom_text(
    data = subset(plot_df, sig_label != ""),
    aes(x = star_x, label = sig_label, hjust = star_hjust),
    color = "black",
    size = 3.2
  ) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey40") +
  ggh4x::facet_wrap2(
    ~ drug_label,
    ncol = 1,
    scales = "free_y",
    strip.position = "top",
    axes = "all"
  ) +
  scale_fill_gradient2(
    low = "darkcyan",
    mid = "white",
    high = "tomato",
    midpoint = 0,
    limits = c(-max_abs, max_abs),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(-max_abs - pad, max_abs + pad),
    expand = c(0, 0)
  ) +
  scale_y_discrete(
    labels = function(x) sub("___.*$", "", x)
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic() +
  theme(
    axis.line.y = element_blank(),
    axis.text.y = element_text(color = "black", size = 8),
    axis.text.x = element_text(color = "black", size = 8),
    axis.title.x = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(color = "black", size = 9, hjust = 0),
    panel.spacing.y = unit(0.25, "lines"),
    plot.margin = margin(5.5, 14, 5.5, 5.5)
  )

# output directory
dir.create("barplots_with_sig_by_drug", showWarnings = FALSE)

# save
pdf(
  file = file.path("barplots_with_sig_by_drug", "all_drugs_combined_simple.pdf"),
  width = 4,
  height = max(8, 0.38 * nlevels(plot_df$drug_label) * 10 / 2)
)
print(p_bar)
dev.off()

