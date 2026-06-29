# Schematic illustrating the vertex-margin concept.
# Two side-by-side panels:
#   (a) Robust U-shaped: axis well inside [tmin, tmax]  -> large margin
#   (b) Borderline U-shaped: axis near tmax             -> small margin
# This is a deterministic illustration; no data is plotted.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork)
})
setwd("/Users/yzjiang/Desktop/brain_pgene")
OUT_DIR <- "temporal_dynamic_expression/parameter_sensitivity"

tmin <- 0
tmax <- 1
t_grid <- seq(tmin - 0.15, tmax + 0.15, length.out = 300)

# Parabola helper: y = a*(t - axis)^2 + c
parabola <- function(t, axis, a = 4, c = 0) a * (t - axis)^2 + c

panel_a_axis <- 0.50    # vertex at midpoint -> margin = 0.5
panel_b_axis <- 0.93    # vertex near tmax   -> margin = 0.07

df_a <- tibble(t = t_grid, y = parabola(t_grid, panel_a_axis))
df_b <- tibble(t = t_grid, y = parabola(t_grid, panel_b_axis))

annot_layers <- function(axis_val, margin_val) {
  list(
    geom_vline(xintercept = c(tmin, tmax), linetype = "dashed",
               color = "grey40", linewidth = 0.4),
    geom_vline(xintercept = axis_val, color = "#3C5488",
               linewidth = 0.6),
    annotate("text", x = tmin,    y = 4.2, label = "t[min]",
             parse = TRUE, size = 3.2, color = "grey25", vjust = -0.3),
    annotate("text", x = tmax,    y = 4.2, label = "t[max]",
             parse = TRUE, size = 3.2, color = "grey25", vjust = -0.3),
    annotate("text", x = axis_val, y = 4.2, label = "axis",
             size = 3.2, color = "#3C5488", vjust = -0.3),
    # margin arrow: from axis to nearest boundary
    annotate("segment",
             x = axis_val, xend = if (axis_val - tmin <= tmax - axis_val) tmin else tmax,
             y = 0.45, yend = 0.45,
             arrow = arrow(ends = "both", length = unit(0.15, "cm")),
             color = "#E64B35", linewidth = 0.5),
    annotate("text",
             x = (axis_val + (if (axis_val - tmin <= tmax - axis_val) tmin else tmax))/2,
             y = 0.45, label = sprintf("margin = %.2f", margin_val),
             vjust = -0.5, size = 3.0, color = "#E64B35")
  )
}

p_a <- ggplot(df_a, aes(t, y)) +
  geom_line(linewidth = 0.9, color = "black") +
  annot_layers(panel_a_axis, 0.50) +
  coord_cartesian(xlim = c(tmin - 0.15, tmax + 0.15),
                  ylim = c(-0.2, 5.0), expand = FALSE) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  labs(x = expression(log[2]("age")), y = "Expression") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

p_b <- ggplot(df_b, aes(t, y)) +
  geom_line(linewidth = 0.9, color = "black") +
  annot_layers(panel_b_axis, 0.07) +
  coord_cartesian(xlim = c(tmin - 0.15, tmax + 0.15),
                  ylim = c(-0.2, 5.0), expand = FALSE) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  labs(x = expression(log[2]("age")), y = "Expression") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

p <- (p_a | p_b) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold"))
ggsave(file.path(OUT_DIR, "margin_schematic.pdf"), p,
       width = 9, height = 3.6)
cat("Saved:", file.path(OUT_DIR, "margin_schematic.pdf"), "\n")
