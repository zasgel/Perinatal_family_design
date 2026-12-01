library(data.table)
library(ggplot2)
library(gridExtra)

# ============================================================
# LOAD DATA
# ============================================================

ptdt <- fread("ptdt_POOLED_all_traits.txt")
within <- fread("within_siblings_results_summary_sorted.tsv")

# keep only proband results from ptdt
ptdt <- ptdt[, .(
  trait  = trait,
  mean   = proband_mean,
  se     = proband_se,
  pvalue = proband_pvalue
)]

# keep only PRS_within from within-sibling
within <- within[term == "PRS_within", .(
  trait  = trait,
  mean   = estimate,
  se     = std.error,
  pvalue = p.value
)]

# ============================================================
# SHARED TRAIT ORDER (by within-sibling p-value)
# ============================================================

trait_order <- within[order(pvalue), trait]

ptdt[,   trait := factor(trait, levels = trait_order)]
within[, trait := factor(trait, levels = trait_order)]

# ============================================================
# SIGNIFICANCE LABELS (raw p-value)
# ============================================================

sig_label <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
                ifelse(p < 0.05,  "*", "")))
}

ptdt[,   label := sig_label(pvalue)]
within[, label := sig_label(pvalue)]

# ============================================================
# SHARED X-AXIS LIMITS
# ============================================================

all_vals <- c(
  ptdt$mean   + 1.96 * ptdt$se,
  ptdt$mean   - 1.96 * ptdt$se,
  within$mean + 1.96 * within$se,
  within$mean - 1.96 * within$se
)
xlim <- c(min(all_vals) * 1.3, max(all_vals) * 1.3)

# ============================================================
# SHARED THEME
# ============================================================

base_theme <- theme_classic(base_size = 12) +
  theme(
    axis.title.x       = element_text(size = 11),
    axis.text.y        = element_text(size = 11, colour = "black"),
    axis.text.x        = element_text(size = 10),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
    plot.title         = element_text(size = 12, face = "bold", hjust = 0.5),
    legend.position    = "none"
  )

# ============================================================
# PANEL A — pTDT
# ============================================================

p_ptdt <- ggplot(ptdt, aes(x = mean, y = trait)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = mean - 1.96 * se, xmax = mean + 1.96 * se),
    height = 0.25, colour = "steelblue", linewidth = 0.7
  ) +
  geom_point(size = 3, colour = "steelblue") +
  geom_text(
    aes(x = mean + 1.96 * se + diff(xlim) * 0.04, label = label),
    size = 5, colour = "black", vjust = 0.75
  ) +
  scale_x_continuous(limits = xlim) +
  labs(
    title = "pTDT",
    x     = "pTDT mean (SD units)",
    y     = NULL
  ) +
  base_theme

# ============================================================
# PANEL B — Within-sibling
# ============================================================

p_within <- ggplot(within, aes(x = mean, y = trait)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = mean - 1.96 * se, xmax = mean + 1.96 * se),
    height = 0.25, colour = "darkorange", linewidth = 0.7
  ) +
  geom_point(size = 3, colour = "darkorange") +
  geom_text(
    aes(x = mean + 1.96 * se + diff(xlim) * 0.04, label = label),
    size = 5, colour = "black", vjust = 0.75
  ) +
  scale_x_continuous(limits = xlim) +
  labs(
    title = "Within-sibling",
    x     = "PRS within estimate (log-OR)",
    y     = NULL
  ) +
  base_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

# ============================================================
# COMBINE AND SAVE
# ============================================================

combined <- grid.arrange(
  p_ptdt, p_within,
  ncol   = 2,
  widths = c(1.4, 1)
)

ggsave(
  filename = "figure_ptdt_within_comparison.pdf",
  plot     = combined,
  width    = 9,
  height   = 4.5,
  device   = cairo_pdf
)

ggsave(
  filename = "figure_ptdt_within_comparison.png",
  plot     = combined,
  width    = 9,
  height   = 4.5,
  dpi      = 300
)

cat("Done. Files saved in working directory.\n")