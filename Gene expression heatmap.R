# Gene expression heatmap: blue = lowest, white = middle (0, no change vs Control), red = highest
# Input : gene_expression_heatmap.xlsx (Gene column + one column per treatment)
# Output: C:/Users/PARTHIB/Downloads/gene_expression_heatmap.png

# ---- 1. Packages ------------------------------------------------------------
for (p in c("readxl", "ggplot2", "tidyr")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readxl)
library(ggplot2)
library(tidyr)

# ---- 2. Paths ---------------------------------------------------------------
out_dir    <- "C:/Users/PARTHIB/Downloads"
input_file <- "C:/Users/PARTHIB/Downloads/gene expression heatmap.xlsx"  # your data file
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 3. Read and reshape the data -------------------------------------------
dat <- read_excel(input_file, sheet = 1)
treatments <- setdiff(names(dat), "Gene")

long <- pivot_longer(dat, cols = all_of(treatments),
                     names_to = "Treatment", values_to = "Expression")
long$Treatment <- factor(long$Treatment, levels = treatments)   # keep spreadsheet column order
long$Gene      <- factor(long$Gene, levels = rev(dat$Gene))     # first gene at the top

# ---- 4. Colour scale ----------------------------------------------------------
# Lowest value = full blue, 0 (no change vs Control) = white, highest value = full red
lo  <- min(long$Expression, na.rm = TRUE)
hi  <- max(long$Expression, na.rm = TRUE)
mid <- 0
if (mid <= lo || mid >= hi) mid <- (lo + hi) / 2   # fallback if 0 is outside the data range

# Text colour: white on dark cells, black on light cells
long$txt_col <- ifelse(long$Expression > 0.7 * hi | long$Expression < 0.7 * lo,
                       "white", "black")

# ---- 5. Plot ----------------------------------------------------------------
p <- ggplot(long, aes(x = Treatment, y = Gene, fill = Expression)) +
  geom_tile(colour = "grey70", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Expression), colour = txt_col), size = 3.6) +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#2166AC", "white", "#B2182B"),
    values  = scales::rescale(c(lo, mid, hi)),
    limits  = c(lo, hi),
    name    = "Relative\nexpression\n(vs Control)"
  ) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    plot.background  = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 30, hjust = 0, vjust = 0, colour = "black"),
    axis.text.y      = element_text(face = "italic", colour = "black"),
    legend.title     = element_text(size = 10),
    legend.key.height = unit(1.2, "cm"),
    plot.margin      = margin(10, 25, 10, 10)
  ) +
  coord_fixed()

print(p)

# ---- 6. Save ------------------------------------------------------------------
ggsave(file.path(out_dir, "gene_expression_heatmap.png"), p,
       width = 7, height = 5, dpi = 600, bg = "white")

message("Saved heatmap to: ", out_dir)