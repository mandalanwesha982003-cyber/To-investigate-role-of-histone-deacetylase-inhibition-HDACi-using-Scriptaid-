# Percentage change and effect estimates for p62 and HDAC5 immunofluorescence
# Calculated from the group mean +/- SD values (ANOVA p from the original analysis)
#
# For each metric and comparison:
#   % change     = (mean_treatment - mean_reference) / mean_reference x 100
#   Difference   = mean_treatment - mean_reference
#   Cohen's d    = Difference / pooled SD, pooled SD = sqrt((SD1^2 + SD2^2) / 2)
#                  (equal group sizes assumed; |d| <0.2 negligible, 0.2-0.5 small,
#                   0.5-0.8 medium, >=0.8 large - Cohen 1988)
#   OPTIONAL: set n_per_group below to add 95% CIs (Welch CI for the difference,
#             Hedges' g with its 95% CI)
#
# Outputs (C:/Users/PARTHIB/Downloads):
#   IF_effect_estimates.xlsx  - full table + report-ready sentences
#   IF_percent_change.png     - figure of % change vs Control

# ---- 1. Packages ------------------------------------------------------------
for (p in c("openxlsx", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(openxlsx)
library(ggplot2)

out_dir <- "C:/Users/PARTHIB/Downloads"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Number of cells/fields analysed per group. Leave NA if unknown; set e.g.
# n_per_group <- c(Control = 10, Baf = 10, `Baf + Scriptaid` = 10) to add 95% CIs.
n_per_group <- NA

# ---- 2. Data (mean, SD per group; ANOVA p) -----------------------------------
dat <- data.frame(
  Marker = c(rep("p62", 3), rep("HDAC5", 3)),
  Metric = rep(c("Mean GFP intensity (a.u.)",
                 "Objects per nucleus",
                 "Area per nucleus (\u00b5m\u00b2)"), 2),
  Control_mean = c(27002, 6.0, 242, 35833, 9.1, 364),
  Control_sd   = c( 3586, 3.0, 107, 16136, 9.1, 363),
  Baf_mean     = c(28384, 5.1, 210, 28653, 4.3, 190),
  Baf_sd       = c(11268, 4.0, 147, 19701, 6.6, 289),
  BafScr_mean  = c(27201, 3.4, 157, 31704, 4.4, 202),
  BafScr_sd    = c(17462, 4.7, 217, 26946, 6.0, 244),
  ANOVA_p      = c(0.989, 0.733, 0.819, 0.920, 0.680, 0.747),
  stringsAsFactors = FALSE
)

# Comparisons: treatment vs reference
comparisons <- list(
  c(trt = "Baf",    ref = "Control", label = "Baf vs Control"),
  c(trt = "BafScr", ref = "Control", label = "Baf + Scriptaid vs Control"),
  c(trt = "BafScr", ref = "Baf",     label = "Baf + Scriptaid vs Baf")
)
grp_name <- c(Control = "Control", Baf = "Baf", BafScr = "Baf + Scriptaid")

# ---- 3. Effect estimates -----------------------------------------------------------
size_label <- function(d) {
  a <- abs(d)
  ifelse(a < 0.2, "negligible", ifelse(a < 0.5, "small", ifelse(a < 0.8, "medium", "large")))
}
have_n <- !all(is.na(n_per_group))

res <- do.call(rbind, lapply(comparisons, function(cmp) {
  m1 <- dat[[paste0(cmp["ref"], "_mean")]]; s1 <- dat[[paste0(cmp["ref"], "_sd")]]
  m2 <- dat[[paste0(cmp["trt"], "_mean")]]; s2 <- dat[[paste0(cmp["trt"], "_sd")]]
  diff   <- m2 - m1
  pct    <- diff / m1 * 100
  sd_p   <- sqrt((s1^2 + s2^2) / 2)
  d      <- diff / sd_p
  out <- data.frame(
    Marker = dat$Marker, Metric = dat$Metric, Comparison = cmp["label"],
    Reference_mean = m1, Treatment_mean = m2,
    Difference = diff, Percent_change = pct, Fold_change = m2 / m1,
    Cohens_d = d, Effect_size = size_label(d), ANOVA_p = dat$ANOVA_p,
    stringsAsFactors = FALSE, row.names = NULL
  )
  if (have_n) {
    n1 <- n_per_group[[grp_name[[cmp["ref"]]]]]; n2 <- n_per_group[[grp_name[[cmp["trt"]]]]]
    se  <- sqrt(s1^2 / n1 + s2^2 / n2)                                  # Welch
    df  <- se^4 / ((s1^2 / n1)^2 / (n1 - 1) + (s2^2 / n2)^2 / (n2 - 1))
    tq  <- qt(0.975, df)
    out$Diff_CI_low  <- diff - tq * se
    out$Diff_CI_high <- diff + tq * se
    out$Pct_CI_low   <- out$Diff_CI_low  / m1 * 100   # CI of difference scaled to the reference mean
    out$Pct_CI_high  <- out$Diff_CI_high / m1 * 100
    sp  <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / (n1 + n2 - 2))
    J   <- 1 - 3 / (4 * (n1 + n2) - 9)                                   # small-sample correction
    g   <- J * diff / sp
    seg <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2)))
    out$Hedges_g <- g; out$g_CI_low <- g - 1.96 * seg; out$g_CI_high <- g + 1.96 * seg
  }
  out
}))

# Report-ready sentence for each row
dirn <- ifelse(res$Percent_change >= 0, "increased", "decreased")
res$Report_sentence <- sprintf(
  "%s %s %s by %.1f%% with %s (%s; Cohen's d = %.2f, %s effect; one-way ANOVA p = %.3f).",
  res$Marker, tolower(sub(" \\(.*", "", res$Metric)), dirn, abs(res$Percent_change),
  sub(" vs ", " compared with ", res$Comparison),
  ifelse(abs(res$Difference) >= 100,
         sprintf("%s vs %s", formatC(res$Treatment_mean, format = "d", big.mark = ","),
                 formatC(res$Reference_mean, format = "d", big.mark = ",")),
         sprintf("%.1f vs %.1f", res$Treatment_mean, res$Reference_mean)),
  res$Cohens_d, res$Effect_size, res$ANOVA_p)

print(res[, c("Marker", "Metric", "Comparison", "Percent_change", "Cohens_d", "Effect_size")],
      digits = 3)

# ---- 4. Excel workbook ---------------------------------------------------------------
tab <- res
num_cols <- c("Difference", "Percent_change", "Fold_change", "Cohens_d")
tab[num_cols] <- lapply(tab[num_cols], round, 2)
names(tab) <- sub("Percent_change", "% change", names(tab))
names(tab) <- sub("Fold_change", "Ratio (treatment / reference)", names(tab))
names(tab) <- sub("Cohens_d", "Cohen's d", names(tab))
names(tab) <- sub("Effect_size", "Effect size", names(tab))
names(tab) <- sub("ANOVA_p", "ANOVA p", names(tab))
names(tab) <- gsub("_", " ", names(tab))

wb <- createWorkbook()
hdr  <- createStyle(textDecoration = "bold", halign = "center", valign = "center",
                    fgFill = "#DCE6F1", border = "TopBottomLeftRight",
                    borderColour = "grey60", wrapText = TRUE)
body <- createStyle(halign = "center", valign = "center", border = "TopBottomLeftRight",
                    borderColour = "grey60", wrapText = TRUE)
up   <- createStyle(fontColour = "#B2182B", textDecoration = "bold")
down <- createStyle(fontColour = "#2166AC", textDecoration = "bold")
note <- createStyle(textDecoration = "italic", fontSize = 9)

# Sheet 1: effect estimates
addWorksheet(wb, "Effect estimates", gridLines = FALSE)
writeData(wb, "Effect estimates",
          "Table: Percentage change and effect sizes for p62 and HDAC5 immunofluorescence",
          startRow = 1)
addStyle(wb, "Effect estimates", createStyle(textDecoration = "bold", fontSize = 12), 1, 1)
main <- tab[, setdiff(names(tab), "Report sentence")]
writeData(wb, "Effect estimates", main, startRow = 3, headerStyle = hdr)
rows <- 4:(3 + nrow(main))
addStyle(wb, "Effect estimates", body, rows = rows, cols = seq_along(main), gridExpand = TRUE)
pc <- which(names(main) == "% change")
for (i in seq_len(nrow(main))) {
  addStyle(wb, "Effect estimates", if (main[i, pc] >= 0) up else down,
           rows = 3 + i, cols = pc, stack = TRUE)
}
notes <- c(
  "% change = (treatment mean - reference mean) / reference mean x 100. Red = increase, blue = decrease.",
  "Cohen's d = difference / pooled SD, pooled SD = sqrt((SD1^2 + SD2^2)/2), equal group sizes assumed.",
  "Effect size: |d| < 0.2 negligible, 0.2-0.5 small, 0.5-0.8 medium, >= 0.8 large (Cohen, 1988).",
  "ANOVA p is the overall one-way ANOVA across the three groups, not a pairwise test.",
  if (have_n) "95% CIs: Welch CI for the difference; Hedges' g with its large-sample CI." else
    "95% confidence intervals need n per group: set n_per_group in the script to add them.")
writeData(wb, "Effect estimates", notes, startRow = max(rows) + 2)
addStyle(wb, "Effect estimates", note, rows = max(rows) + 2:(1 + length(notes)), cols = 1)
setColWidths(wb, "Effect estimates", cols = seq_along(main),
             widths = c(8, 26, 26, rep(13, length(main) - 3)))
setRowHeights(wb, "Effect estimates", rows = 3, heights = 32)
freezePane(wb, "Effect estimates", firstActiveRow = 4, firstActiveCol = 4)

# Sheet 2: report-ready sentences
addWorksheet(wb, "Report sentences", gridLines = FALSE)
writeData(wb, "Report sentences",
          data.frame(Marker = tab$Marker, Comparison = tab$Comparison,
                     Sentence = tab$`Report sentence`, check.names = FALSE),
          headerStyle = hdr)
setColWidths(wb, "Report sentences", cols = 1:3, widths = c(8, 26, 120))

out_xlsx <- file.path(out_dir, "IF_effect_estimates.xlsx")
saveWorkbook(wb, out_xlsx, overwrite = TRUE)
message("Saved: ", out_xlsx)

# ---- 5. Figure: % change vs Control ---------------------------------------------------
# Methods:
# 1. Took group mean and SD for each p62 and HDAC5 metric from the summary table.
# 2. % change = (treatment mean - Control mean) / Control mean x 100, for Baf and Baf + Scriptaid.
# 3. Cohen's d = difference / pooled SD (equal group sizes assumed), printed beside each point.
# 4. Error bars (only if n per group is set) are the Welch 95% CI of the difference, scaled to the Control mean.
fig <- res[grepl("vs Control", res$Comparison), ]
fig$Comparison <- factor(sub(" vs Control", "", fig$Comparison),
                         levels = c("Baf", "Baf + Scriptaid"))
fig$Metric <- factor(fig$Metric, levels = rev(unique(dat$Metric)))
fig$Marker <- factor(fig$Marker, levels = c("p62", "HDAC5"))
fig$lab <- sprintf("d = %.2f", fig$Cohens_d)

pd <- position_dodge(width = 0.6)
g <- ggplot(fig, aes(x = Percent_change, y = Metric, colour = Comparison)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4)
if (have_n) {
  g <- g + geom_errorbarh(aes(xmin = Pct_CI_low, xmax = Pct_CI_high),
                          height = 0.2, position = pd, linewidth = 0.5)
}
g <- g +
  geom_point(size = 2.6, position = pd) +
  geom_text(aes(label = lab), position = pd, vjust = -0.9, size = 2.6, show.legend = FALSE) +
  facet_wrap(~ Marker, ncol = 2) +
  scale_colour_manual(values = c("Baf" = "#E08A5C", "Baf + Scriptaid" = "#4A7FB5"), name = NULL) +
  scale_x_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = 0.12)) +
  labs(x = "Change vs Control (%)", y = NULL,
       caption = "d = Cohen's d vs Control; one-way ANOVA p > 0.68 for every metric") +
  theme_classic(base_size = 10) +
  theme(plot.background  = element_rect(fill = "white", colour = NA),
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold", size = 10, hjust = 0),
        axis.text        = element_text(colour = "black", size = 8),
        legend.position  = "top", legend.justification = "left",
        legend.text      = element_text(size = 9),
        plot.caption     = element_text(size = 8, colour = "grey30", hjust = 0),
        panel.spacing    = unit(1.2, "lines"))
print(g)

out_png <- file.path(out_dir, "IF_percent_change.png")
ggsave(out_png, g, width = 7.2, height = 3.6, dpi = 600, bg = "white")
message("Saved: ", out_png)