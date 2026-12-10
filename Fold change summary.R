# Fold-change summary table: combines the four per-gene fold-change files into one table
# Inputs : ulk1_log2fold_change.xlsx, lc3b_log2_fold_change.xlsx,
#          trim_63_log_2fold_change.xlsx, mstn_log2_fold_change.xlsx
#          (each: Sample | fold change | log 2 (fold change))
# Output : C:/Users/PARTHIB/Downloads/fold_change_summary.xlsx
#          Sheet "Summary"   - one row per gene, fold change and log2 FC for each treatment
#          Sheet "Long format" - one row per gene x treatment (handy for plotting / stats)

# ---- 1. Packages ------------------------------------------------------------
for (p in c("readxl", "openxlsx")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(readxl)
library(openxlsx)

# ---- 2. Paths ---------------------------------------------------------------
out_dir <- "C:/Users/PARTHIB/Downloads"
in_dir  <- out_dir                      # folder holding the four input files; change if needed

gene_files <- c(                        # gene name = file name (edit if your file names differ)
  "ULK1"   = "ulk1 log2(fold change).xlsx",
  "LC3B"   = "lc3b log2 (fold change).xlsx",
  "TRIM63" = "trim 63 log 2(fold change).xlsx",
  "MSTN"   = "mstn log2 (fold change).xlsx"
)

# ---- 3. Read and combine ------------------------------------------------------
long <- do.call(rbind, lapply(names(gene_files), function(g) {
  d <- read_excel(file.path(in_dir, gene_files[[g]]), sheet = 1)
  names(d)[1:3] <- c("Sample", "FoldChange", "Log2FC")
  data.frame(Gene = g,
             Sample = trimws(d$Sample),
             FoldChange = as.numeric(d$FoldChange),
             Log2FC = as.numeric(d$Log2FC),
             stringsAsFactors = FALSE)
}))

# Sanity check: log2 FC should equal log2(fold change)
mismatch <- abs(log2(long$FoldChange) - long$Log2FC) > 0.01
if (any(mismatch)) {
  warning("log2 FC does not match log2(fold change) for:\n",
          paste(long$Gene[mismatch], long$Sample[mismatch], collapse = "\n"))
} else message("Check passed: every log2 FC equals log2(fold change).")

samples <- unique(long$Sample)          # keeps the order used in the files (Control first)
genes   <- names(gene_files)
long$Regulation <- ifelse(long$Log2FC > 0, "Up", ifelse(long$Log2FC < 0, "Down", "-"))

# ---- 4. Build wide summary: one row per gene ----------------------------------
wide <- data.frame(Gene = genes, stringsAsFactors = FALSE)
for (s in samples) {
  sub <- long[long$Sample == s, ]
  wide[[paste0(s, "_FC")]]     <- round(sub$FoldChange[match(genes, sub$Gene)], 2)
  wide[[paste0(s, "_log2FC")]] <- round(sub$Log2FC[match(genes, sub$Gene)], 2)
}
print(wide)

# ---- 5. Write a formatted Excel workbook ------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "Summary", gridLines = FALSE)

hdr_style  <- createStyle(textDecoration = "bold", halign = "center", valign = "center",
                          fgFill = "#DCE6F1", border = "TopBottomLeftRight",
                          borderColour = "grey60", wrapText = TRUE)
sub_style  <- createStyle(textDecoration = "bold", halign = "center",
                          fgFill = "#F2F2F2", border = "TopBottomLeftRight",
                          borderColour = "grey60")
gene_style <- createStyle(textDecoration = "italic", halign = "left",
                          border = "TopBottomLeftRight", borderColour = "grey60")
num_style  <- createStyle(numFmt = "0.00", halign = "center",
                          border = "TopBottomLeftRight", borderColour = "grey60")
up_style   <- createStyle(fontColour = "#B2182B", textDecoration = "bold")   # log2FC > 0
down_style <- createStyle(fontColour = "#2166AC", textDecoration = "bold")   # log2FC < 0

# Row 1: title; Row 2: treatment names (merged over 2 columns); Row 3: FC / log2 FC
writeData(wb, "Summary", "Table: Fold change in gene expression relative to Control (DMSO)",
          startRow = 1, startCol = 1)
addStyle(wb, "Summary", createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)

writeData(wb, "Summary", "Gene", startRow = 2, startCol = 1)
mergeCells(wb, "Summary", cols = 1, rows = 2:3)
for (i in seq_along(samples)) {
  c1 <- 2 * i
  writeData(wb, "Summary", samples[i], startRow = 2, startCol = c1)
  mergeCells(wb, "Summary", cols = c1:(c1 + 1), rows = 2)
  writeData(wb, "Summary", t(c("Fold change", "log2 FC")), startRow = 3, startCol = c1,
            colNames = FALSE)
}
ncol_tab <- 1 + 2 * length(samples)
addStyle(wb, "Summary", hdr_style, rows = 2, cols = 1:ncol_tab, gridExpand = TRUE)
addStyle(wb, "Summary", hdr_style, rows = 3, cols = 1, gridExpand = TRUE)
addStyle(wb, "Summary", sub_style, rows = 3, cols = 2:ncol_tab, gridExpand = TRUE)

data_rows <- 4:(3 + nrow(wide))
writeData(wb, "Summary", wide, startRow = 4, startCol = 1, colNames = FALSE)
addStyle(wb, "Summary", gene_style, rows = data_rows, cols = 1, gridExpand = TRUE)
addStyle(wb, "Summary", num_style, rows = data_rows, cols = 2:ncol_tab, gridExpand = TRUE)

# Colour log2 FC values: red = up-regulated, blue = down-regulated
log2_cols <- seq(3, ncol_tab, by = 2)
for (cc in log2_cols) {
  for (r in seq_len(nrow(wide))) {
    v <- wide[r, cc]
    if (!is.na(v) && v > 0) addStyle(wb, "Summary", up_style,   rows = 3 + r, cols = cc, stack = TRUE)
    if (!is.na(v) && v < 0) addStyle(wb, "Summary", down_style, rows = 3 + r, cols = cc, stack = TRUE)
  }
}
writeData(wb, "Summary",
          "Fold change relative to Control (DMSO) = 1. log2 FC > 0 (red) = up-regulated; < 0 (blue) = down-regulated.",
          startRow = max(data_rows) + 2, startCol = 1)
addStyle(wb, "Summary", createStyle(textDecoration = "italic", fontSize = 9),
         rows = max(data_rows) + 2, cols = 1)
setColWidths(wb, "Summary", cols = 1, widths = 10)
setColWidths(wb, "Summary", cols = 2:ncol_tab, widths = 13)
setRowHeights(wb, "Summary", rows = 2, heights = 32)
freezePane(wb, "Summary", firstActiveRow = 4, firstActiveCol = 2)

# Second sheet: long format
addWorksheet(wb, "Long format")
long_out <- long
long_out$Gene   <- factor(long_out$Gene, levels = genes)
long_out$Sample <- factor(long_out$Sample, levels = samples)
long_out <- long_out[order(long_out$Gene, long_out$Sample), ]
long_out$FoldChange <- round(long_out$FoldChange, 3)
long_out$Log2FC     <- round(long_out$Log2FC, 3)
names(long_out) <- c("Gene", "Treatment", "Fold change", "log2 FC", "Regulation")
writeData(wb, "Long format", long_out, headerStyle = hdr_style)
setColWidths(wb, "Long format", cols = 1:5, widths = c(10, 26, 13, 10, 12))

out_file <- file.path(out_dir, "fold_change_summary.xlsx")
saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved: ", out_file)