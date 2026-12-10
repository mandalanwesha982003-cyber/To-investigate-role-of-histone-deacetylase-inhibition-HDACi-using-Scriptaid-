# Coefficient of variation (CV%) table for p62 and HDAC5 immunofluorescence metrics
# CV% = (SD / mean) x 100, calculated from the mean +/- SD values for each group
# Output: C:/Users/PARTHIB/Downloads/IF_CV_percent_table.xlsx

# ---- 1. Packages ------------------------------------------------------------
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
library(openxlsx)

out_dir <- "C:/Users/PARTHIB/Downloads"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 2. Data (mean and SD per group, ANOVA p) ---------------------------------
groups <- c("Control", "Baf", "Baf + Scriptaid")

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

# ---- 3. CV% -------------------------------------------------------------------
cv <- function(sd, mean) round(sd / mean * 100, 1)
dat$Control_CV <- cv(dat$Control_sd, dat$Control_mean)
dat$Baf_CV     <- cv(dat$Baf_sd,     dat$Baf_mean)
dat$BafScr_CV  <- cv(dat$BafScr_sd,  dat$BafScr_mean)

# Formatted "mean +/- SD" text (thousands separator for intensities)
fmt <- function(m, s) {
  mapply(function(mi, si) {
    d <- if (mi < 20) 1 else 0          # 1 decimal for small counts, none otherwise
    paste0(formatC(mi, format = "f", digits = d, big.mark = ","), " \u00b1 ",
           formatC(si, format = "f", digits = d, big.mark = ","))
  }, m, s)
}

tab <- data.frame(
  Marker = dat$Marker,
  Metric = dat$Metric,
  `Control mean ± SD`         = fmt(dat$Control_mean, dat$Control_sd),
  `Control CV%`               = dat$Control_CV,
  `Baf mean ± SD`             = fmt(dat$Baf_mean, dat$Baf_sd),
  `Baf CV%`                   = dat$Baf_CV,
  `Baf + Scriptaid mean ± SD` = fmt(dat$BafScr_mean, dat$BafScr_sd),
  `Baf + Scriptaid CV%`       = dat$BafScr_CV,
  `ANOVA p`                   = dat$ANOVA_p,
  check.names = FALSE, stringsAsFactors = FALSE
)
print(tab)

# ---- 4. Write formatted Excel table ---------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "CV table", gridLines = FALSE)

title <- "Table: Coefficient of variation (CV%) of p62 and HDAC5 immunofluorescence metrics"
writeData(wb, "CV table", title, startRow = 1, startCol = 1)
addStyle(wb, "CV table", createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)

hdr  <- createStyle(textDecoration = "bold", halign = "center", valign = "center",
                    fgFill = "#DCE6F1", border = "TopBottomLeftRight",
                    borderColour = "grey60", wrapText = TRUE)
body <- createStyle(halign = "center", valign = "center",
                    border = "TopBottomLeftRight", borderColour = "grey60")
cvst <- createStyle(halign = "center", numFmt = "0.0", fgFill = "#FFF2CC",
                    border = "TopBottomLeftRight", borderColour = "grey60",
                    textDecoration = "bold")
pst  <- createStyle(halign = "center", numFmt = "0.000",
                    border = "TopBottomLeftRight", borderColour = "grey60")
mk   <- createStyle(textDecoration = "bold", halign = "left", valign = "center",
                    border = "TopBottomLeftRight", borderColour = "grey60")

writeData(wb, "CV table", tab, startRow = 3, startCol = 1, headerStyle = hdr)
rows <- 4:(3 + nrow(tab))
addStyle(wb, "CV table", body, rows = rows, cols = 1:ncol(tab), gridExpand = TRUE)
addStyle(wb, "CV table", mk,   rows = rows, cols = 1, gridExpand = TRUE)
addStyle(wb, "CV table", cvst, rows = rows, cols = c(4, 6, 8), gridExpand = TRUE)
addStyle(wb, "CV table", pst,  rows = rows, cols = 9, gridExpand = TRUE)

# Merge the marker name over its three rows
mergeCells(wb, "CV table", cols = 1, rows = 4:6)
mergeCells(wb, "CV table", cols = 1, rows = 7:9)

writeData(wb, "CV table",
          "CV% = (SD / mean) \u00d7 100. Values are mean \u00b1 SD; p from one-way ANOVA across the three groups.",
          startRow = max(rows) + 2, startCol = 1)
addStyle(wb, "CV table", createStyle(textDecoration = "italic", fontSize = 9),
         rows = max(rows) + 2, cols = 1)

setColWidths(wb, "CV table", cols = 1:9,
             widths = c(9, 27, 20, 11, 20, 11, 22, 13, 10))
setRowHeights(wb, "CV table", rows = 3, heights = 32)

out_file <- file.path(out_dir, "IF_CV_percent_table.xlsx")
saveWorkbook(wb, out_file, overwrite = TRUE)
message("Saved: ", out_file)