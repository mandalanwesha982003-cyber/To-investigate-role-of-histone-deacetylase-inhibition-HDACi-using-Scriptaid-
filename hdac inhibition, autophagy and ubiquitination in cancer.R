# =====================================================================
#  HDAC inhibition, autophagy and ubiquitination in cancer
#  Pastel schematic on a white background (ggplot2 + ragg)
#  Output: C:/Users/PARTHIB/Downloads/HDAC_autophagy_ubiquitin_schematic.png (+ .pdf)
#  Box sizes are measured from the text, so every box fits its label.
# =====================================================================

for (p in c("ggplot2", "ragg", "systemfonts"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)

out_dir <- Sys.getenv("HDAC_OUT", "C:/Users/PARTHIB/Downloads")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

FAM <- "sans"
INK <- "#2F3A4A"; LINE <- "#5C7BA6"; RED <- "#D9778F"
pal <- list(                       # soft pastels, a touch deeper: c(fill, border)
  mint  = c("#BDE8D6", "#7FC6AB"), lav   = c("#D2C8F0", "#A494DA"),
  yel   = c("#FBE8A6", "#DDBE5E"), pink  = c("#F8C8DA", "#E593B5"),
  blue  = c("#C0DFF6", "#7FB6E0"), peach = c("#FBD4B6", "#E8A877"),
  green = c("#C9EBC2", "#86CC7F"), coral = c("#F8C4C0", "#E58F8A"),
  grey  = c("#F4F5F9", "#C9CFDD"))

# ---- canvas: 140 x 101 units = 14 x 10.1 in, so 1 unit = 7.2 pt ------
W_IN <- 14; H_IN <- 10.2; XL <- c(0, 140); YL <- c(-5, 97)

# ---- accumulators ----------------------------------------------------
P <- list(); TX <- list(); AR <- list(); SG <- list(); PT <- list(); pid <- 0
add_poly <- function(x, y, fill, col, lw = 0.35) {
  pid <<- pid + 1
  P[[length(P) + 1]] <<- data.frame(x = x, y = y, id = pid, fill = fill, col = col, lw = lw)
}
add_text <- function(x, y, label, pt = 9, face = "plain", col = INK, hjust = 0.5)
  TX[[length(TX) + 1]] <<- data.frame(x = x, y = y, label = label, size = pt / .pt,
                                      face = face, col = col, hjust = hjust)
seg <- function(x, y, xe, ye, col = LINE, lw = 0.5)
  SG[[length(SG) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw)
arr <- function(x, y, xe, ye, col = LINE, lw = 0.5)
  AR[[length(AR) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw)
inh <- function(x, y, xe, ye, col = RED) {          # inhibition: line + T-bar
  seg(x, y, xe, ye, col, 0.6)
  d <- c(xe - x, ye - y); d <- d / sqrt(sum(d^2)); n <- c(-d[2], d[1])
  seg(xe + n[1] * 1.2, ye + n[2] * 1.2, xe - n[1] * 1.2, ye - n[2] * 1.2, col, 0.9)
}
dot <- function(x, y, fill, col = NA, size = 2.2)
  PT[[length(PT) + 1]] <<- data.frame(x = x, y = y, fill = fill, col = col, size = size)

rr_pts <- function(x0, y0, x1, y1, r = 1, n = 8) {
  r <- min(r, (x1 - x0) / 2, (y1 - y0) / 2); a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r)
  st <- c(0, pi / 2, pi, 3 * pi / 2); xs <- ys <- numeric(0)
  for (k in 1:4) { th <- st[k] + a; xs <- c(xs, cx[k] + r * cos(th)); ys <- c(ys, cy[k] + r * sin(th)) }
  list(x = xs, y = ys)
}
rrect <- function(x0, y0, x1, y1, pc, r = 1, lw = 0.35, shadow = TRUE) {
  if (shadow) { q <- rr_pts(x0 + 0.3, y0 - 0.3, x1 + 0.3, y1 - 0.3, r); add_poly(q$x, q$y, "#00000010", NA, 0) }
  p <- rr_pts(x0, y0, x1, y1, r); add_poly(p$x, p$y, pc[1], pc[2], max(lw, 0.6))
}
circle <- function(cx, cy, r, pc, lw = 0.6) {
  t <- seq(0, 2 * pi, length.out = 60); add_poly(cx + r * cos(t), cy + r * sin(t), pc[1], pc[2], lw)
}

# text width in plot units (1 unit = 7.2 pt)
tw <- function(s, pt, face = "plain") {
  r <- systemfonts::shape_string(s, family = FAM, italic = face == "italic",
                                 weight = if (face == "bold") "bold" else "normal", size = pt, res = 72)
  as.numeric(r$metrics$width) / 7.2 * 1.03
}

# box sized to its text; returns edges for connectors
box <- function(label, cx, cy, pc, pt = 9, face = "plain", w = NULL, padx = 1.3,
                pady = 0.8, align = "center", lh = 1.2, r = 0.9, lw = 0.35, col = INK) {
  L <- strsplit(label, "\n", fixed = TRUE)[[1]]; n <- length(L)
  face <- rep(face, length.out = n)
  wid <- max(unlist(Map(tw, L, pt, face)))
  W <- if (is.null(w)) wid + 2 * padx else w
  pitch <- pt * lh / 7.2; H <- n * pitch + 2 * pady - 0.3
  rrect(cx - W / 2, cy - H / 2, cx + W / 2, cy + H / 2, pc, r, lw)
  ys <- cy + ((n - 1) / 2 - (0:(n - 1))) * pitch
  for (i in 1:n)
    add_text(if (align == "center") cx else cx - W / 2 + padx, ys[i], L[i], pt, face[i], col,
             if (align == "center") 0.5 else 0)
  invisible(list(cx = cx, cy = cy, W = W, H = H, x0 = cx - W / 2, x1 = cx + W / 2,
                 y0 = cy - H / 2, y1 = cy + H / 2))
}
boxw <- function(label, pt = 9, face = "plain", padx = 1.3) {   # width a box would need
  L <- strsplit(label, "\n", fixed = TRUE)[[1]]; face <- rep(face, length.out = length(L))
  max(unlist(Map(tw, L, pt, face))) + 2 * padx
}
panel <- function(x0, y0, x1, y1, pc, title) {
  rrect(x0, y0, x1, y1, c("#FFFFFF", pc[2]), 1.6, 1.0, shadow = FALSE)
  w <- tw(title, 10.5, "bold") + 2.6
  rrect(x0 + 0.8, y1 - 3.7, x0 + 0.8 + w, y1 - 0.5, c(pc[1], pc[2]), 1.2, 0.5, shadow = FALSE)
  add_text(x0 + 2.1, y1 - 2.1, title, 10.5, "bold", INK, 0)
}

# =====================================================================
#  helpers for vertical flows
# =====================================================================
vflow <- function(items, cx, ytop, w, gap = 1.6, pt = 8.2) {
  cur <- ytop; prev <- NULL; res <- list()
  for (it in items) {
    n <- length(strsplit(it$label, "\n", fixed = TRUE)[[1]])
    H <- n * pt * 1.2 / 7.2 + 1.3; cy <- cur - H / 2
    fc <- c("bold", rep("plain", max(n - 1, 0)))
    if (isTRUE(it$plain)) fc <- rep("plain", n)
    if (isTRUE(it$italic)) fc <- rep("italic", n)
    b <- box(it$label, cx, cy, it$fill, pt = pt, face = fc, w = min(w, boxw(it$label, pt, fc) + 1), lw = 0.4)
    if (!is.null(prev) && !identical(it$link, "none")) {
      if (identical(it$link, "inh")) inh(cx, prev$y0, cx, b$y1 + 0.1) else arr(cx, prev$y0, cx, b$y1)
    }
    prev <- b; cur <- cur - H - gap; res[[length(res) + 1]] <- b
  }
  res
}

# =====================================================================
#  TITLE BAR
# =====================================================================
rrect(1, 89.8, 139, 96, c("#ECE8FA", "#C3B8EA"), 1.5, 1.2)
add_text(70, 93.7, "How HDAC inhibition reshapes autophagy and ubiquitin-dependent protein turnover in cancer",
         14.5, "bold")
add_text(70, 91.2, "Three mechanistic axes: HDAC1/2 transcriptional control   |   mTOR/ULK1 and p53 signalling   |   HDAC6 and the ubiquitin route",
         9.2, "italic", col = "#55627A")

# =====================================================================
#  PANEL A : isoforms and inhibitors
# =====================================================================
panel(1, 47, 32, 87.5, pal$blue, "A | HDACs and inhibitors")
vflow(list(
  list(label = "Class I: HDAC1 / HDAC2\nnuclear, histone H3K9 targets\nRomidepsin (FK228; HDAC1)\nCAY10683 (HDAC2)", fill = pal$blue, link = "none"),
  list(label = "Class IIb: HDAC6\ncytoplasmic: α-tubulin K40,\nHSP90, cortactin, ubiquitin\nTubastatin A, ricolinostat,\nC1A, J22352", fill = pal$lav, link = "none"),
  list(label = "Pan-HDAC inhibitors\nSAHA (vorinostat), TSA,\npanobinostat (LBH589)", fill = pal$peach, link = "none")),
  16.5, 83.2, 28.6, gap = 2.6, pt = 9.2)

# =====================================================================
#  PANEL B : HDAC2 -> LAPTM4B axis
# =====================================================================
panel(33.5, 47, 70, 87.5, pal$coral, "B | Axis 1: HDAC2 → LAPTM4B")
vflow(list(
  list(label = "CAY10683 (HDAC2 inhibitor)", fill = pal$peach, link = "none", plain = TRUE),
  list(label = "HDAC2 ↑ in HCC\nindependent poor prognosis (HR 1.43)", fill = pal$coral, link = "inh"),
  list(label = "Binds LAPTM4B promoter\n(4 sites; ChIP, luciferase)", fill = pal$yel),
  list(label = "LAPTM4B ↑ → ATG3/5/7, Beclin-1,\nLC3-II ↑, p62 ↓ (autophagy ↑)", fill = pal$green),
  list(label = "Proliferation, colonies,\nxenograft growth ↑", fill = pal$pink),
  list(label = "Inhibitor in vivo: tumour volume\n−31 % (LM3), −82 % (HDAC2-high);\nLAPTM4B, autophagy markers ↓", fill = pal$yel, link = "none", plain = TRUE)),
  51.75, 83.4, 33.4, gap = 2.0, pt = 9)

# =====================================================================
#  PANEL C : mTOR / ULK1 / p53
# =====================================================================
panel(71.5, 47, 106, 87.5, pal$lav, "C | Axis 2: mTOR/ULK1 and p53")
vflow(list(
  list(label = "SAHA, panobinostat, FK228", fill = pal$peach, link = "none", plain = TRUE),
  list(label = "mTOR inactivation\n(Akt, TSC2 involved)", fill = pal$lav, link = "inh"),
  list(label = "ULK1 complex released", fill = pal$yel, link = "inh", plain = TRUE),
  list(label = "Beclin-1/ATG7-dependent\nautophagosome formation", fill = pal$green),
  list(label = "p53 switch: nuclear p53 → TSC2, AMPK,\nsestrins, DRAM (autophagy ↑);\ncytoplasmic p53 binds Beclin-1\n(its ubiquitination)", fill = pal$pink, link = "none"),
  list(label = "Resistance: constitutive PI3K/Akt,\nPTEN loss, Bcl-2 overexpression", fill = pal$coral, link = "none")),
  88.75, 83.4, 32.8, gap = 2.0, pt = 9)

# =====================================================================
#  PANEL D : HDAC6 and ubiquitin
# =====================================================================
panel(107.5, 47, 139, 87.5, pal$mint, "D | Axis 3: HDAC6, ubiquitin")
vflow(list(
  list(label = "HDAC6 inhibition\n(tubastatin A, ricolinostat, C1A)", fill = pal$peach, link = "none"),
  list(label = "HDAC6: ZnF-UBP binds poly-Ub\nproteins; aggresome at MTOC", fill = pal$mint, link = "inh"),
  list(label = "Cortactin/F-actin: fusion blocked;\nLC3-II and p62 accumulate", fill = pal$coral),
  list(label = "HSP90 hyperacetylated → mutant\np53 released → MDM2/CHIP\nubiquitination, proteasome", fill = pal$pink, link = "none"),
  list(label = "Ub–autophagy turnover impaired;\nUPR pro-apoptotic signals ↑\n(tubastatin A + temozolomide)", fill = pal$green, link = "none")),
  123.25, 83.4, 29.8, gap = 2.0, pt = 8.8)

# =====================================================================
#  PANEL E : convergence on autophagic flux
# =====================================================================
panel(1, 1, 75, 45, pal$yel, "E | Convergence: HDAC inhibition shifts autophagic flux")
e1 <- box("Autophagy induced\n(mTOR ↓/ULK1, ATG genes)", 13.5, 33.5, pal$green, pt = 9.4, face = c("bold", "plain"))
e2 <- box("Flux blocked\n(HDAC6: fusion; p62 ↑)", 38, 33.5, pal$coral, pt = 9.4, face = c("bold", "plain"))
e3 <- box("Autophagy suppressed\n(HDAC2/LAPTM4B loss)", 62.5, 33.5, pal$blue, pt = 9.4, face = c("bold", "plain"))
o1 <- box("Cytoprotective autophagy\nsurvival, therapy resistance", 20, 14.5, pal$yel, pt = 9.4, face = c("bold", "plain"))
o2 <- box("Cytotoxic outcome\napoptosis, impaired growth", 56, 14.5, pal$green, pt = 9.4, face = c("bold", "plain"))
arr(e1$cx, e1$y0, 16, o1$y1); arr(e2$cx, e2$y0, 50, o2$y1); arr(e3$cx, e3$y0, 62, o2$y1)
add_text(38, 24.2, "direction depends on context, isoform and p53 status", 8.2, "italic", "#55627A")
add_text(38, 5.0, "Autophagy inhibitors (chloroquine) can re-sensitise cells where autophagy is protective", 8.6, "plain", INK)

# =====================================================================
#  PANEL F : combinations and caveats
# =====================================================================
panel(76.5, 1, 139, 45, pal$peach, "F | Combination strategies and caveats")
box(paste("Combinations reported in the reviews",
          "• HDACi + chloroquine: overcame ROS-mediated autophagic\n    survival (AML1-ETO cells)",
          "• Tubastatin A + temozolomide: synergy in glioma cells",
          "• Ricolinostat + lenalidomide/dexamethasone: phase Ib, relapsed myeloma", sep = "\n"),
    107.75, 29.5, pal$green, pt = 9.2, face = c("bold", rep("plain", 4)), align = "left")
box(paste("Caveats",
          "• HDAC6 inhibitors: limited single-agent clinical activity",
          "• Reviews disagree on whether HDAC6 inhibition induces or blocks autophagy",
          "• HDAC2–LAPTM4B data come from HCC models; ubiquitination was not tested there",
          "• How HDAC2 activates transcription remains unexplained", sep = "\n"),
    107.75, 11.8, pal$yel, pt = 9.2, face = c("bold", rep("plain", 4)), align = "left")

# =====================================================================
#  FOOTER
# =====================================================================
arr(2, -0.6, 7, -0.6); add_text(8, -0.6, "activation / flux", 8, hjust = 0)
inh(26, -0.6, 31, -0.6); add_text(32.5, -0.6, "inhibition", 8, hjust = 0)
add_text(1.5, -2.6,
         "Sources: Wang et al. 2024, Cell Death Dis (doi:10.1038/s41419-024-06981-3); Mrakovcic et al. 2017, Int J Mol Sci 18:1883; Mrakovcic & Fröhlich 2020, Cancers 12:109; Passaro et al. 2021, Cancers 13:6280.",
         7.6, "plain", "#55627A", 0)
add_text(1.5, -3.8,
         "Figure is a simplified synthesis of these sources; arrows summarise reported effects in different cell models, not a single pathway.",
         7.6, "italic", "#55627A", 0)

# =====================================================================
#  ASSEMBLE AND SAVE
# =====================================================================
bind <- function(l) do.call(rbind, l)
Pd <- bind(P); Td <- bind(TX); Ad <- bind(AR); Sd <- bind(SG); Pt <- if (length(PT)) bind(PT) else data.frame(x = -50, y = -50, fill = "white", col = "white", size = 1)

p <- ggplot() +
  geom_polygon(data = Pd, aes(x, y, group = id, fill = fill, colour = col, linewidth = lw), na.value = NA) +
  geom_segment(data = Sd, aes(x = x, y = y, xend = xe, yend = ye, colour = col, linewidth = lw),
               lineend = "round") +
  geom_segment(data = Ad, aes(x = x, y = y, xend = xe, yend = ye, colour = col, linewidth = lw),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), lineend = "round",
               linejoin = "mitre") +
  geom_point(data = Pt, aes(x, y, fill = fill, colour = col, size = size), shape = 21, stroke = 0.3) +
  geom_text(data = Td, aes(x, y, label = label, size = size, fontface = face, colour = col, hjust = hjust),
            family = FAM, vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_size_identity() + scale_linewidth_identity() +
  coord_fixed(xlim = XL, ylim = YL, expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

png_file <- file.path(out_dir, "HDAC_autophagy_ubiquitin_schematic.png")
ragg::agg_png(png_file, width = W_IN, height = H_IN, units = "in", res = 300, background = "white")
print(p); invisible(dev.off())
pdf_file <- file.path(out_dir, "HDAC_autophagy_ubiquitin_schematic.pdf")
ggsave(pdf_file, p, width = W_IN, height = H_IN, device = cairo_pdf)
cat("Saved:\n ", png_file, "\n ", pdf_file, "\n")