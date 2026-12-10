# =====================================================================
#  HDAC inhibition, autophagy and ubiquitination in muscular dystrophy
#  Pastel schematic on a white background (ggplot2 + ragg)
#  Output: C:/Users/PARTHIB/Downloads/HDAC_muscular_dystrophy_schematic.png (+ .pdf)
#  Box sizes are measured from the text, so every box fits its label.
# =====================================================================

for (p in c("ggplot2", "ragg", "systemfonts"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)

out_dir <- Sys.getenv("DMD_OUT", "C:/Users/PARTHIB/Downloads")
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
add_text(70, 93.7, "How HDAC inhibition acts on autophagy and ubiquitin-dependent proteostasis in muscular dystrophy",
         14, "bold")
add_text(70, 91.2, "Dystrophin loss, HDAC hyperactivity and three routes of therapeutic HDAC inhibition   |   mainly Duchenne (mdx) and LGMD2D models",
         9.2, "italic", col = "#55627A")

# =====================================================================
#  PANEL A : HDACs and inhibitors
# =====================================================================
panel(1, 47, 32, 87.5, pal$blue, "A | HDACs and inhibitors")
vflow(list(
  list(label = "Class I: HDAC1 / HDAC2\nnuclear; HDAC2 hyperactive in mdx\nTSA, SAHA, MS275 (class I)", fill = pal$blue, link = "none"),
  list(label = "HDAC6 (class IIb)\ncytoplasmic; α-tubulin, MAFbx\nTubastatin A", fill = pal$lav, link = "none"),
  list(label = "HDAC4 (class IIa)\ncytoplasmic in dystrophic muscle\nmembrane repair; UPS, autophagy", fill = pal$mint, link = "none"),
  list(label = "Givinostat (ITF2357)\npan-HDAC inhibitor; phase 3\nin DMD (EPIDYS)", fill = pal$peach, link = "none")),
  16.5, 83.4, 28.8, gap = 2.0, pt = 8.8)

# =====================================================================
#  PANEL B : NO / HDAC2 / follistatin
# =====================================================================
panel(33.5, 47, 70, 87.5, pal$coral, "B | Axis 1: NO/HDAC2")
vflow(list(
  list(label = "HDAC inhibition\n(TSA, givinostat, MS275)", fill = pal$peach, link = "none"),
  list(label = "Dystrophin loss → NO ↓ →\nHDAC2 hyperactive (mdx)", fill = pal$coral, link = "inh"),
  list(label = "Follistatin repressed;\nmyogenic miRNAs, MyoD/MEF2 ↓", fill = pal$yel),
  list(label = "Regeneration ↓; fibrosis,\ninflammation ↑", fill = pal$pink),
  list(label = "In mdx: follistatin ↑, fibre size ↑,\nfibrosis ↓ 30–40 %; miR-449a-5p,\nmiR-92b-3p ↑ (givinostat)", fill = pal$green, link = "none", plain = TRUE)),
  51.75, 83.4, 33.4, gap = 2.2, pt = 8.8)

# =====================================================================
#  PANEL C : HDAC6 / microtubules / autophagy
# =====================================================================
panel(71.5, 47, 106, 87.5, pal$lav, "C | Axis 2: autophagy")
vflow(list(
  list(label = "HDAC6 inhibition (tubastatin A)", fill = pal$peach, link = "none", plain = TRUE),
  list(label = "mdx: HDAC6 ↑, acetyl-α-tubulin ↓\nmicrotubules disorganised", fill = pal$coral, link = "inh"),
  list(label = "Autophagic flux impaired", fill = pal$pink, plain = TRUE),
  list(label = "Acetyl-α-tubulin restored;\nautophagosome–lysosome fusion ↑;\nstrength ↑, atrophy ↓", fill = pal$green, link = "none"),
  list(label = "HDAC1/2 also control flux\n(double KO: degeneration)", fill = pal$blue, link = "none"),
  list(label = "Givinostat (LGMD2D): autophagy\nappears inhibited via HDAC6", fill = pal$yel, link = "none")),
  88.75, 83.4, 32.8, gap = 1.8, pt = 8.6)

# =====================================================================
#  PANEL D : ubiquitin-proteasome
# =====================================================================
panel(107.5, 47, 139, 87.5, pal$mint, "D | Axis 3: ubiquitin")
vflow(list(
  list(label = "HDAC6 inhibition / inactivation", fill = pal$peach, link = "none", plain = TRUE),
  list(label = "HDAC6 binds E3 ligase MAFbx\n(atrogin-1) and helps activate it", fill = pal$mint, link = "inh"),
  list(label = "Muscle wasting ↓\n(HDAC6 inactivation, mice)", fill = pal$green),
  list(label = "ZnF-UBP domain binds ubiquitin\nand misfolded proteins", fill = pal$blue, link = "none"),
  list(label = "Givinostat + bortezomib: α-SG fully\nrestored at membrane (LGMD2D\nmutant fibroblasts)", fill = pal$pink, link = "none"),
  list(label = "HDAC4: long-term loss impairs\nUPS and autophagy (denervation)", fill = pal$yel, link = "none")),
  123.25, 83.4, 29.8, gap = 1.5, pt = 8.5)

# =====================================================================
#  PANEL E : convergence
# =====================================================================
panel(1, 1, 75, 45, pal$yel, "E | Convergence on muscle structure and function")
e1 <- box("Epigenetic de-repression\n(follistatin ↑, miRNAs)", 13.5, 33.5, pal$green, pt = 9, face = c("bold", "plain"))
e2 <- box("Autophagic flux rescued\n(HDAC6i: tubulin, fusion)", 38, 33.5, pal$blue, pt = 9, face = c("bold", "plain"))
e3 <- box("Proteostasis modulated\n(MAFbx, proteasome)", 62.5, 33.5, pal$lav, pt = 9, face = c("bold", "plain"))
o1 <- box("Muscle structure\nfibre size ↑, fibrosis ↓, inflammation ↓", 20, 14.5, pal$yel, pt = 9, face = c("bold", "plain"))
o2 <- box("Muscle function\ngrip, treadmill ↑ (mdx); EPIDYS endpoint met", 56, 14.5, pal$green, pt = 9, face = c("bold", "plain"))
arr(e1$cx, e1$y0, 16, o1$y1); arr(e2$cx, e2$y0, 50, o2$y1); arr(e3$cx, e3$y0, 62, o2$y1)
add_text(38, 24.2, "axes overlap; causal links between them are not established", 8, "italic", "#55627A")
add_text(38, 5.0, "Mechanistic readouts are mostly from mdx and LGMD2D models", 8.4, "plain", INK)

# =====================================================================
#  PANEL F : clinic and caveats
# =====================================================================
panel(76.5, 1, 139, 45, pal$peach, "F | Clinical translation and caveats")
box(paste("Givinostat in DMD",
          "• Phase 1 (healthy males): transient ↓ pro-inflammatory cytokines",
          "• Phase 2 (20 ambulant boys): muscle ↑; fibrosis, necrosis, fat ↓",
          "• Phase 3 (EPIDYS): primary endpoint met; MRS fat fraction −2.92 %",
          "• Side effects: GI, thrombocytopenia, hypertriglyceridaemia", sep = "\n"),
    107.75, 32.2, pal$green, pt = 8.6, face = c("bold", rep("plain", 4)), align = "left")
box(paste("Caveats",
          "\u2022 Benefits arise without dystrophin or utrophin restoration",
          "\u2022 Autophagy effects are model-dependent: tubastatin A rescues flux",
          "    in mdx; givinostat appears to inhibit it in LGMD2D",
          "\u2022 Direct autophagy/proteasome readouts for TSA and givinostat",
          "    in DMD are limited",
          "\u2022 Class I inhibitors act mainly on proliferating progenitors",
          "    (TSA: myoblasts, not myotubes)", sep = "\n"),
    107.75, 13.4, pal$yel, pt = 8.6, face = c("bold", rep("plain", 7)), align = "left")

# =====================================================================
#  FOOTER
# =====================================================================
arr(2, -0.6, 7, -0.6); add_text(8, -0.6, "activation / flux", 8, hjust = 0)
inh(26, -0.6, 31, -0.6); add_text(32.5, -0.6, "inhibition", 8, hjust = 0)
add_text(1.5, -2.6,
         "Sources: Consalvi et al. 2011, Mol Med 17:457; Sandonà et al. 2023, Int J Mol Sci 24:4306; Aartsma-Rus, Front Cell Dev Biol (doi:10.3389/fcell.2024.1514898); Bertoldi et al. 2025, doi:10.1186/s13148-025-02031-7.",
         7.4, "plain", "#55627A", 0)
add_text(1.5, -3.8,
         "Simplified synthesis; arrows summarise effects reported in different models (mdx, LGMD2D, denervation), not a single linear pathway.",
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

png_file <- file.path(out_dir, "HDAC_muscular_dystrophy_schematic.png")
ragg::agg_png(png_file, width = W_IN, height = H_IN, units = "in", res = 300, background = "white")
print(p); invisible(dev.off())
pdf_file <- file.path(out_dir, "HDAC_muscular_dystrophy_schematic.pdf")
ggsave(pdf_file, p, width = W_IN, height = H_IN, device = cairo_pdf)
cat("Saved:\n ", png_file, "\n ", pdf_file, "\n")