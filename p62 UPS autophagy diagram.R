# =====================================================================
#  p62/SQSTM1 as a bridge between the UPS and autophagy
#  Redraws the crosstalk diagram with ggplot2 only (no other dependency)
#  Output: PNG (600 dpi), PDF (vector) and SVG (vector, if svglite exists)
#  Save location: C:/Users/PARTHIB/Downloads
# =====================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

out_dir <- "C:/Users/PARTHIB/Downloads"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---------------------------------------------------------------------
# 1. Palette
# ---------------------------------------------------------------------
col <- list(
  ups_fill  = "#4C8BD6", ups_line  = "#1F4E9C",
  p62_fill  = "#9B7BBF", p62_line  = "#6B3FA0",
  aut_fill  = "#6BAA5A", aut_line  = "#2E7D32",
  ora_fill  = "#F5993A", ora_dark  = "#D9641A", ora_light = "#FFC07A",
  agg_fill  = "#D6E8F8", agg_line  = "#2E6DB4", agg_text = "#1F3F7A",
  deg_fill  = "#F7DC6F", deg_line  = "#E3B82B", deg_text = "#566614",
  red       = "#E01B1B",
  grey      = "#777777", grey_text = "#555555", dark = "#1A1A1A"
)

# ---------------------------------------------------------------------
# 2. Geometry helpers
# ---------------------------------------------------------------------
ell <- function(cx, cy, a, b, n = 200) {
  t <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + a * cos(t), y = cy + b * sin(t))
}

rrect <- function(x0, x1, y0, y1, r = 0.2, n = 14) {
  th    <- seq(0, pi / 2, length.out = n)
  cx    <- c(x1 - r, x0 + r, x0 + r, x1 - r)
  cy    <- c(y1 - r, y1 - r, y0 + r, y0 + r)
  start <- c(0, pi / 2, pi, 3 * pi / 2)
  data.frame(
    x = unlist(lapply(1:4, function(i) cx[i] + r * cos(start[i] + th))),
    y = unlist(lapply(1:4, function(i) cy[i] + r * sin(start[i] + th)))
  )
}

bez <- function(p0, p1, p2, p3, n = 120) {
  t <- seq(0, 1, length.out = n)
  data.frame(
    x = (1 - t)^3 * p0[1] + 3 * (1 - t)^2 * t * p1[1] + 3 * (1 - t) * t^2 * p2[1] + t^3 * p3[1],
    y = (1 - t)^3 * p0[2] + 3 * (1 - t)^2 * t * p1[2] + 3 * (1 - t) * t^2 * p2[2] + t^3 * p3[2]
  )
}

blob <- function(cx, cy, r, seed) {
  set.seed(seed)
  t  <- seq(0, 2 * pi, length.out = 240)
  ph <- runif(3, 0, 2 * pi)
  rr <- r * (1 + 0.10 * sin(3 * t + ph[1]) + 0.07 * sin(5 * t + ph[2]) + 0.04 * sin(8 * t + ph[3]))
  data.frame(x = cx + rr * cos(t), y = cy + rr * sin(t))
}

arc_path <- function(cx, cy, r, a0 = 60, a1 = 300, n = 100) {
  t <- seq(a0, a1, length.out = n) * pi / 180
  data.frame(x = cx + r * cos(t), y = cy + r * sin(t))
}

arr_head <- function(len = 0.22, type = "closed") arrow(length = unit(len, "in"), type = type, angle = 25)


# Red inhibition arrow (line ending in a flat T-bar), as in the reference figure
inhibition_arrow <- function(x0, y0, x1, y1, colour = "#E01B1B",
                             lw = 3.2, bar_half = 0.30, bar_lw = 3.6) {
  d   <- c(x1 - x0, y1 - y0); d <- d / sqrt(sum(d^2))
  nrm <- c(-d[2], d[1]) * bar_half
  list(
    annotate("segment", x = x0, y = y0, xend = x1, yend = y1,
             colour = colour, linewidth = lw, lineend = "round"),
    annotate("segment", x = x1 + nrm[1], y = y1 + nrm[2],
             xend = x1 - nrm[1], yend = y1 - nrm[2],
             colour = colour, linewidth = bar_lw, lineend = "round")
  )
}

# ---------------------------------------------------------------------
# 3. Layer builders
# ---------------------------------------------------------------------
layers <- list()
add <- function(l) layers[[length(layers) + 1]] <<- l

poly <- function(d, fill, line, lw = 1, lty = "solid", alpha = 1) {
  add(geom_polygon(data = d, aes(x, y), fill = fill, colour = line,
                   linewidth = lw, linetype = lty, alpha = alpha))
}
txt <- function(x, y, label, colour = col$dark, size = 5, face = "bold",
                hjust = 0.5, lh = 0.95) {
  add(annotate("text", x = x, y = y, label = label, colour = colour, size = size,
               fontface = face, hjust = hjust, lineheight = lh))
}
seg <- function(x, y, xend, yend, colour, lw = 1.2, lty = "solid", head = NULL) {
  add(annotate("segment", x = x, y = y, xend = xend, yend = yend, colour = colour,
               linewidth = lw, linetype = lty, arrow = head, lineend = "butt"))
}
path <- function(d, colour, lw = 1.5, lty = "solid", head = NULL) {
  add(geom_path(data = d, aes(x, y), colour = colour, linewidth = lw,
                linetype = lty, arrow = head, lineend = "butt", linejoin = "mitre"))
}
dot <- function(x, y, fill, line = NA, size = 3, shape = 21, stroke = 0.4) {
  add(annotate("point", x = x, y = y, shape = shape, fill = fill, colour = line,
               size = size, stroke = stroke))
}

# ubiquitinated protein cluster (orange blob + speckles + Ub badges)
ub_cluster <- function(cx, cy, r = 0.5, seed = 1) {
  poly(blob(cx, cy, r, seed), col$ora_fill, col$ora_dark, 1.2)
  set.seed(seed + 100)
  n   <- 60
  ang <- runif(n, 0, 2 * pi); rad <- sqrt(runif(n)) * r * 0.82
  dot(cx + rad * cos(ang), cy + rad * sin(ang),
      fill = sample(c(col$ora_dark, col$ora_light), n, TRUE), size = 0.9, stroke = 0)
  ub_ang <- c(80, 40, 10, -75) * pi / 180
  ub_rad <- c(0.50, 0.62, 0.55, 0.50) * (r / 0.5)
  ux <- cx + ub_rad * cos(ub_ang); uy <- cy + ub_rad * sin(ub_ang)
  dot(ux, uy, fill = col$ora_fill, line = "white", size = 7, stroke = 0.8)
  add(annotate("text", x = ux, y = uy, label = "Ub", colour = "white",
               size = 2.6, fontface = "bold"))
}

# p62 adaptor network around a cluster
p62_net <- function(cx, cy, r = 0.8) {
  ang <- (seq(0, 360, length.out = 8)[-8] + 20) * pi / 180
  nx <- cx + r * cos(ang); ny <- cy + r * sin(ang)
  for (i in seq_along(nx)) {
    j <- if (i == length(nx)) 1 else i + 1
    seg(nx[i], ny[i], nx[j], ny[j], col$p62_fill, 0.8, "dashed")
    seg(nx[i], ny[i], cx + 0.3 * cos(ang[i]), cy + 0.3 * sin(ang[i]), col$p62_fill, 0.7, "dotted")
  }
  dot(nx, ny, fill = col$p62_fill, line = col$p62_line, size = 3.6, stroke = 0.6)
}

# ---------------------------------------------------------------------
# 4. Build the figure (canvas 14 x 11.3 units, origin bottom-left)
# ---------------------------------------------------------------------

## Title
txt(6.95, 10.9, "proteostasis crosstalk / compensation", col$grey_text, 6)

## Main nodes
poly(ell(1.47, 9.97, 0.97, 0.66), col$ups_fill, col$ups_line, 1.6)
txt(1.47, 9.97, "UPS", "white", 9.5)

poly(ell(7.10, 9.95, 1.55, 0.62), col$p62_fill, col$p62_line, 1.6)
txt(6.95, 10.05, "p62/SQSTM1", "white", 7.2)
seg(8.30, 9.90, 8.30, 10.30, "white", 1.6, head = arr_head(0.13, "open"))

poly(ell(12.48, 9.95, 1.38, 0.67), col$aut_fill, col$aut_line, 1.6)
txt(12.30, 9.95, "Autophagy", "white", 7.2)
seg(13.35, 9.78, 13.35, 10.22, "white", 1.6, head = arr_head(0.13, "open"))

## p62 domain key (rounded box)
poly(rrect(5.97, 8.73, 8.00, 9.60, 0.22), "white", col$p62_line, 1.6)
poly(rrect(6.10, 6.45, 9.01, 9.34, 0.05), col$p62_fill, col$p62_line, 1.1)
txt(6.72, 9.17, "UBA: binds\nubiquitinated cargo", col$dark, 4.1, hjust = 0)
poly(ell(6.28, 8.43, 0.14, 0.14), col$p62_fill, col$p62_line, 1.1)
txt(6.72, 8.43, "LIR: binds\nLC3/GABARAP", col$dark, 4.1, hjust = 0)

## Ubiquitinated-protein aggregation box
poly(rrect(4.57, 8.17, 5.95, 7.42, 0.25), col$agg_fill, col$agg_line, 1.8)
txt(6.37, 6.68, "Ubiquitinated-\nprotein\naggregation", col$agg_text, 6.6, lh = 0.92)

## Degradation node
poly(ell(6.72, 2.30, 1.75, 0.74), col$deg_fill, col$deg_line, 1.6)
txt(6.72, 2.30, "Ubiquitinated-\nprotein\ndegradation", col$deg_text, 6.6, lh = 0.92)

## Crosstalk (dashed grey) arrows
seg(5.55, 10.20, 2.65, 10.20, col$grey, 1.4, "dashed", arr_head(0.25))
seg(8.65, 10.20, 10.95, 10.20, col$grey, 1.4, "dashed", arr_head(0.25))

## p62 -> autophagy (selective autophagy)
seg(8.85, 9.72, 10.95, 9.72, col$aut_line, 1.8, head = arr_head(0.25))
txt(9.85, 9.18, "selective\nautophagy", col$aut_line, 4.6)

## Aggregation -> p62 (cargo recognition / recruitment)
seg(5.68, 7.50, 5.68, 8.05, col$aut_line, 1.8, head = arr_head(0.22))
txt(4.88, 8.45, "cargo recognition /\nrecruitment", col$aut_line, 4.6)

## Aggregation -> autophagy (autophagic clearance, dashed curve)
path(bez(c(8.35, 7.05), c(10.2, 7.4), c(11.2, 8.4), c(11.85, 9.12)),
     col$aut_line, 1.6, "dashed", arr_head(0.25))
txt(10.60, 7.27, "autophagic\nclearance", col$aut_line, 4.6)

## UPS -> degradation (blue) and autophagy -> degradation (green)
path(bez(c(1.45, 9.28), c(1.30, 4.00), c(2.20, 2.30), c(4.85, 2.30)),
     col$ups_line, 2.2, head = arr_head(0.28))
txt(1.02, 4.65, "proteasomal\ndegradation", col$ups_line, 4.8)

path(bez(c(12.50, 9.25), c(12.60, 4.00), c(11.00, 2.30), c(8.60, 2.30)),
     col$aut_line, 2.2, head = arr_head(0.28))
txt(12.92, 4.65, "lysosomal\ndegradation", col$aut_line, 4.8)

## ---- Inset: aggregate clearance sequence --------------------------
poly(rrect(2.53, 11.37, 2.98, 5.58, 0.35), "white", "#9A9A9A", 0.9, "dashed")
seg(4.60, 7.42, 3.60, 5.58, "#9A9A9A", 0.5)     # connector lines to inset
seg(8.17, 7.20, 10.80, 5.58, "#9A9A9A", 0.5)

# step 1: cluster
ub_cluster(3.33, 4.60, 0.50, seed = 3)
# step 2: cluster + p62 adaptors
ub_cluster(5.45, 4.60, 0.50, seed = 7); p62_net(5.45, 4.60, 0.82)
# step 3: engulfment by autophagosome
ub_cluster(8.05, 4.60, 0.50, seed = 11); p62_net(8.05, 4.60, 0.82)
path(arc_path(8.15, 4.60, 0.98), "#8CC66E", 4.5)
path(arc_path(8.15, 4.60, 0.98), col$aut_line, 1.0)
path(arc_path(8.15, 4.60, 0.88), col$aut_line, 1.0)
# step 4: autolysosome
poly(ell(10.35, 4.50, 0.83, 0.83), "#EEF7D9", col$aut_fill, 2.4)
poly(ell(10.35, 4.50, 0.72, 0.72), "#F6FBE8", "#9ACD7A", 0.9)
set.seed(21)
n <- 45; a <- runif(n, 0, 2 * pi); rr <- sqrt(runif(n)) * 0.60
dot(10.35 + rr * cos(a), 4.50 + rr * sin(a), fill = "#7DB960",
    size = runif(n, 0.6, 1.8), stroke = 0)

# grey arrows between steps
for (xs in list(c(4.00, 4.55), c(6.27, 6.80), c(8.82, 9.35)))
  seg(xs[1], 4.55, xs[2], 4.55, col$grey, 2.2, head = arr_head(0.2))

# step labels
txt(3.33, 3.30, "Ubiquitinated\nprotein cluster", col$dark, 3.7)
txt(5.45, 3.30, "p62/SQSTM1\nadaptor binding", col$dark, 3.7)
txt(7.92, 3.30, "engulfment by\nautophagosome", col$dark, 3.7)
txt(10.35, 3.30, "autolysosome\ndegradation", col$dark, 3.7)

## ---- Colour / symbol legend ---------------------------------------
poly(rrect(0.17, 13.87, 0.12, 1.12, 0.25), "white", "#9A9A9A", 1)

leg <- function(x, label1, label2, c1) {
  txt(x, 0.74, label1, c1, 4.4, hjust = 0)
  txt(x, 0.50, label2, col$dark, 4.4, hjust = 0)
}
poly(ell(0.68, 0.62, 0.22, 0.22), col$ora_fill, col$ora_dark, 1)
leg(1.10, "orange =", "ubiquitinated cargo", col$dark)
poly(rrect(3.46, 3.90, 0.40, 0.84, 0.08), col$ups_fill, col$ups_line, 1)
leg(4.12, "blue =", "UPS", col$ups_line)
poly(rrect(5.63, 6.07, 0.40, 0.84, 0.08), col$p62_fill, col$p62_line, 1)
leg(6.32, "purple =", "p62/SQSTM1", col$p62_line)
poly(rrect(8.28, 8.72, 0.40, 0.84, 0.08), col$aut_fill, col$aut_line, 1)
leg(8.97, "green =", "autophagy", col$aut_line)
seg(11.43, 0.62, 11.10, 0.62, col$grey, 1.6, "dashed", arr_head(0.14, "open"))
seg(11.10, 0.62, 11.75, 0.62, col$grey, 1.6, "dashed", arr_head(0.14, "open"))
leg(12.02, "dashed arrows =", "crosstalk", col$dark)

## ---- RED INHIBITION ARROW: UPS --| ubiquitinated-protein aggregation ----
## drawn last so it sits on top of every other layer
for (l in inhibition_arrow(x0 = 2.08, y0 = 9.30, x1 = 4.28, y1 = 7.17)) add(l)
txt(2.80, 7.70, "reduced\nUPS activity", col$red, 4.8)

# ---------------------------------------------------------------------
# 5. Assemble and export
# ---------------------------------------------------------------------
p <- ggplot() +
  layers +
  coord_fixed(xlim = c(0, 14), ylim = c(0, 11.3), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

f_png <- file.path(out_dir, "p62_UPS_autophagy_diagram_v2.png")
f_pdf <- file.path(out_dir, "p62_UPS_autophagy_diagram_v2.pdf")
f_svg <- file.path(out_dir, "p62_UPS_autophagy_diagram_v2.svg")

ggsave(f_png, p, width = 14, height = 11.3, dpi = 600, bg = "white")
ggsave(f_pdf, p, width = 14, height = 11.3, device = cairo_pdf)
if (requireNamespace("svglite", quietly = TRUE))
  ggsave(f_svg, p, width = 14, height = 11.3, device = svglite::svglite)

message("Saved to: ", out_dir)
print(p)

