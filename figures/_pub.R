## Shared publication settings — sourced by every panel script.
##
## Rendering backend: png(type = "cairo") at 600 dpi, and, when PETAL_PDF is
## set, cairo_pdf(family = "Arial") alongside it. cairo_pdf embeds Arial as a
## subset TrueType font, which stays editable as text in Illustrator; use it
## when a panel has to be reworked for submission.
##
## Numbers are never changed here, only how they are drawn.

## Repository root: $PETAL_ROOT if set, else the parent of the directory this
## script lives in (figures/), else the parent of the working directory.
ROOT <- Sys.getenv("PETAL_ROOT", unset = "")
if (!nzchar(ROOT)) {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  ROOT <- if (length(f)) dirname(dirname(normalizePath(f[1])))
          else dirname(normalizePath(getwd()))
}
if (!dir.exists(file.path(ROOT, "data")))
  stop("cannot locate the repository root (no data/ in '", ROOT,
       "'); set PETAL_ROOT to the directory containing data/")

DATA <- file.path(ROOT, "data")
FIGV <- file.path(ROOT, "figures_out")
dir.create(FIGV, showWarnings = FALSE)

read_data <- function(name, ...) {
  p <- file.path(DATA, name)
  if (grepl("[.]gz$", p)) read.delim(gzfile(p), ...) else read.delim(p, ...)
}

## The 12 deposited libraries, by compartment and condition.
NUC_NV <- c("SDN-1", "SDN-2", "SDN-3");    NUC_WV <- c("SDN-4", "SDN-5", "SDN-6")
CYT_NV <- c("SDCP-1", "SDCP-2", "SDCP-3"); CYT_WV <- c("SDCP-4", "SDCP-5", "SDCP-6")

VIN3 <- "AT5G57380"
PP2A <- "AT1G13320"

NUC <- "#2E6DA4"; CYT <- "#C0392B"       # nuclear / cytoplasmic

cm2in <- function(x) x / 2.54

## R's lwd = 1 is 1/96 inch = 0.75 pt on a pdf device; convert from points.
pt <- function(p) p / 0.75

## Render a panel. PNG at 600 dpi by default; set PETAL_PDF=1 to also write the
## editable vector PDF. The same drawing code is fed to both devices, so the
## two outputs are identical bar the rasterisation.
WANT_PDF <- nzchar(Sys.getenv("PETAL_PDF", unset = ""))

render <- function(base, w_cm, h_cm, draw) {
  f <- file.path(FIGV, base)
  if (WANT_PDF) {
    cairo_pdf(paste0(f, ".pdf"), width = cm2in(w_cm), height = cm2in(h_cm),
              family = "Arial", pointsize = 8, onefile = FALSE)
    par(ps = 8, family = "Arial", lend = "butt", ljoin = "mitre", xaxs = "i")
    draw(); dev.off()
  }
  png(paste0(f, ".png"), width = cm2in(w_cm), height = cm2in(h_cm),
      units = "in", res = 600, type = "cairo", family = "Arial", pointsize = 8)
  par(ps = 8, family = "Arial", lend = "butt", ljoin = "mitre", xaxs = "i")
  draw(); dev.off()
  cat(sprintf("[OK] %s%s.png   %.2f x %.2f cm\n",
              base, if (WANT_PDF) ".pdf / " else "", w_cm, h_cm))
}

## Row heights for a stack of panels; hspace is the gap between rows as a
## fraction of the mean row height.
gs_rows <- function(ratios, hspace, top, bottom) {
  n <- length(ratios)
  sh <- (top - bottom) / (1 + (n - 1) * hspace / n)
  h <- sh * ratios / sum(ratios)
  gap <- hspace * sh / n
  y2 <- numeric(n); y1 <- numeric(n); cur <- top
  for (i in seq_len(n)) { y2[i] <- cur; y1[i] <- cur - h[i]; cur <- y1[i] - gap }
  list(y1 = y1, y2 = y2, h = h, gap = gap)
}

## Open a sub-panel; first = TRUE starts a new page.
newpanel <- function(x1, x2, y1, y2, first = FALSE, mai = c(0, 0, 0, 0)) {
  par(fig = c(x1, x2, y1, y2), mai = mai, new = !first)
  plot.new()
}

npcx <- function(f) grconvertX(f, "npc", "user")
npcy <- function(f) grconvertY(f, "npc", "user")

## axis() draws its line only between the first and last tick. spine() draws
## the full-width axis line; axis(..., lwd = 0) then adds the ticks alone.
spine <- function(side, lw = 0.6) {
  u <- par("usr")
  at <- if (side %in% c(1, 3)) u[1:2] else u[3:4]
  axis(side, at = at, labels = FALSE, lwd = pt(lw), lwd.ticks = 0, tcl = 0)
}
