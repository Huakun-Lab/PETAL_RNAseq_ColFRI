## Figure 5e — nuclear/cytoplasmic representation before against after cold.
##
## Both axes are log10(nuclear / cytoplasmic): x is non-vernalised, y is after
## six weeks of vernalisation, for the 15,449 genes reaching 1 TPM in every
## replicate of both fractions in both conditions. This spreads out the
## effect-size axis of a volcano plot without the p-value dimension, so the
## overall lift of the cloud relative to the line of equality (= the difference
## between the two conditions' normalisation constants) and any gene departing
## from that overall trend are both visible at a glance.
##
## Two reference lines
##   thin dotted   y = x                    ratio unchanged by cold
##   thick dashed  y = x + median shift     "behaves like most genes". Whether
##                 a gene has really changed is judged by its distance from
##                 THIS line, not from the line of equality.
##
## Colouring: Welch's t test on the three NV and the three 6WV log2 ratios,
## Benjamini-Hochberg, FDR < 0.05 with a change exceeding 0.5 log2 units.
##
## VIN3 is not in the gene set: its NV nuclear TPM is 0.03 / 0.14 / 0.37, below
## the 1 TPM threshold, so its x coordinate rests on a handful of reads. It is
## plotted as an open circle, nothing is tested on it, and it is excluded from
## the multiple-testing correction.
##
## Supplementary Fig. S3 apportions this shift between a change in transcript
## mix and a change in the transcripts themselves.
##
## Usage: Rscript Fig5e_nuc_cyt_NV_vs_6WV.R

SDIR <- dirname(sub("^--file=", "",
                    commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))
source(file.path(SDIR, "_pub.R"))

CV <- "#C0392B"; CP <- "#2E6DA4"
C_UP <- "#C0392B"; C_DN <- "#2E6DA4"
FDR_CUT <- 0.05; D_CUT <- 0.5

tpm <- read_data("gene_TPM.tsv.gz", check.names = FALSE, stringsAsFactors = FALSE)
gid <- tpm[[1]]
mt <- function(cols) { m <- as.matrix(tpm[, cols]); rownames(m) <- gid; m }
N1 <- mt(NUC_NV); C1 <- mt(CYT_NV); N2 <- mt(NUC_WV); C2 <- mt(CYT_WV)

## Both conditions must qualify, because this panel compares them per gene.
ok1 <- apply(N1, 1, min) >= 1 & apply(C1, 1, min) >= 1
ok2 <- apply(N2, 1, min) >= 1 & apply(C2, 1, min) >= 1
kb  <- ok1 & ok2
L1 <- log2(N1[kb, ] / C1[kb, ]); L2 <- log2(N2[kb, ] / C2[kb, ])
m1 <- rowMeans(L1); m2 <- rowMeans(L2)
v1 <- apply(L1, 1, var); v2 <- apply(L2, 1, var)
d <- m2 - m1; M <- median(d)

## Welch t on the cold-induced change, centred on the genome-wide median shift
## so that the test asks "does this gene move differently from most genes",
## not "does the normalisation constant differ between conditions".
se <- sqrt(v1 / 3 + v2 / 3); se[se < 1e-9] <- 1e-9
df <- (v1 / 3 + v2 / 3)^2 / ((v1 / 3)^2 / 2 + (v2 / 3)^2 / 2)
df[!is.finite(df)] <- 2
pv <- 2 * stats::pt(-abs((d - M) / se), df)
fdr <- p.adjust(pv, method = "BH")
up <- fdr < FDR_CUT & (d - M) >  D_CUT
dn <- fdr < FDR_CUT & (d - M) < -D_CUT

x <- m1 / log2(10); y <- m2 / log2(10)      # log10, to match Fig. 5c
Mx <- M / log2(10)
cat(sprintf("n = %d   median shift log2 %.3f = %.2f fold\n", length(d), M, 2^M))
cat(sprintf("  more nuclear %d   more cytoplasmic %d\n", sum(up), sum(dn)))

gmr <- function(N, C, g) mean(log2(N[g, ] / C[g, ]))
vx <- gmr(N1, C1, VIN3) / log2(10); vy <- gmr(N2, C2, VIN3) / log2(10)
px <- x[[PP2A]]; py <- y[[PP2A]]
cat(sprintf("  VIN3    NV %.2f -> 6WV %.2f  (shift %.2f fold; %.2f after centring)  ** NV below threshold **\n",
            10^vx, 10^vy, 10^(vy - vx),
            2^(gmr(N2, C2, VIN3) - gmr(N1, C1, VIN3) - M)))
cat(sprintf("  PP2AA3  NV %.2f -> 6WV %.2f  (shift %.2f fold; %.2f after centring)\n",
            10^px, 10^py, 10^(py - px), 2^(d[[PP2A]] - M)))
dv <- gmr(N2, C2, VIN3) - gmr(N1, C1, VIN3)
cat(sprintf("  VIN3's shift ranks at the %.1fth percentile of all %d assessable genes\n",
            100 * sum(sort(d) < dv) / length(d), length(d)))

W <- 7.8; H <- 6.2
Win <- cm2in(W); Hin <- cm2in(H)
XL <- c(-1.25, 1.75); YL <- c(-1.25, 1.75)
cl <- function(v) pmin(pmax(v, XL[1] + 0.02), XL[2] - 0.02)

draw <- function() {
  newpanel(0, 1, 0, 1, first = TRUE,
           mai = c(0.165 * Hin, 0.145 * Win, 0.035 * Hin, 0.025 * Win))
  plot.window(xlim = XL, ylim = YL, xaxs = "i", yaxs = "i")

  g <- !(up | dn)
  points(cl(x[g]), cl(y[g]), pch = 16, cex = 0.16, col = rgb(0.45, 0.45, 0.45, 0.20))
  points(cl(x[dn]), cl(y[dn]), pch = 16, cex = 0.20, col = paste0(C_DN, "99"))
  points(cl(x[up]), cl(y[up]), pch = 16, cex = 0.20, col = paste0(C_UP, "99"))

  abline(a = 0,  b = 1, col = grey(0.55), lwd = pt(0.6), lty = "22")
  abline(a = Mx, b = 1, col = grey(0.25), lwd = pt(1.0), lty = "42")

  ## The two named genes have to be visible on a dense cloud: leader line,
  ## white underlay, and a bold label with a white halo.
  halo <- function(x, y, lab, col, cex, adj, r = 0.014) {
    for (dx in -1:1) for (dy in -1:1)
      if (dx != 0 || dy != 0)
        text(x + dx * r, y + dy * r, lab, col = "white", cex = cex, adj = adj, font = 2)
    text(x, y, lab, col = col, cex = cex, adj = adj, font = 2)
  }
  segments(px, py, -0.74, -0.88, col = grey(0.45), lwd = pt(0.5))
  points(px, py, pch = 16, col = "white", cex = 2.1)
  points(px, py, pch = 21, bg = CP, col = "white", lwd = pt(0.9), cex = 1.45)
  halo(-0.72, -0.92, "PP2AA3", CP, 7.6 / 8, c(0, 0.5))
  ## VIN3 stays an open circle to mark that it is outside the gene set.
  segments(vx, vy, 0.86, 1.34, col = grey(0.45), lwd = pt(0.5))
  points(vx, vy, pch = 16, col = "white", cex = 2.4)
  points(vx, vy, pch = 21, bg = NA, col = CV, lwd = pt(2.0), cex = 1.60)
  halo(0.90, 1.34, "VIN3", CV, 8.4 / 8, c(0, 0.5))

  text(1.70, -0.72, "no change", col = grey(0.55), cex = 5.8 / 8, adj = c(1, 0.5))
  text(1.70, -0.95, sprintf("genome-wide median shift  %.2f×", 2^M),
       col = grey(0.25), cex = 5.8 / 8, adj = c(1, 0.5))
  text(XL[1] + 0.06, YL[2] - 0.06, sprintf("more nuclear in 6WV   %d", sum(up)),
       col = C_UP, cex = 6 / 8, adj = c(0, 1))
  text(XL[2] - 0.06, YL[1] + 0.06, sprintf("more cytoplasmic in 6WV   %d", sum(dn)),
       col = C_DN, cex = 6 / 8, adj = c(1, 0))

  spine(1); spine(2)
  axis(1, cex.axis = 7.5 / 8, lwd = 0, lwd.ticks = pt(0.6), tcl = -0.25,
       mgp = c(0, 0.16, 0))
  axis(2, cex.axis = 7.5 / 8, lwd = 0, lwd.ticks = pt(0.6), tcl = -0.25,
       mgp = c(0, 0.35, 0), las = 1)
  mtext(expression(log[10] * "(nuclear / cytoplasmic)   NV"),
        side = 1, line = 1.05, cex = 7.5 / 8)
  mtext(expression(log[10] * "(nuclear / cytoplasmic)   6WV"),
        side = 2, line = 1.75, cex = 7.5 / 8)
}

render("Fig5e_nuc_cyt_NV_vs_6WV", W, H, draw)
