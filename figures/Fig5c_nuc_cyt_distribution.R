## Figure 5c — genome-wide distribution of nuclear / cytoplasmic representation,
## non-vernalised (NV) against six weeks of vernalisation (6WV), with VIN3 and
## PP2AA3 marked in both conditions and the two background medians highlighted.
##
## Statistic, per gene: the mean over the three biological replicates of
## log2(nuclear TPM / cytoplasmic TPM) — equivalently the geometric mean of the
## three per-replicate ratios.
##
## Gene set: each condition uses its own set of qualifying genes (every one of
## its six libraries >= 1 TPM): NV n = 16,506, 6WV n = 16,533. The version
## restricted to the 15,449 genes qualifying in both is Supplementary Fig. S2;
## there the medians move only from 1.334 to 1.305 and 1.705 to 1.693, so the
## offset between conditions is not an artefact of the differing gene sets.
##
## WHAT MAY AND MAY NOT BE READ OFF THIS PANEL
##   TPM is normalised within each library, so every gene's nuclear/cytoplasmic
##   ratio carries the same unknown per-condition constant. That constant shows
##   up exactly as a horizontal translation of the whole distribution, which is
##   therefore NOT interpretable. What is interpretable is the shape of the
##   distribution, and where a gene sits within its own condition's background:
##     PP2AA3  57th percentile (NV)  ->  39th percentile (6WV)
##     VIN3    94th percentile (6WV); not assessable in NV (below 1 TPM)
##
## The paired t-test quoted in the Methods for this panel is computed by
## lib/fig5c_paired_t.py; it is not drawn here.
##
## Usage: Rscript Fig5c_nuc_cyt_distribution.R

SDIR <- dirname(sub("^--file=", "",
                    commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))
source(file.path(SDIR, "_pub.R"))

CV <- "#C0392B"; CP <- "#2E6DA4"
C_NV <- grey(0.86)      # NV: light filled histogram
C_WV <- grey(0.20)      # 6WV: dark step outline (blue and red are for the genes)

tpm <- read_data("gene_TPM.tsv.gz", check.names = FALSE, stringsAsFactors = FALSE)
gid <- tpm[[1]]
mt <- function(cols) { m <- as.matrix(tpm[, cols]); rownames(m) <- gid; m }
N1 <- mt(NUC_NV); C1 <- mt(CYT_NV); N2 <- mt(NUC_WV); C2 <- mt(CYT_WV)

k1 <- apply(N1, 1, min) >= 1 & apply(C1, 1, min) >= 1
k2 <- apply(N2, 1, min) >= 1 & apply(C2, 1, min) >= 1
g1 <- rowMeans(log2(N1[k1, ] / C1[k1, ]))
g2 <- rowMeans(log2(N2[k2, ] / C2[k2, ]))
r1 <- sort(2^g1); r2 <- sort(2^g2)
M1 <- median(g1); M2 <- median(g2)

gmr <- function(N, C, g) 2^mean(log2(N[g, ] / C[g, ]))
V2 <- gmr(N2, C2, VIN3); V1 <- gmr(N1, C1, VIN3)
P2 <- gmr(N2, C2, PP2A); P1 <- gmr(N1, C1, PP2A)
pc <- function(v, r) 100 * sum(v < r) / length(v)

cat(sprintf("background: NV n=%d median %.3f    6WV n=%d median %.3f\n",
            length(g1), 2^M1, length(g2), 2^M2))
cat(sprintf("  PP2AA3  NV %.3f (%.1fth pct)  ->  6WV %.3f (%.1fth pct)\n",
            P1, pc(r1, P1), P2, pc(r2, P2)))
cat(sprintf("  VIN3    NV %.3f (not assessable, nuclear %s TPM)   6WV %.3f (%.1fth pct)\n",
            V1, paste(sprintf("%.2f", N1[VIN3, ]), collapse = "/"), V2, pc(r2, V2)))

LOX <- -1.4; HIX <- 1.6; NB <- 70
bw <- (HIX - LOX) / NB
edges <- LOX + (0:NB) * bw
hc <- function(r) { l <- log10(r); l <- l[l >= LOX & l <= HIX]
                    tabulate(pmin(NB, floor((l - LOX) / bw) + 1), NB) }
h1 <- hc(r1); h2 <- hc(r2)
ymax <- max(h1, h2)

MED <- list(list(x = log10(2^M1), col = grey(0.52), lty = "42",
                 key = sprintf("NV  median %.2f", 2^M1)),
            list(x = log10(2^M2), col = C_WV, lty = "42",
                 key = sprintf("6WV  median %.2f", 2^M2)))
GEN <- list(list(x = log10(V2), col = CV, lty = "solid", lwd = 1.3,
                 key = sprintf("VIN3  6WV  %.2f  (%.0fth pct)", V2, pc(r2, V2))),
            list(x = log10(V1), col = CV, lty = "31", lwd = 1.0,
                 key = sprintf("VIN3  NV  %.2f  (below 1 TPM)", V1)),
            list(x = log10(P2), col = CP, lty = "solid", lwd = 1.3,
                 key = sprintf("PP2AA3  6WV  %.2f  (%.0fth pct)", P2, pc(r2, P2))),
            list(x = log10(P1), col = CP, lty = "31", lwd = 1.0,
                 key = sprintf("PP2AA3  NV  %.2f  (%.0fth pct)", P1, pc(r1, P1))))

W <- 7.8; H <- 5.4
Win <- cm2in(W); Hin <- cm2in(H)
TOP <- 1.62

draw <- function() {
  newpanel(0, 1, 0, 1, first = TRUE,
           mai = c(0.195 * Hin, 0.155 * Win, 0.035 * Hin, 0.015 * Win))
  plot.window(xlim = c(LOX, HIX), ylim = c(0, ymax * TOP), xaxs = "i", yaxs = "i")

  rect(edges[-(NB + 1)], 0, edges[-1], h1, col = C_NV, border = NA)
  xs <- as.vector(rbind(edges[-(NB + 1)], edges[-1]))
  lines(c(LOX, xs, HIX), c(0, as.vector(rbind(h2, h2)), 0),
        col = C_WV, lwd = pt(0.9))

  ## Medians: a pale thick underlay beneath the dashed line = highlight.
  for (m in MED) {
    segments(m$x, 0, m$x, ymax * 1.03, col = grey(0.78), lwd = pt(3.0))
    segments(m$x, 0, m$x, ymax * 1.03, col = m$col, lty = m$lty, lwd = pt(1.0))
  }
  for (m in GEN)
    segments(m$x, 0, m$x, ymax * 1.03, col = m$col, lty = m$lty, lwd = pt(m$lwd))

  ## Arrow between the medians is descriptive only — see the caveat above.
  arrows(MED[[1]]$x, ymax * 1.10, MED[[2]]$x, ymax * 1.10, length = 0.028,
         angle = 20, col = grey(0.35), lwd = pt(0.7))

  ## Key sits top-left: the six lines crowd into a narrow stretch of the axis,
  ## so labelling them in place would collide.
  kx <- -1.36; ky <- ymax * (TOP - 0.05); dy <- ymax * 0.079
  i <- 0
  for (m in c(MED, GEN)) {
    yy <- ky - i * dy; i <- i + 1
    if (i <= 2) segments(kx, yy, kx + 0.13, yy, col = grey(0.78), lwd = pt(3.0))
    segments(kx, yy, kx + 0.13, yy, col = m$col, lty = m$lty,
             lwd = pt(if (is.null(m$lwd)) 1.0 else m$lwd))
    text(kx + 0.17, yy, m$key, cex = 5.8 / 8, adj = c(0, 0.5), col = m$col)
  }

  spine(1); spine(2)
  axis(1, cex.axis = 7.5 / 8, lwd = 0, lwd.ticks = pt(0.6), tcl = -0.25,
       mgp = c(0, 0.16, 0))
  axis(2, cex.axis = 7.5 / 8, lwd = 0, lwd.ticks = pt(0.6), tcl = -0.25,
       mgp = c(0, 0.35, 0), las = 1)
  mtext(expression(log[10] * "(nuclear TPM / cytoplasmic TPM)"), side = 1,
        line = 1.05, cex = 1)
  mtext("Number of genes", side = 2, line = 1.95, cex = 1)
}

render("Fig5c_nuc_cyt_distribution_NV_vs_6WV", W, H, draw)
