## Shared renderer for the two coverage panels (Fig. 5a VIN3, Fig. 5b PP2A).
## Sourced by Fig5a_VIN3_coverage.R and Fig5b_PP2A_coverage.R, which supply the
## locus, the transcript models and the coverage table.
##
## cov      long table: sample, compartment, genotype, treatment, rep, pos, depth
## models   list of list(name =, ex = two-column matrix of exon start/end)
##
## Two tracks, 6WV nucleus above 6WV cytoplasm, with the transcript models
## below them. Each track gets its own y-axis, scaled to its own maximum.
coverage_panel <- function(base, chrom, lo, hi, models, cov,
                           w_cm = 7.8, h_cm = 4.8) {

  TRACKS <- list(c("nuclear",   "V6W", "6WV nucleus",   NUC),
                 c("cytoplasm", "V6W", "6WV cytoplasm", CYT))
  ntr <- length(TRACKS)
  xs <- lo:hi

  ## Pad each library to the full window, then average across replicates.
  profile <- function(comp, trt) {
    sub <- cov[cov$compartment == comp & cov$treatment == trt, ]
    ss <- unique(sub$sample)
    acc <- numeric(length(xs))
    for (s in ss) {
      d <- sub[sub$sample == s, ]
      v <- numeric(length(xs))
      k <- d$pos >= lo & d$pos <= hi
      v[d$pos[k] - lo + 1L] <- d$depth[k]
      acc <- acc + v
    }
    acc / length(ss)
  }
  prof <- lapply(TRACKS, function(t) profile(t[1], t[2]))
  YMAX <- sapply(prof, function(v) max(v) * 1.12)

  nmod <- length(models)
  rows <- gs_rows(c(rep(1, ntr), 0.30 * nmod + 0.45), hspace = 0.18,
                  top = 0.985, bottom = 0.145)
  L <- 0.012; R <- 0.800
  span <- hi - lo

  draw <- function() {
    for (i in seq_len(ntr)) {
      tk <- TRACKS[[i]]; y <- prof[[i]]; ym <- YMAX[[i]]
      newpanel(L, R, rows$y1[i], rows$y2[i], first = (i == 1))
      ## x reversed so that left -> right reads 5' -> 3' on the minus strand
      plot.window(xlim = c(hi, lo), ylim = c(0, ym), xaxs = "i", yaxs = "i")
      polygon(c(xs[1], xs, xs[length(xs)]), c(0, y, 0), col = tk[4], border = NA)
      segments(hi, 0, lo, 0, col = grey(0.3), lwd = pt(0.5))
      text(npcx(0.012), npcy(0.95), tk[3], adj = c(0, 1), cex = 7 / 8, col = tk[4])
      rng <- sprintf("[0 - %s]",
                     if (ym >= 10) sprintf("%.0f", ym) else sprintf("%.1f", ym))
      text(npcx(0.988), npcy(0.95), rng, adj = c(1, 1), cex = 6 / 8, col = grey(0.45))
    }

    newpanel(L, R, 0, rows$y2[ntr + 1],
             mai = c(rows$y1[ntr + 1] * cm2in(h_cm), 0, 0, 0))
    ## Lower ylim is -0.06 rather than -0.42: the dead space below the models
    ## made the four PP2A transcript names collide.
    plot.window(xlim = c(hi, lo), ylim = c(-0.06, 1.0), xaxs = "i", yaxs = "i")
    hh <- 0.52 / nmod
    cex_name <- if (nmod >= 4) 5.2 / 8 else 6 / 8
    for (k in seq_len(nmod)) {
      ex <- models[[k]]$ex
      yy <- 1.0 - (k - 0.45) / nmod * 0.86
      segments(min(ex[, 1]), yy, max(ex[, 2]), yy, col = grey(0.35), lwd = pt(0.5))
      rect(ex[, 1], yy - hh / 2, ex[, 2], yy + hh / 2, col = grey(0.35), border = NA)
      text(lo - span * 0.012, yy, models[[k]]$name, cex = cex_name,
           adj = c(0, 0.5), col = grey(0.25), xpd = NA)
    }
    step <- if (span <= 6000) 1000 else 2000
    ticks <- seq((lo %/% step + 1) * step, hi, by = step)
    ## Drop ticks whose label would be clipped at the edge of the canvas.
    ## Both genes sit on the minus strand and are drawn with the axis reversed
    ## (xlim = c(hi, lo)), so strwidth() comes back negative in user units.
    ## Both orderings are therefore tested, which covers either orientation.
    lab <- sprintf("%.0f", ticks / 1000)
    halfw <- strwidth(lab, cex = 7 / 8) / 2
    keep <- (ticks - halfw) <= hi & (ticks + halfw) >= lo &
            (ticks + halfw) <= hi & (ticks - halfw) >= lo
    ticks <- ticks[keep]; lab <- lab[keep]
    axis(1, at = c(hi, lo), labels = FALSE, lwd = pt(0.6), lwd.ticks = 0, tcl = 0)
    axis(1, at = ticks, labels = lab, cex.axis = 7 / 8,
         lwd = 0, lwd.ticks = pt(0.6), tcl = -0.25, mgp = c(0, 0.16, 0))
    mtext(sprintf("%s (kb)", chrom), side = 1, line = 1.10, cex = 7.5 / 8)
  }

  render(base, w_cm, h_cm, draw)
  for (i in seq_len(ntr))
    cat(sprintf("   %-14s peak %8.1f   mean %7.2f   (y max %7.1f, peak fills %5.1f%%)\n",
                TRACKS[[i]][3], max(prof[[i]]), mean(prof[[i]]), YMAX[[i]],
                100 * max(prof[[i]]) / YMAX[[i]]))
}
