## Figure 5b — sense-strand coverage across PP2AA3 (AT1G13320), Col-FRI.
##
## The housekeeping comparison for Fig. 5a: same two tracks, same scale rules,
## same panel size. PP2AA3 is constitutively expressed and is not cold-induced.
##
## Usage: Rscript Fig5b_PP2A_coverage.R

SDIR <- dirname(sub("^--file=", "",
                    commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))
source(file.path(SDIR, "_pub.R"))
source(file.path(SDIR, "_coverage.R"))

CHROM <- "Chr1"; LO <- 4563200; HI <- 4568050

## Exons 2-10 are shared by all four annotated transcripts; the isoforms differ
## at the 5' end and around the intron-11 donor.
COMMON <- matrix(c(4563938, 4564004, 4564093, 4564232, 4564323, 4564415,
                   4564507, 4564689, 4564863, 4564967, 4565295, 4565375,
                   4565470, 4565611, 4565800, 4565879, 4565992, 4566104),
                 ncol = 2, byrow = TRUE)
MODELS <- list(
  list(name = "AT1G13320.1", ex = rbind(c(4563428, 4563811), COMMON,
       c(4566337, 4566583), c(4566956, 4567376), c(4567689, 4567849))),
  list(name = "AT1G13320.2", ex = rbind(c(4563475, 4563811), c(4563938, 4564002),
       c(4564089, 4564232), COMMON[3:9, ],
       c(4566337, 4566583), c(4566956, 4567376), c(4567689, 4567750))),
  list(name = "AT1G13320.3", ex = rbind(c(4563471, 4563811), COMMON,
       c(4566337, 4566583), c(4566956, 4567372), c(4567689, 4567807))),
  list(name = "AT1G13320.4", ex = rbind(c(4563428, 4563811), COMMON,
       c(4566337, 4566746), c(4566956, 4567376), c(4567689, 4567765))))

cov <- read_data("PP2A_locus_coverage_per_sample.tsv.gz",
                 colClasses = c("character", "character", "character",
                                "character", "character", "integer", "integer"))

coverage_panel(base = "Fig5b_PP2A_coverage", chrom = CHROM, lo = LO, hi = HI,
               models = MODELS, cov = cov)
