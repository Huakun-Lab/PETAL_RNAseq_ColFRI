## Figure 5a — sense-strand coverage across VIN3 (AT5G57380), Col-FRI.
##
## Two tracks after six weeks of vernalisation, nucleus above cytoplasm, with
## the annotated transcript models below. 7.8 x 4.8 cm, Arial ~8 pt, no panel
## letter (added at layout).
##
## Usage: Rscript Fig5a_VIN3_coverage.R

SDIR <- dirname(sub("^--file=", "",
                    commandArgs(FALSE)[grep("^--file=", commandArgs(FALSE))][1]))
source(file.path(SDIR, "_pub.R"))
source(file.path(SDIR, "_coverage.R"))

CHROM <- "Chr5"; LO <- 23246050; HI <- 23249900

## Chr5 minus strand; exon coordinates from Araport11.
MODELS <- list(
  list(name = "AT5G57380.1", ex = matrix(c(
    23246395, 23247463, 23247527, 23247831, 23247919, 23248468,
    23248748, 23248814, 23249275, 23249504), ncol = 2, byrow = TRUE)),
  list(name = "AT5G57380.2", ex = matrix(c(
    23246538, 23247463, 23247527, 23247831, 23247919, 23248468,
    23248748, 23248865), ncol = 2, byrow = TRUE)))

cov <- read_data("VIN3_locus_coverage_per_sample.tsv.gz",
                 colClasses = c("character", "character", "character",
                                "character", "character", "integer", "integer"))

coverage_panel(base = "Fig5a_VIN3_coverage", chrom = CHROM, lo = LO, hi = HI,
               models = MODELS, cov = cov)
