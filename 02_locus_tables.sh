#!/usr/bin/env bash
# PETAL compartment-resolved RNA-seq — locus-level tables
#
# BAM (from 01_pipeline.sh, stage align)  ->  the locus tables in data/
#
#   step  clean      drop fragments carrying T-DNA sequence, per locus
#   step  coverage   per-base sense-strand depth at VIN3 and PP2A
#   step  stats      Fig. 5c paired t-test of nuclear/cytoplasmic ratio
#
# The coverage step writes the two coverage tables shipped in data/. VIN3 is
# read from the cleaned BAMs written by step clean; PP2A is read from the raw
# alignments, because the T-DNA cleanup only touches the VIN3 window on Chr5.
#
# Usage
#   bash 02_locus_tables.sh                 # all steps
#   bash 02_locus_tables.sh coverage stats  # selected steps
#
# Counting conventions shared by every step below
#   * primary alignments only, MAPQ 255 (uniquely mapping); secondary,
#     supplementary, duplicate and QC-failed records are excluded
#   * fragment strand is taken from read 2 with read 1's orientation reversed
#     (the libraries are reverse-stranded), and only fragments on the sense
#     strand of the gene are counted
#   * counting is per fragment, de-duplicated by read name, so a pair is not
#     counted twice where the mates overlap
#
# On "clean": the T-DNA filter is a safeguard against transgene-derived reads
# piling onto the endogenous VIN3 locus. For the Col-FRI libraries deposited
# here it removes essentially no reads, but the coverage tables in data/ were
# produced through this step, so it is kept in the pipeline rather than
# dropped for tidiness.
set -uo pipefail

PROJ=${PROJ:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
WORK=${WORK:-$PROJ/work}
SAMPLES=${SAMPLES:-$PROJ/samples.tsv}
LIB=$PROJ/lib
BAM=$WORK/bam
OUT=${OUT:-$WORK/locus}
GENOTYPE=${GENOTYPE:-Col-FRI}

mkdir -p "$OUT"
STEPS=${*:-"clean coverage stats"}
log () { echo "[$(date '+%F %T')] $*"; }
has () { case " $STEPS " in *" $1 "*) return 0;; *) return 1;; esac; }

PY=${PY:-python3}
"$PY" -c "import pysam" 2>/dev/null || { echo "[FATAL] pysam not importable by $PY"; exit 1; }

if has clean; then
    log "step clean — removing T-DNA-bearing fragments"
    "$PY" "$LIB/remove_foreign_reads.py" \
        --samples "$SAMPLES" --bamdir "$BAM" --outdir "$OUT/clean_bam"
fi

if has coverage; then
    log "step coverage — VIN3 (AT5G57380), from the cleaned BAMs"
    "$PY" "$LIB/vin3_coverage.py" \
        --samples "$SAMPLES" --bamdir "$OUT/clean_bam/bam" --outdir "$OUT" \
        --keep-genotype "$GENOTYPE"

    log "step coverage — PP2A (AT1G13320)"
    "$PY" "$LIB/pp2a_coverage.py" "$BAM" "$SAMPLES" "$OUT"
fi

if has stats; then
    log "step stats — Fig. 5c paired t-test"
    "$PY" "$LIB/fig5c_paired_t.py"
fi

log "done — tables in $OUT"
