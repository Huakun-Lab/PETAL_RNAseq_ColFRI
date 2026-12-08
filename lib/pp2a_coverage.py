# -*- coding: utf-8 -*-
"""Per-base sense-strand coverage at AT1G13320 (PP2AA3).

Writes the table Figure 5b reads: one row per sample and covered position,
counting sense-strand fragments only.

Counting conventions are those of remove_foreign_reads.py and
vin3_coverage.py: the libraries are reverse-stranded (ISR), so the fragment
strand is read 2's alignment strand with read 1 reversed, and only primary
alignments with MAPQ 255 are used. AT1G13320 is on the minus strand of Chr1,
so sense is '-'.

Unlike the VIN3 tables, these are built from the raw alignments: the T-DNA
cleanup touches only the VIN3 window on Chr5.

Usage: python lib/pp2a_coverage.py <bam_dir> <samples.tsv> <out_dir>
"""
import collections, csv, gzip, io, os, sys
import pysam

BAM_DIR, SAMPLES, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)

CHROM = 'Chr1'
LO, HI = 4_562_900, 4_568_100      # gene 4,563,428-4,567,849 plus ~500 either side
SENSE = '-'
MAPQ = 255                          # uniquely mapping by STAR


def frag_strand(r):
    """ISR: the fragment strand is read 2's strand; read 1 is reversed."""
    if r.is_read2:
        return '-' if r.is_reverse else '+'
    return '+' if r.is_reverse else '-'


def usable(r):
    return (not r.is_unmapped and not r.is_secondary and not r.is_supplementary
            and not r.is_duplicate and not r.is_qcfail
            and r.mapping_quality == MAPQ)


meta = {}
for r in csv.DictReader(io.open(SAMPLES, encoding='utf-8'), delimiter='\t'):
    meta[r['sample']] = (r['compartment'], r['genotype'], r['treatment'], r['rep'])

OUT_TSV = os.path.join(OUT, 'PP2A_locus_coverage_per_sample.tsv.gz')
cov_fh = gzip.open(OUT_TSV, 'wt')
cov_fh.write('sample\tcompartment\tgenotype\ttreatment\trep\tpos\tdepth\n')

for s in sorted(meta):
    bam = os.path.join(BAM_DIR, s + '.bam')
    if not os.path.exists(bam):
        print('missing BAM:', bam)
        continue
    af = pysam.AlignmentFile(bam, 'rb')
    depth = collections.Counter()
    nfrag = 0
    for r in af.fetch(CHROM, LO, HI):
        if not usable(r) or frag_strand(r) != SENSE:
            continue
        nfrag += 1
        for blk_start, blk_end in r.get_blocks():      # 0-based half-open
            a = max(blk_start + 1, LO)
            b = min(blk_end, HI)
            for p in range(a, b + 1):
                depth[p] += 1
    af.close()
    c, g, t, rep = meta[s]
    for p in range(LO, HI + 1):
        d = depth.get(p, 0)
        if d:
            cov_fh.write('%s\t%s\t%s\t%s\t%s\t%d\t%d\n' % (s, c, g, t, rep, p, d))
    print('%-9s %-9s %-11s %-4s  sense fragments %7d'
          % (s, c, g, t, nfrag))
cov_fh.close()
print('[OK]', OUT_TSV)
