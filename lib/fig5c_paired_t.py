# -*- coding: utf-8 -*-
"""Paired t-test quoted in the Methods for Figure 5c.

For each gene, log2(nuclear TPM / cytoplasmic TPM) is computed in each of the
three biological replicates, and a two-sided paired t-test (df = 2) asks
whether that gene's ratio departs from the background median -- which is the
global normalisation constant. P values are corrected genome-wide (Benjamini-
Hochberg). Col-FRI, six weeks of cold only.

Ratios are logged to base 2 for the test and to base 10 for the axis of
Figure 5c; changing the log base rescales the mean difference and its standard
error by the same factor, so t, P and FDR are identical on either base.

WHAT THIS TEST DOES AND DOES NOT SAY
  It asks whether a gene's ratio departs reproducibly from the transcriptome-
  wide median, not whether it is more nuclear than other genes. 10,383 genes
  (62.8%) also reach FDR < 0.05, so the percentile rather than the P value is
  what positions VIN3 among other genes. Both are reported.

This script draws nothing: Figure 5c itself is
figures/Fig5c_nuc_cyt_distribution.R.

Writes data/fig5c_paired_t_statistics.tsv and prints the same numbers.

Usage:  python lib/fig5c_paired_t.py
"""
import csv, gzip, io, math, os, statistics as st

ROOT = os.environ.get(
    'PETAL_ROOT',
    os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
OUT = os.path.join(ROOT, 'data')

NUC = ['SDN-4', 'SDN-5', 'SDN-6']        # 6WV nuclear
CYT = ['SDCP-4', 'SDCP-5', 'SDCP-6']     # 6WV cytoplasmic
VIN3, PP2A = 'AT5G57380', 'AT1G13320'

tpm = {}
with gzip.open(os.path.join(ROOT, 'data', 'gene_TPM.tsv.gz'), 'rt',
               encoding='utf-8') as fh:
    rd = csv.reader(fh, delimiter='\t')
    ix = {s: i for i, s in enumerate(next(rd))}
    for r in rd:
        tpm[r[0]] = {s: float(r[ix[s]]) for s in NUC + CYT}

# Background: every replicate of both fractions >= 1 TPM.
G = []
for g in tpm:
    if min(tpm[g][s] for s in NUC) >= 1 and min(tpm[g][s] for s in CYT) >= 1:
        lr = [math.log2(tpm[g][a] / tpm[g][b]) for a, b in zip(NUC, CYT)]
        G.append((g, lr, st.mean(lr), st.stdev(lr)))
M = sorted(x[2] for x in G)[len(G) // 2]   # background median log2 ratio


def t_upper(t):
    """Upper tail of the t distribution at df = 2; closed form, no scipy."""
    return 0.5 * (1 - t / math.sqrt(2 + t * t))


# Genome-wide paired t, then Benjamini-Hochberg.
P = []
for g, lr, m, sd in G:
    t = (m - M) / (sd / math.sqrt(3) + 1e-12)
    P.append((g, m, sd, t, 2 * min(t_upper(t), 1 - t_upper(t))))
n = len(P)
srt = sorted(P, key=lambda x: x[4])
padj, prev = {}, 1.0
for i in range(n - 1, -1, -1):
    prev = min(prev, srt[i][4] * n / float(i + 1))
    padj[srt[i][0]] = prev
n_sig = sum(1 for g in padj if padj[g] < 0.05)

ratios = sorted(2 ** x[1] for x in P)      # x[1] is mean log2, x[2] is the sd


def info(gene):
    h = [x for x in P if x[0] == gene][0]
    lr = [x[1] for x in G if x[0] == gene][0]
    r = 2 ** h[1]
    return dict(reps=[2 ** v for v in lr], log2mean=h[1], ratio=r, sd=h[2],
                t=h[3], p=h[4], fdr=padj[gene],
                pct=100.0 * sum(1 for x in ratios if x < r) / n)


V, Pp = info(VIN3), info(PP2A)
print('background n = %d   median nuc/cyt = %.3f (log2 %.3f, log10 %.3f)'
      % (n, 2 ** M, M, math.log10(2 ** M)))
for nm, d in (('VIN3', V), ('PP2AA3', Pp)):
    print('  %-7s ratio %.3f (%s)  sd(log2) %.3f  t = %6.2f  P = %.5f  '
          'FDR = %.4f  %.2fth percentile'
          % (nm, d['ratio'], ' / '.join('%.2f' % x for x in d['reps']),
             d['sd'], d['t'], d['p'], d['fdr'], d['pct']))
print('  genes at FDR < 0.05: %d (%.1f%%) -- this belongs in the Methods'
      % (n_sig, 100.0 * n_sig / n))

with io.open(os.path.join(OUT, 'fig5c_paired_t_statistics.tsv'), 'w',
             encoding='utf-8', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['item', 'value'])
    w.writerow(['test', 'paired t on per-replicate log2(nuclear/cytoplasmic), '
                        'H0: equal to the background median; two-sided; df = 2'])
    w.writerow(['background_genes', n])
    w.writerow(['background_median_nuc_over_cyt', '%.4f' % 2 ** M])
    w.writerow(['genes_with_FDR_below_0.05', n_sig])
    w.writerow(['genes_with_FDR_below_0.05_pct', '%.1f' % (100.0 * n_sig / n)])
    for nm, d in (('VIN3', V), ('PP2AA3', Pp)):
        for k, v in (('ratio_per_replicate',
                      ' / '.join('%.4f' % x for x in d['reps'])),
                     ('ratio_mean_of_log2', '%.4f' % d['ratio']),
                     ('sd_log2', '%.4f' % d['sd']), ('t', '%.4f' % d['t']),
                     ('p_two_sided', '%.5g' % d['p']),
                     ('FDR_BH', '%.5g' % d['fdr']),
                     ('percentile', '%.2f' % d['pct'])):
            w.writerow(['%s_%s' % (nm, k), v])
print('[OK] data/fig5c_paired_t_statistics.tsv')
