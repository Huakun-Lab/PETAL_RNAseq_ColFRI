# Compartment-resolved RNA sequencing — analysis code

Code for the nuclear and cytoplasmic RNA-seq analyses in Duncan, Chambers,
Dong *et al.*, *PETAL enables scalable single-cell analysis of RNA abundance
and subcellular localisation in plants*.

Nuclear and cytoplasmic RNA fractions were isolated from *Arabidopsis thaliana*
Col-*FRI* seedlings before vernalisation and after six weeks of cold, and
sequenced to provide molecular context for the single-molecule FISH
measurements of RNA subcellular localisation made with PETAL. Twelve libraries:
2 fractions x 2 conditions x 3 biological replicates.

| | |
|---|---|
| Raw reads | NCBI BioProject [PRJNA1574320](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1574320) |
| smFISH images and PETAL weights | <https://huggingface.co/datasets/TomEarlham/PETAL_smFISH_Images> |
| PETAL source code | <https://github.com/ThomasChambers15243/PETAL> |

## Layout

```
01_pipeline.sh       raw FASTQ -> gene-level TPM and coordinate-sorted BAM
                     (stages: ref index trim quant align)
02_locus_tables.sh   BAM -> locus coverage tables and the Fig. 5c statistics
                     (steps: clean coverage stats)
lib/                 the Python steps 02_locus_tables.sh drives
figures/             one script per Figure 5 panel
data/                the four tables the figure scripts read
samples.tsv          the 12 libraries and their submitted library names
environment.yml      conda environment, pinned to the versions used
CITATION.cff         how to cite the code and the manuscript
LICENSE              MIT
```

This repository contains only what Figure 5 needs. Scripts and tables that
served the Extended Data and Supplementary panels are not included.

## Reproducing the figures

The tables in `data/` are included, so the panels can be rendered without
touching the raw reads:

```sh
bash figures/run_all.sh              # writes PNG at 600 dpi to figures_out/
PETAL_PDF=1 bash figures/run_all.sh  # and the editable vector PDF alongside
```

Base R only — no packages beyond `grDevices` and `stats`. With `PETAL_PDF`
set, panels are also written with `cairo_pdf(family = "Arial")`, which embeds
a subset TrueType font that stays editable as text in Illustrator; that is the
form to use if a panel has to be reworked for submission.

Each script prints the numbers quoted in the figure legend as it runs.

| Panel | Script |
|---|---|
| Fig. 5a | `figures/Fig5a_VIN3_coverage.R` |
| Fig. 5b | `figures/Fig5b_PP2A_coverage.R` |
| Fig. 5c | `figures/Fig5c_nuc_cyt_distribution.R` |
| Fig. 5e | `figures/Fig5e_nuc_cyt_NV_vs_6WV.R` |

Figure 5d is a working model drawn by hand and has no script here. Scripts for
the Extended Data and Supplementary panels are not included in this repository.

The paired t-test quoted in the Methods for Fig. 5c (VIN3 t = 13.5, FDR =
0.016; PP2AA3 t = -4.6, FDR = 0.066; 10,383 of 16,533 genes at FDR < 0.05)
is computed by `lib/fig5c_paired_t.py`, which draws nothing.

`figures/_pub.R` holds the shared publication settings; `figures/_coverage.R`
is the renderer the two coverage panels share. Neither is a panel.

## Reproducing the processing

```sh
conda env create -f environment.yml && conda activate petal-rnaseq

# FASTQ from PRJNA1574320 into 00-rawdata/<sample>/<sample>_{1,2}.fq.gz,
# TAIR10 FASTA and the Araport11 GTF into ref_source/
bash 01_pipeline.sh
bash 02_locus_tables.sh
```

Both scripts take stage names as arguments to run part of the pipeline
(`bash 01_pipeline.sh trim quant`), and every stage skips outputs that already
exist, so an interrupted run can be restarted. Thread count comes from
`$NTHREADS`, or `$SLURM_CPUS_PER_TASK` on a cluster.

The sample names in `samples.tsv` (`SDN-*`, `SDCP-*`) are the internal names
used throughout the code; `library_name` gives the name each library was
deposited under.

## Methods summary

**Reads** were trimmed with fastp (quality and polyG filtering only — no
sliding-window trimming, so that read length is preserved for junction-spanning
alignment).

**Quantification** used salmon against a decoy-aware index built from the
Araport11 transcriptome with the TAIR10 genome as decoy (`salmon index -k 31`,
`salmon quant -l A`; the library type resolved to ISR in all twelve). Gene-level
TPM is the sum of that gene's transcript TPMs.

**Alignment** used STAR in 2-pass mode against TAIR10 with the Araport11
annotation (`--sjdbOverhang 149`). Gene counts came from featureCounts with
`-s 2`, `-B -C`.

**Coverage and junction analyses** kept only primary alignments with MAPQ 255
(uniquely mapping); secondary, supplementary, duplicate and QC-failed records
were excluded. Fragment strand was taken from read 2 with read 1's orientation
reversed, and only fragments on the sense strand of the gene were counted.
Counting is per fragment, de-duplicated by read name.


### One caveat that governs how Fig. 5c and 5e may be read

TPM is normalised within each library, so every gene's nuclear/cytoplasmic
ratio in a given condition carries the same unknown constant. That constant
appears as a translation of the whole distribution and is therefore **not**
interpretable as a biological offset. What is interpretable is the shape of the
distribution, and a gene's position within its own condition's background — the
percentiles quoted in the legends, and in Fig. 5e the distance from the
median-shift line rather than from the line of equality.

## Data files

Every table is restricted to the twelve deposited Col-*FRI* libraries.

| File | Contents | Used by |
|---|---|---|
| `gene_TPM.tsv.gz` | salmon gene-level TPM, one column per library | Fig. 5c, 5e |
| `VIN3_locus_coverage_per_sample.tsv.gz` | per-base sense-strand depth at AT5G57380, long format, from the cleaned BAMs | Fig. 5a |
| `PP2A_locus_coverage_per_sample.tsv.gz` | per-base sense-strand depth at AT1G13320, long format, from the raw alignments | Fig. 5b |
| `fig5c_paired_t_statistics.tsv` | paired t-test behind the Fig. 5c Methods | Methods |

## Citation

Duncan S., Chambers T., Dong Q., Schulten A., Xu J., Menon G., Simm E.,
Zhang H., Li K., Ding Y. *PETAL enables scalable single-cell analysis of RNA
abundance and subcellular localisation in plants*.

## Licence

MIT — see [LICENSE](LICENSE).
