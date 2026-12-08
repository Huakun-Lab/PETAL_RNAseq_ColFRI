#!/usr/bin/env bash
# PETAL compartment-resolved RNA-seq — processing pipeline
#
# Raw paired-end FASTQ  ->  the tables shipped in data/
#
#   stage  ref      TAIR10 genome + Araport11 transcripts and tx2gene map
#   stage  index    STAR genome index  (--sjdbOverhang 149)
#   stage  trim     fastp            -> trimmed FASTQ
#   stage  quant    salmon           -> transcript / gene TPM
#   stage  align    STAR 2-pass      -> coordinate-sorted BAM
#
# Usage
#   bash 01_pipeline.sh                  # all stages, in order
#   bash 01_pipeline.sh trim quant       # selected stages only
#   NTHREADS=32 bash 01_pipeline.sh      # override thread count
#
# Every stage is idempotent: an output that already exists is left alone, so
# an interrupted run can simply be restarted.
#
# Inputs expected before the first run
#   $PROJ/00-rawdata/<sample>/<sample>_1.fq.gz  and  _2.fq.gz   (12 libraries)
#   $PROJ/samples.tsv                                           (shipped here)
#   $GENOME_FA, $GTF          -> TAIR10 FASTA and Araport11 GTF
#
# On a cluster, submit this file to the scheduler; it carries no scheduler
# directives of its own so that it stays portable.
set -uo pipefail

PROJ=${PROJ:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
RAW=${RAW:-$PROJ/00-rawdata}
SAMPLES=${SAMPLES:-$PROJ/samples.tsv}
WORK=${WORK:-$PROJ/work}

# Reference source files — set these to wherever the downloads live.
GENOME_FA=${GENOME_FA:-$PROJ/ref_source/Athaliana_167_TAIR9.fa}
GTF=${GTF:-$PROJ/ref_source/Araport11_GFF3_genes_transposons.201606.gtf}

NTHREADS=${NTHREADS:-${SLURM_CPUS_PER_TASK:-16}}

REF=$WORK/ref
IDX=$WORK/star_index
CLEAN=$WORK/trimmed
QUANT=$WORK/salmon
BAM=$WORK/bam
LOGD=$WORK/star_logs
mkdir -p "$WORK"

# Adapters as supplied by the sequencing provider (BGI DNBSEQ).
ADP_R1=AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA
ADP_R2=AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG

STAGES_ALL="ref index trim quant align"
STAGES=${*:-$STAGES_ALL}

log () { echo "[$(date '+%F %T')] $*"; }
has () { case " $STAGES " in *" $1 "*) return 0;; *) return 1;; esac; }
need () { command -v "$1" >/dev/null 2>&1 || { echo "[FATAL] $1 not on PATH"; exit 1; }; }

mapfile -t SLIST < <(awk -F'\t' 'NR>1 && NF {print $1}' "$SAMPLES")
[ "${#SLIST[@]}" -gt 0 ] || { echo "[FATAL] no samples read from $SAMPLES"; exit 1; }
log "${#SLIST[@]} libraries; stages: $STAGES; threads: $NTHREADS"

# Run a shell function over all samples, at most $1 at a time.
par_each () {
    local npar=$1 fn=$2 s
    for s in "${SLIST[@]}"; do
        while [ "$(jobs -rp | wc -l)" -ge "$npar" ]; do sleep 10; done
        "$fn" "$s" &
    done
    wait
}

if has ref; then
    log "stage ref"
    need seqkit; need samtools; need gffread
    mkdir -p "$REF"

    # Strip description fields from FASTA headers so that every downstream tool
    # agrees on the sequence names.
    [ -s "$REF/genome.fa" ] || seqkit seq -i "$GENOME_FA" > "$REF/genome.fa"
    [ -s "$REF/genome.fa.fai" ] || samtools faidx "$REF/genome.fa"

    # transcript -> gene map, used by stage quant to sum transcript TPM.
    [ -s "$REF/tx2gene.tsv" ] || awk -F'\t' '$3=="exon"' "$GTF" \
        | sed -n 's/.*transcript_id "\([^"]*\)".*gene_id "\([^"]*\)".*/\1\t\2/p' \
        | sort -u > "$REF/tx2gene.tsv"

    [ -s "$REF/transcripts.fa" ] || \
        gffread -w "$REF/transcripts.fa" -g "$REF/genome.fa" "$GTF"
fi

if has index; then
    log "stage index"
    need STAR
    if [ -s "$IDX/SA" ]; then
        log "  index present, skipping"
    else
        mkdir -p "$IDX"
        # genomeSAindexNbases 12 is the value recommended for a ~120 Mb genome.
        # sjdbOverhang 149 matches the 150 bp reads.
        STAR --runMode genomeGenerate \
             --runThreadN "$NTHREADS" \
             --genomeDir "$IDX" \
             --genomeFastaFiles "$REF/genome.fa" \
             --sjdbGTFfile "$GTF" \
             --sjdbOverhang 149 \
             --genomeSAindexNbases 12 \
             --outFileNamePrefix "$IDX/genomeGenerate_"
    fi
fi

if has trim; then
    log "stage trim"
    need fastp
    mkdir -p "$CLEAN" "$CLEAN/reports"
    NT=$(( NTHREADS / 6 )); [ "$NT" -lt 1 ] && NT=1; [ "$NT" -gt 16 ] && NT=16
    trim_one () {
        local s=$1
        [ -s "$CLEAN/${s}_1.clean.fq.gz" ] && return 0
        # Quality and polyG filtering only. No sliding-window trimming: read
        # length is what lets a fragment span a splice junction, and the
        # junction counts in 02_locus_tables.sh depend on it.
        fastp -i "$RAW/$s/${s}_1.fq.gz" -I "$RAW/$s/${s}_2.fq.gz" \
              -o "$CLEAN/${s}_1.clean.fq.gz" -O "$CLEAN/${s}_2.clean.fq.gz" \
              --detect_adapter_for_pe \
              --adapter_sequence "$ADP_R1" --adapter_sequence_r2 "$ADP_R2" \
              --trim_poly_g \
              --qualified_quality_phred 20 \
              --unqualified_percent_limit 40 \
              --n_base_limit 5 \
              --length_required 50 \
              --thread "$NT" \
              --json "$CLEAN/reports/${s}.json" \
              --html "$CLEAN/reports/${s}.html" \
              > "$CLEAN/reports/${s}.log" 2>&1 \
          || echo "[FAIL] fastp $s"
    }
    par_each 6 trim_one
fi

if has quant; then
    log "stage quant"
    need salmon
    mkdir -p "$QUANT"
    SIDX=$WORK/salmon_index
    if [ ! -s "$SIDX/pos.bin" ] && [ ! -s "$SIDX/ctable.bin" ]; then
        # Decoy-aware index: the whole genome is the decoy, so genomic reads
        # are not forced onto a transcript.
        grep '^>' "$REF/genome.fa" | cut -d' ' -f1 | sed 's/^>//' > "$WORK/decoys.txt"
        cat "$REF/transcripts.fa" "$REF/genome.fa" > "$WORK/gentrome.fa"
        salmon index -t "$WORK/gentrome.fa" -d "$WORK/decoys.txt" \
                     -i "$SIDX" -k 31 -p "$NTHREADS"
        rm -f "$WORK/gentrome.fa"
    fi
    NT=$(( NTHREADS / 4 )); [ "$NT" -lt 1 ] && NT=1
    quant_one () {
        local s=$1
        [ -s "$QUANT/$s/quant.sf" ] && return 0
        # -l A infers the library type; it resolved to ISR in all 12 libraries.
        salmon quant -i "$SIDX" -l A \
               -1 "$CLEAN/${s}_1.clean.fq.gz" -2 "$CLEAN/${s}_2.clean.fq.gz" \
               -p "$NT" --seqBias --gcBias --numBootstraps 100 \
               -o "$QUANT/$s" > "$QUANT/${s}.log" 2>&1 \
          || echo "[FAIL] salmon $s"
    }
    par_each 4 quant_one

    # Gene TPM is the sum of its transcripts' TPM.
    python3 - "$QUANT" "$SAMPLES" "$REF/tx2gene.tsv" "$QUANT" <<'PYEOF'
import sys, os, csv, gzip, collections
quant, samples, tx2gene, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
order = [r[0] for r in csv.reader(open(samples), delimiter='\t')][1:]
t2g = dict(l.rstrip('\n').split('\t')[:2] for l in open(tx2gene))
tpm = collections.defaultdict(dict)
present = []
for s in order:
    p = os.path.join(quant, s, 'quant.sf')
    if not os.path.exists(p):
        continue
    present.append(s)
    for r in csv.DictReader(open(p), delimiter='\t'):
        tpm[r['Name']][s] = float(r['TPM'])
gene = collections.defaultdict(lambda: collections.defaultdict(float))
for t, d in tpm.items():
    g = t2g.get(t)
    if g:
        for s, v in d.items():
            gene[g][s] += v
with gzip.open(os.path.join(out, 'gene_TPM.tsv.gz'), 'wt', newline='') as o:
    w = csv.writer(o, delimiter='\t', lineterminator='\n')
    w.writerow(['gene'] + present)
    for g in sorted(gene):
        w.writerow([g] + ['%.4f' % gene[g][s] for s in present])
print('[quant] %d genes, %d libraries' % (len(gene), len(present)))
PYEOF
fi

if has align; then
    log "stage align"
    need STAR; need samtools
    mkdir -p "$BAM" "$LOGD"
    NT=$(( NTHREADS / 4 )); [ "$NT" -lt 1 ] && NT=1
    align_one () {
        local s=$1 pre=$WORK/tmp_${s}_
        [ -s "$BAM/${s}.bam.bai" ] && return 0
        # alignIntronMax 10000 covers essentially every Arabidopsis intron;
        # outFilterType BySJout keeps only reads whose junctions survive the
        # second pass, which is what makes the junction counts trustworthy.
        STAR --genomeDir "$IDX" \
             --readFilesIn "$CLEAN/${s}_1.clean.fq.gz" "$CLEAN/${s}_2.clean.fq.gz" \
             --readFilesCommand zcat \
             --runThreadN "$NT" \
             --outFileNamePrefix "$pre" \
             --outSAMtype BAM SortedByCoordinate \
             --outSAMattributes NH HI AS nM NM MD \
             --outSAMunmapped Within \
             --outSAMattrIHstart 0 \
             --outFilterType BySJout \
             --outFilterMultimapNmax 20 \
             --outFilterMismatchNmax 999 \
             --outFilterMismatchNoverReadLmax 0.04 \
             --alignIntronMin 20 \
             --alignIntronMax 10000 \
             --alignMatesGapMax 10000 \
             --alignSJoverhangMin 8 \
             --alignSJDBoverhangMin 1 \
             --limitBAMsortRAM 30000000000 \
             > "$WORK/log_star_${s}.txt" 2>&1 \
          || { echo "[FAIL] STAR $s"; return 1; }
        mv "${pre}Aligned.sortedByCoord.out.bam" "$BAM/${s}.bam"
        mv "${pre}Log.final.out"        "$LOGD/${s}.Log.final.out"
        mv "${pre}SJ.out.tab"           "$LOGD/${s}.SJ.out.tab"
        rm -rf "${pre}Log.out" "${pre}Log.progress.out" "${pre}_STARtmp"
        samtools index -@ 4 "$BAM/${s}.bam"
    }
    par_each 4 align_one
fi

log "done"
