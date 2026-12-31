#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Full-genome funannotate2 benchmark: No RNA-seq vs. With RNA-seq
#   1) Neurospora crassa NC12 (GCF_000182925.2, 41.1 Mb) + Illumina RF (SRR12424535)
#   2) Aspergillus niger CBS 513.88 (GCF_000002855.4, 34.4 Mb) + ONT cDNA (SRR38176233)
#
# Host prerequisites for Stage 1 (data download & alignment):
#   datasets (NCBI), unzip, fasterq-dump (sra-tools), hisat2, minimap2, samtools
#   (fastq-dump is also used if NC12_MAX_READS is set)
# Optional for Stage 3 (RefSeq comparison):
#   gffcompare
# ==============================================================================

IMAGE="${IMAGE:-ghcr.io/nextgenusfs/funannotate2:latest}"
WORKDIR="${WORKDIR:-${PWD}/f2_full_benchmark}"
CPUS="${CPUS:-8}"

# Set to "" to download all read pairs for SRR12424535, or e.g. "5000000" to cap
NC12_MAX_READS="${NC12_MAX_READS:-5000000}"

# Leave empty to use funannotate2's default (--max-train-models 5000), or cap e.g. "1500"
MAX_TRAIN_MODELS="${MAX_TRAIN_MODELS:-}"

# Optional: override BUSCO lineage (leave empty for automatic JGI taxonomy lookup)
BUSCO_LINEAGE="${BUSCO_LINEAGE:-}"

DATA_DIR="${WORKDIR}/data"
RUNS_DIR="${WORKDIR}/runs"
LOGS_DIR="${WORKDIR}/logs"
EVAL_DIR="${WORKDIR}/eval"
mkdir -p "${DATA_DIR}/nc12" "${DATA_DIR}/aniger" "${RUNS_DIR}" "${LOGS_DIR}" "${EVAL_DIR}"

# ------------------------------------------------------------------------------
# Stage 1: Download full RefSeq genomes/annotations & align RNA-seq on host
# ------------------------------------------------------------------------------
echo "=== [Stage 1] Preparing datasets in ${DATA_DIR} ==="

# 1A. Neurospora crassa NC12 (GCF_000182925.2) + Illumina RF (SRR12424535)
if [[ ! -s "${DATA_DIR}/nc12/nc12.fna" || ! -s "${DATA_DIR}/nc12/nc12.gff3" ]]; then
    (
        cd "${DATA_DIR}/nc12"
        datasets download genome accession GCF_000182925.2 \
            --include genome,gff3 --filename nc12.zip
        unzip -qo nc12.zip
        cp ncbi_dataset/data/GCF_000182925.2/GCF_000182925.2_NC12_genomic.fna nc12.fna
        cp ncbi_dataset/data/GCF_000182925.2/genomic.gff nc12.gff3
        rm -rf nc12.zip ncbi_dataset README.md md5sum.txt
    )
fi

if [[ ! -s "${DATA_DIR}/nc12/nc12_rnaseq.bam" ]]; then
    (
        cd "${DATA_DIR}/nc12"
        if [[ ! -s SRR12424535_1.fastq || ! -s SRR12424535_2.fastq ]]; then
            if [[ -n "${NC12_MAX_READS}" ]]; then
                fastq-dump --split-files -X "${NC12_MAX_READS}" SRR12424535
            else
                fasterq-dump --split-files -e "${CPUS}" SRR12424535
            fi
        fi
        hisat2-build -p "${CPUS}" nc12.fna nc12_idx > "${LOGS_DIR}/nc12_hisat2_build.log" 2>&1
        hisat2 -p "${CPUS}" --max-intronlen 5000 --rna-strandness RF \
            -x nc12_idx \
            -1 SRR12424535_1.fastq \
            -2 SRR12424535_2.fastq \
            2> "${LOGS_DIR}/nc12_hisat2.log" \
            | samtools sort -@ "${CPUS}" -o nc12_rnaseq.bam
        samtools index -@ "${CPUS}" nc12_rnaseq.bam
    )
fi

# 1B. Aspergillus niger CBS 513.88 (GCF_000002855.4) + ONT cDNA (SRR38176233)
if [[ ! -s "${DATA_DIR}/aniger/aniger.fna" || ! -s "${DATA_DIR}/aniger/aniger.gff3" ]]; then
    (
        cd "${DATA_DIR}/aniger"
        datasets download genome accession GCF_000002855.4 \
            --include genome,gff3 --filename aniger.zip
        unzip -qo aniger.zip
        cp ncbi_dataset/data/GCF_000002855.4/GCF_000002855.4_ASM285v2_genomic.fna aniger.fna
        cp ncbi_dataset/data/GCF_000002855.4/genomic.gff aniger.gff3
        rm -rf aniger.zip ncbi_dataset README.md md5sum.txt
    )
fi

if [[ ! -s "${DATA_DIR}/aniger/aniger_ont.bam" ]]; then
    (
        cd "${DATA_DIR}/aniger"
        if [[ ! -s SRR38176233.fastq ]]; then
            fasterq-dump -e "${CPUS}" SRR38176233
        fi
        minimap2 -ax splice -G 5k -t "${CPUS}" aniger.fna SRR38176233.fastq \
            2> "${LOGS_DIR}/aniger_minimap2.log" \
            | samtools sort -@ "${CPUS}" -o aniger_ont.bam
        samtools index -@ "${CPUS}" aniger_ont.bam
    )
fi

# ------------------------------------------------------------------------------
# Stage 2: Run all 4 full-genome arms inside one funannotate2 Docker session
# ------------------------------------------------------------------------------
echo "=== [Stage 2] Running full-genome funannotate2 train + predict in ${IMAGE} ==="

docker run --rm \
    -v "${WORKDIR}:/data" \
    -w /data \
    -e CPUS="${CPUS}" \
    -e MAX_TRAIN_MODELS="${MAX_TRAIN_MODELS}" \
    -e BUSCO_LINEAGE="${BUSCO_LINEAGE}" \
    "${IMAGE}" bash -euo pipefail -c '
echo "Tool versions inside container:"
funannotate2 --version
annorefine --version
echo ""

TIMING_FILE="/data/logs/timings.tsv"
printf "step\telapsed_sec\n" > "${TIMING_FILE}"

EXTRA_TRAIN_ARGS=()
if [[ -n "${MAX_TRAIN_MODELS}" ]]; then
    EXTRA_TRAIN_ARGS+=(--max-train-models "${MAX_TRAIN_MODELS}")
fi
if [[ -n "${BUSCO_LINEAGE}" ]]; then
    EXTRA_TRAIN_ARGS+=(--busco-lineage "${BUSCO_LINEAGE}")
fi

run_timed() {
    local name="$1"; shift
    echo ">>> [${name}] $(date -u +%FT%TZ): $*"
    SECONDS=0
    "$@" 2>&1 | tee "/data/logs/${name}.log"
    local elapsed="${SECONDS}"
    printf "%s\t%s\n" "${name}" "${elapsed}" >> "${TIMING_FILE}"
    echo "<<< [${name}] finished in ${elapsed}s"
}

# --- Benchmark 1: Neurospora crassa NC12 (41.1 Mb, Illumina RF) ---
run_timed nc12_norna_train \
    funannotate2 train \
        -f /data/data/nc12/nc12.fna \
        -s "Neurospora crassa" \
        -o /data/runs/nc12_norna \
        --cpus "${CPUS}" \
        "${EXTRA_TRAIN_ARGS[@]}"

run_timed nc12_norna_predict \
    funannotate2 predict \
        -i /data/runs/nc12_norna \
        --cpus "${CPUS}"

run_timed nc12_rna_train \
    funannotate2 train \
        -f /data/data/nc12/nc12.fna \
        -s "Neurospora crassa" \
        -o /data/runs/nc12_rna \
        --bam /data/data/nc12/nc12_rnaseq.bam \
        --bam-library RF \
        --cpus "${CPUS}" \
        "${EXTRA_TRAIN_ARGS[@]}"

run_timed nc12_rna_predict \
    funannotate2 predict \
        -i /data/runs/nc12_rna \
        --bam /data/data/nc12/nc12_rnaseq.bam \
        --bam-library RF \
        --cpus "${CPUS}"

# --- Benchmark 2: Aspergillus niger CBS 513.88 (34.4 Mb, ONT cDNA auto) ---
run_timed aniger_norna_train \
    funannotate2 train \
        -f /data/data/aniger/aniger.fna \
        -s "Aspergillus niger" \
        -o /data/runs/aniger_norna \
        --cpus "${CPUS}" \
        "${EXTRA_TRAIN_ARGS[@]}"

run_timed aniger_norna_predict \
    funannotate2 predict \
        -i /data/runs/aniger_norna \
        --cpus "${CPUS}"

run_timed aniger_ont_train \
    funannotate2 train \
        -f /data/data/aniger/aniger.fna \
        -s "Aspergillus niger" \
        -o /data/runs/aniger_ont \
        --long-reads-bam /data/data/aniger/aniger_ont.bam \
        --long-reads-library auto \
        --cpus "${CPUS}" \
        "${EXTRA_TRAIN_ARGS[@]}"

run_timed aniger_ont_predict \
    funannotate2 predict \
        -i /data/runs/aniger_ont \
        --long-reads-bam /data/data/aniger/aniger_ont.bam \
        --long-reads-library auto \
        --cpus "${CPUS}"
'

# ------------------------------------------------------------------------------
# Stage 3: Summary & RefSeq accuracy evaluation (gffcompare if available)
# ------------------------------------------------------------------------------
echo ""
echo "=== [Stage 3] Timings ==="
column -t "${LOGS_DIR}/timings.tsv" || cat "${LOGS_DIR}/timings.tsv"

if command -v gffcompare >/dev/null 2>&1; then
    echo ""
    echo "=== Running gffcompare against RefSeq ==="
    for pair in \
        "nc12_norna:${DATA_DIR}/nc12/nc12.gff3:${RUNS_DIR}/nc12_norna/predict_results/Neurospora_crassa.gff3" \
        "nc12_rna:${DATA_DIR}/nc12/nc12.gff3:${RUNS_DIR}/nc12_rna/predict_results/Neurospora_crassa.gff3" \
        "aniger_norna:${DATA_DIR}/aniger/aniger.gff3:${RUNS_DIR}/aniger_norna/predict_results/Aspergillus_niger.gff3" \
        "aniger_ont:${DATA_DIR}/aniger/aniger.gff3:${RUNS_DIR}/aniger_ont/predict_results/Aspergillus_niger.gff3"; do
        IFS=":" read -r label ref pred <<< "${pair}"
        gffcompare -r "${ref}" -o "${EVAL_DIR}/${label}" "${pred}"
        echo "--- ${label} ---"
        grep -E '^(#= Summary|     (Base|Exon|Intron|Intron chain|Transcript|Locus) level)' \
            "${EVAL_DIR}/${label}.stats" || cat "${EVAL_DIR}/${label}.stats"
    done
else
    echo ""
    echo "NOTE: gffcompare not found on PATH; inspect RefSeq stats manually or compare:"
    echo "  NC12:    ${RUNS_DIR}/nc12_{norna,rna}/predict_results/Neurospora_crassa.gff3 vs ${DATA_DIR}/nc12/nc12.gff3"
    echo "  A.niger: ${RUNS_DIR}/aniger_{norna,ont}/predict_results/Aspergillus_niger.gff3 vs ${DATA_DIR}/aniger/aniger.gff3"
fi

echo ""
echo "=== Consensus winners & BUSCO summaries from predict logs ==="
for arm in nc12_norna nc12_rna aniger_norna aniger_ont; do
    echo "--- ${arm} ---"
    grep -A 1 "consensus gene models derived from these sources" "${LOGS_DIR}/${arm}_predict.log" || true
    grep -A 6 "Assembly completeness:" "${LOGS_DIR}/${arm}_predict.log" || true
done
