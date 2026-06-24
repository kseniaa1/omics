#!/usr/bin/env bash
# =============================================================================
# Hi-C pipeline: raw paired-end reads → .hic files (Juicer)
# Образцы: MoPh7, MoPh11, MoPh14, MoPh15
# =============================================================================
set -euo pipefail

# ---------------------------------------------------------------------------
# 0. НАСТРОЙКИ
# ---------------------------------------------------------------------------
BASE_FTP="https://genedev.bionet.nsc.ru/ftp/_RawReads/2025-05-23MyGenetics"

REF_GENOME="/home/ksu/hic/hw1/ref/T2T_human.fna"
CHROM_SIZES="/home/ksu/hic/hw1/ref/chrom.sizes"

JUICER_DIR="/root/miniconda3/envs/fastqc/share/juicer-1.6-0/scripts/CPU"
JUICER_TOOLS="/root/miniconda3/envs/fastqc/share/juicer-1.6-0/juicer_tools.jar"

RE_ENZYME="MboI"
RE_SITES="/home/ksu/hic/hw1/ref/T2T_human_MboI.txt"

THREADS=$(nproc)

# ---------------------------------------------------------------------------
# 1. МАССИВ ОБРАЗЦОВ
#    Все файлы на сервере имеют префикс "Copy of "
# ---------------------------------------------------------------------------
declare -A R1 R2
R1[MoPh7]="Copy of MoPh7_S85_L001_R1_001.fastq.gz"
R2[MoPh7]="Copy of MoPh7_S85_L001_R2_001.fastq.gz"

R1[MoPh11]="Copy of MoPh11_S86_L001_R1_001.fastq.gz"
R2[MoPh11]="Copy of MoPh11_S86_L001_R2_001.fastq.gz"

R1[MoPh14]="Copy of MoPh14_S87_L001_R1_001.fastq.gz"
R2[MoPh14]="Copy of MoPh14_S87_L001_R2_001.fastq.gz"

R1[MoPh15]="Copy of MoPh15_S88_L001_R1_001.fastq.gz"
R2[MoPh15]="Copy of MoPh15_S88_L001_R2_001.fastq.gz"

SAMPLES=(MoPh7 MoPh11 MoPh14 MoPh15)

# ---------------------------------------------------------------------------
# 2. СТРУКТУРА ДИРЕКТОРИЙ
# ---------------------------------------------------------------------------
mkdir -p data/raw \
         results/fastqc_raw \
         results/cutadapt \
         results/hic

# ---------------------------------------------------------------------------
# 3. ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
# ---------------------------------------------------------------------------
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

check_tool() {
    command -v "$1" &>/dev/null \
        || { echo "ОШИБКА: $1 не найден."; exit 1; }
}

# ---------------------------------------------------------------------------
# 4. ПРОВЕРКА ЗАВИСИМОСТЕЙ
# ---------------------------------------------------------------------------
log "=== Проверка зависимостей ==="
for tool in wget fastqc cutadapt bwa samtools java; do
    check_tool "$tool"
done
[[ -f "$JUICER_DIR/juicer.sh" ]] \
    || { echo "ОШИБКА: juicer.sh не найден в $JUICER_DIR"; exit 1; }
[[ -f "$JUICER_TOOLS" ]] \
    || { echo "ОШИБКА: juicer_tools.jar не найден: $JUICER_TOOLS"; exit 1; }
[[ -f "$REF_GENOME" ]] \
    || { echo "ОШИБКА: референсный геном не найден: $REF_GENOME"; exit 1; }
[[ -f "$RE_SITES" ]] \
    || { echo "ОШИБКА: файл сайтов рестрикции не найден: $RE_SITES"; exit 1; }
log "Все зависимости найдены."

# ---------------------------------------------------------------------------
# 5. ОСНОВНОЙ ЦИКЛ
# ---------------------------------------------------------------------------
for SAMPLE in "${SAMPLES[@]}"; do
    log "=========================================="
    log "=== Обработка образца: $SAMPLE ==="
    log "=========================================="

    R1_FILE="${R1[$SAMPLE]}"
    R2_FILE="${R2[$SAMPLE]}"
    RAW_DIR="data/raw"

    # -----------------------------------------------------------------------
    # 5.1 Скачивание FASTQ
    # -----------------------------------------------------------------------
    log "[$SAMPLE] Скачивание ридов..."

    for FNAME in "$R1_FILE" "$R2_FILE"; do
        DEST="$RAW_DIR/$FNAME"
        if [[ -f "$DEST" && -s "$DEST" ]]; then
            log "[$SAMPLE] $FNAME уже существует, пропускаем."
        else
            # Удаляем пустой файл если был создан предыдущей неудачной попыткой
            [[ -f "$DEST" ]] && rm -f "$DEST"

            # URL-кодирование пробелов
            ENCODED=$(python3 -c \
                "import urllib.parse,sys; print(urllib.parse.quote(sys.argv[1]))" \
                "$FNAME")

            wget --no-check-certificate \
                 -q --show-progress \
                 -O "$DEST" \
                 "${BASE_FTP}/${ENCODED}"

            log "[$SAMPLE] Скачан: $FNAME ($(du -sh "$DEST" | cut -f1))"
        fi
    done

    # -----------------------------------------------------------------------
    # 5.2 FastQC на сырых ридах
    # -----------------------------------------------------------------------
    log "[$SAMPLE] FastQC (сырые риды)..."
    FASTQC_RAW_DIR="results/fastqc_raw/${SAMPLE}"
    mkdir -p "$FASTQC_RAW_DIR"

    fastqc -t 2 \
           "$RAW_DIR/$R1_FILE" \
           "$RAW_DIR/$R2_FILE" \
           -o "$FASTQC_RAW_DIR" \
           --quiet
    log "[$SAMPLE] FastQC завершён → $FASTQC_RAW_DIR"

    # -----------------------------------------------------------------------
    # 5.3 Обрезка адаптеров (cutadapt)
    # -----------------------------------------------------------------------
    log "[$SAMPLE] cutadapt — обрезка адаптеров..."
    TRIM_DIR="data/trimmed/${SAMPLE}"
    mkdir -p "$TRIM_DIR"

    R1_TRIM="$TRIM_DIR/${SAMPLE}_R1_trimmed.fastq.gz"
    R2_TRIM="$TRIM_DIR/${SAMPLE}_R2_trimmed.fastq.gz"
    CUTADAPT_LOG="results/cutadapt/${SAMPLE}_cutadapt.log"

    cutadapt \
        -j "$THREADS" \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        -q 20 \
        --minimum-length 20 \
        -o "$R1_TRIM" \
        -p "$R2_TRIM" \
        "$RAW_DIR/$R1_FILE" \
        "$RAW_DIR/$R2_FILE" \
        > "$CUTADAPT_LOG" 2>&1

    log "[$SAMPLE] cutadapt завершён → $CUTADAPT_LOG"

    # -----------------------------------------------------------------------
    # 5.4 Подготовка директории для Juicer
    #
    # Juicer CPU ожидает FASTQ в двух местах одновременно:
    #   fastq/   — для детектирования наличия файлов
    #   splits/  — для фактического выравнивания BWA
    # Кладём реальные копии в splits/, в fastq/ — симлинки.
    # -----------------------------------------------------------------------
    log "[$SAMPLE] Подготовка директории Juicer..."
    JUICER_SAMPLE_DIR="data/juicer/${SAMPLE}"
    JUICER_FASTQ_DIR="$JUICER_SAMPLE_DIR/fastq"
    JUICER_SPLITS_DIR="$JUICER_SAMPLE_DIR/splits"
    mkdir -p "$JUICER_FASTQ_DIR" "$JUICER_SPLITS_DIR"

    # Копируем trimmed FASTQ в splits/ (BWA читает отсюда)
    cp "$R1_TRIM" "$JUICER_SPLITS_DIR/${SAMPLE}_R1.fastq.gz"
    cp "$R2_TRIM" "$JUICER_SPLITS_DIR/${SAMPLE}_R2.fastq.gz"

    # Симлинки в fastq/ чтобы Juicer обнаружил файлы
    ln -sf "$(realpath "$JUICER_SPLITS_DIR/${SAMPLE}_R1.fastq.gz")" \
           "$JUICER_FASTQ_DIR/${SAMPLE}_R1.fastq.gz"
    ln -sf "$(realpath "$JUICER_SPLITS_DIR/${SAMPLE}_R2.fastq.gz")" \
           "$JUICER_FASTQ_DIR/${SAMPLE}_R2.fastq.gz"

    log "[$SAMPLE] Файлы скопированы в $JUICER_SPLITS_DIR"

    # -----------------------------------------------------------------------
    # 5.5 Запуск Juicer (CPU)
    # -----------------------------------------------------------------------
    log "[$SAMPLE] Запуск Juicer..."

    bash "$JUICER_DIR/juicer.sh" \
        -d "$JUICER_SAMPLE_DIR" \
        -g T2T_human \
        -z "$REF_GENOME" \
        -y "$RE_SITES" \
        -p "$CHROM_SIZES" \
        -s "$RE_ENZYME" \
        -t "$THREADS" \
        -D "$JUICER_DIR" \
        2>&1 | tee "$JUICER_SAMPLE_DIR/${SAMPLE}_juicer.log"

    # -----------------------------------------------------------------------
    # 5.6 Проверка и копирование .hic
    # -----------------------------------------------------------------------
    HIC_SRC="$JUICER_SAMPLE_DIR/aligned/inter_30.hic"
    HIC_DST="results/hic/${SAMPLE}.inter_30.hic"

    if [[ -f "$HIC_SRC" ]]; then
        cp "$HIC_SRC" "$HIC_DST"
        log "[$SAMPLE] ✅ .hic скопирован: $HIC_DST"
    else
        log "[$SAMPLE] ❌ inter_30.hic не найден в $JUICER_SAMPLE_DIR/aligned/"
        log "[$SAMPLE]    Проверьте лог: $JUICER_SAMPLE_DIR/${SAMPLE}_juicer.log"
        exit 1
    fi

    log "[$SAMPLE] === Образец $SAMPLE обработан успешно ==="
done

# ---------------------------------------------------------------------------
# 6. ИТОГОВЫЙ ОТЧЁТ
# ---------------------------------------------------------------------------
log ""
log "=== Пайплайн завершён ==="
log "Итоговые .hic файлы:"
for SAMPLE in "${SAMPLES[@]}"; do
    HIC="results/hic/${SAMPLE}.inter_30.hic"
    if [[ -f "$HIC" ]]; then
        SIZE=$(du -sh "$HIC" | cut -f1)
        log "  ✅ $HIC  ($SIZE)"
    else
        log "  ❌ $HIC  — ОТСУТСТВУЕТ"
    fi
done
log ""
log "FastQC отчёты:  results/fastqc_raw/"
log "Cutadapt логи: results/cutadapt/"
log "Откройте .hic файлы в Juicebox для визуального сравнения."
