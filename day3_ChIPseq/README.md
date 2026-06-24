# Day 3. ChIP-seq: гистоновые метки, треки покрытия, MACS3

Пайплайн для ChIP-seq образца MoPh7: выравнивание BWA, фильтрация, bigWig треки,
peak calling MACS3. Метки: H3K9me3, H3K27Ac, H2A119Ub, CTCF.

## Окружение

```bash
conda activate hic_practice

# MACS3 требует Python <= 3.10 (баг с Python 3.13):
conda create -n macs3_env python=3.10 -y
conda activate macs3_env
pip install macs3
```

## Переменные

```bash
SAMPLE="MoPh7_H3K9me3"
THREADS=8
BWA_INDEX="../day1_HiC/data/reference/T2T_human.fna"
CHROM_SIZES="../day1_HiC/data/reference/chrom.sizes"
OUT="results/alignments/${SAMPLE}"
```

## Шаги пайплайна

### 1. Обрезка адаптеров

```bash
cutadapt \
  -j "$THREADS" \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  -m 70 \
  -o "${OUT}/FilteredReads/R1.cln.fq.gz" \
  -p "${OUT}/FilteredReads/R2.cln.fq.gz" \
  R1.fastq.gz R2.fastq.gz
```

### 2. Выравнивание BWA

```bash
bwa mem -t "$THREADS" "$BWA_INDEX" \
  R1.cln.fq.gz R2.cln.fq.gz \
  | samtools view -b - \
  | samtools sort -@ "$THREADS" -o "${OUT}/${SAMPLE}.sorted.bam"

samtools index -@ "$THREADS" "${OUT}/${SAMPLE}.sorted.bam"
```

### 3. Фильтрация MAPQ >= 30 + proper pairs

```bash
samtools view -@ "$THREADS" -b -q 30 -f 0x2 \
  "${OUT}/${SAMPLE}.sorted.bam" \
  > "${OUT}/${SAMPLE}.q30.bam"

samtools index -@ "$THREADS" "${OUT}/${SAMPLE}.q30.bam"
```

### 4. bigWig трек покрытия

```bash
bedtools genomecov -ibam "${SAMPLE}.q30.bam" -bg \
  > "${SAMPLE}.q30.bedGraph"

sort -k1,1 -k2,2n "${SAMPLE}.q30.bedGraph" \
  > "${SAMPLE}.q30.sorted.bedGraph"

bedGraphToBigWig "${SAMPLE}.q30.sorted.bedGraph" \
  "$CHROM_SIZES" "${SAMPLE}.q30.bw"
```

### 5. MACS3 peak calling

H3K9me3 и H2A119Ub — broad peaks:

```bash
macs3 callpeak \
  -t MoPh7_H3K9me3.q30.bam \
  -c MoPh7_input.q30.bam \
  -f BAM -g hs -n MoPh7_H3K9me3 \
  --outdir results/macs/MoPh7_H3K9me3 \
  --broad --broad-cutoff 0.1 \
  -B --SPMR
```

H3K27Ac и CTCF — narrow peaks (без `--broad`):

```bash
macs3 callpeak \
  -t MoPh7_H3K27Ac.q30.bam \
  -c MoPh7_input.q30.bam \
  -f BAM -g hs -n MoPh7_H3K27Ac \
  --outdir results/macs/MoPh7_H3K27Ac \
  -B --SPMR
```

### 6. Fold Enrichment трек

```bash
macs3 bdgcmp \
  -t MoPh7_H3K9me3_treat_pileup.bdg \
  -c MoPh7_H3K9me3_control_lambda.bdg \
  --o-prefix MoPh7_H3K9me3_FE -m FE

sort -k1,1 -k2,2n MoPh7_H3K9me3_FE_FE.bdg \
  > MoPh7_H3K9me3_FE.sorted.bdg

bedGraphToBigWig MoPh7_H3K9me3_FE.sorted.bdg \
  "$CHROM_SIZES" MoPh7_H3K9me3_FE.bw
```

## Готовые BAM (если не хватает RAM для BWA)

BWA на T2T геноме требует ~30 GB RAM. Готовые q30.bam можно скачать:

```bash
BASE="https://genedev.bionet.nsc.ru/ftp/by_User/DashaPanchenko/OMICS_course_spring_2026/day3/alignments"

for SAMPLE in MoPh7_H3K9me3 MoPh7_H3K27Ac MoPh7_H2A119Ub \
              MoPh7_CTCF MoPh7_input MoPh7_CTCF_input; do
  mkdir -p "results/alignments/${SAMPLE}"
  wget --no-check-certificate -P "results/alignments/${SAMPLE}" \
    "${BASE}/${SAMPLE}.q30.bam" \
    "${BASE}/${SAMPLE}.q30.bam.bai"
done
```

## Результаты

```
results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.q30.bam
results/tracks/MoPh7_H3K9me3.q30.bw
results/macs/MoPh7_H3K9me3/MoPh7_H3K9me3_FE.bw
results/macs/MoPh7_H3K9me3/MoPh7_H3K9me3_peaks.broadPeak
results/macs/MoPh7_H3K27Ac/MoPh7_H3K27Ac_peaks.narrowPeak
results/macs/MoPh7_CTCF/MoPh7_CTCF_peaks.narrowPeak
```

## Визуализация в IGV

Открыть на регионе `chr1:1,655,000-1,685,000` — здесь хорошо видна разница
между метками: H3K9me3 низкий (эухроматин), CTCF острый узкий пик,
H2A119Ub широкий домен, H3K27Ac узкие пики на промоторах.

Важно: если сигнал ChIP совпадает с input — это артефакт картирования повторов.
Для анализа использовать FE.bw, а не q30.bw.
