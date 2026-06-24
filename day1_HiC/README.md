# Day 1. Hi-C: от сырых ридов до .hic карты

Пайплайн для обработки paired-end Hi-C ридов четырёх образцов макрофагов
(MoPh7, MoPh11, MoPh14, MoPh15) — от скачивания FASTQ до `.hic` файла в Juicebox.

Полный автоматизированный пайплайн: [`scripts/hic_pipeline.sh`](scripts/hic_pipeline.sh)

## Окружение

```bash
conda activate fastqc
```

## Референсный геном

Использован T2T CHM13 (T2T_human.fna), индексированный BWA.
Файл сайтов рестрикции для фермента MboI создан скриптом Juicer:

```bash
python3 tools/juicer/misc/generate_site_positions.py \
  MboI T2T_human ref/T2T_human.fna
```

## Шаги пайплайна

### 1. Скачивание FASTQ

```bash
# Пробелы в именах файлов на сервере требуют URL-кодирования
wget --no-check-certificate \
  -O data/raw/MoPh7_R1.fastq.gz \
  "https://genedev.bionet.nsc.ru/ftp/_RawReads/2025-05-23MyGenetics/Copy%20of%20MoPh7_S85_L001_R1_001.fastq.gz"
```

### 2. FastQC

```bash
fastqc -t 2 data/raw/MoPh7_R1.fastq.gz data/raw/MoPh7_R2.fastq.gz \
  -o results/fastqc_raw/MoPh7/
```

### 3. Обрезка адаптеров (cutadapt)

```bash
cutadapt \
  -j "$THREADS" \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  -q 20 --minimum-length 20 \
  -o data/trimmed/MoPh7_R1_trimmed.fastq.gz \
  -p data/trimmed/MoPh7_R2_trimmed.fastq.gz \
  data/raw/MoPh7_R1.fastq.gz data/raw/MoPh7_R2.fastq.gz
```

### 4. Запуск Juicer

Juicer ожидает файлы в `fastq/` и `splits/`. Trimmed FASTQ копируются в `splits/`,
в `fastq/` кладутся симлинки:

```bash
cp R1_trimmed.fastq.gz data/juicer/MoPh7/splits/
ln -sf $(realpath splits/R1.fastq.gz) data/juicer/MoPh7/fastq/R1.fastq.gz

bash juicer.sh \
  -d data/juicer/MoPh7 \
  -g T2T_human \
  -z ref/T2T_human.fna \
  -y ref/T2T_human_MboI.txt \
  -p ref/chrom.sizes \
  -s MboI \
  -t "$THREADS"
```

### 5. Копирование результата

```bash
cp data/juicer/MoPh7/aligned/inter_30.hic results/hic/MoPh7.inter_30.hic
```

## Запуск для всех образцов

```bash
bash scripts/hic_pipeline.sh
```

## Результаты

```
results/hic/MoPh7.inter_30.hic
results/hic/MoPh11.inter_30.hic
results/hic/MoPh14.inter_30.hic
results/hic/MoPh15.inter_30.hic
```

Открыть в Juicebox: `java -jar tools/Juicebox.jar`
