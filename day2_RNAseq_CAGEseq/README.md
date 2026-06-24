# Day 2. RNA-seq и CAGE-seq: выравнивание и треки покрытия

Выравнивание paired-end RNA-seq и single-end CAGE-seq ридов на T2T геном,
получение bigWig треков для IGV. Образцы: MoPh7, MoPh11, MoPh14, MoPh15.

## Окружение

```bash
conda activate hic_practice
```

## Подготовка STAR индекса

```bash
STAR \
  --runThreadN 4 \
  --runMode genomeGenerate \
  --genomeDir ../day1_HiC/data/reference/star_index \
  --genomeFastaFiles ../day1_HiC/data/reference/T2T_human.fna \
  --genomeSAindexNbases 13
```

## RNA-seq (paired-end, STAR)

### Выравнивание

```bash
STAR \
  --runThreadN 8 \
  --genomeDir "$STAR_INDEX" \
  --readFilesIn MoPh7_R1.fastq.gz MoPh7_R2.fastq.gz \
  --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix results/star/rnaseq/MoPh7_

mv results/star/rnaseq/MoPh7_Aligned.sortedByCoord.out.bam \
   results/star/rnaseq/MoPh7.rnaseq.STAR.bam

samtools index results/star/rnaseq/MoPh7.rnaseq.STAR.bam
```

### Фильтрация MAPQ >= 30

```bash
samtools view -@ 8 -b -q 30 \
  results/star/rnaseq/MoPh7.rnaseq.STAR.bam \
  > results/star/rnaseq/MoPh7.rnaseq.STAR.q30.bam

samtools index results/star/rnaseq/MoPh7.rnaseq.STAR.q30.bam
```

### bigWig трек

`-split` обязателен — учитывает сплайс-джанкции:

```bash
bedtools genomecov -ibam MoPh7.rnaseq.STAR.bam -bg -split \
  > MoPh7.rnaseq.STAR.bedGraph

sort -k1,1 -k2,2n MoPh7.rnaseq.STAR.bedGraph \
  > MoPh7.rnaseq.STAR.sorted.bedGraph

bedGraphToBigWig MoPh7.rnaseq.STAR.sorted.bedGraph chrom.sizes \
  MoPh7.rnaseq.STAR.bw
```

## Сравнение STAR vs BWA для RNA-seq

BWA не учитывает сайты сплайсинга — используем для сравнения:

```bash
bwa mem -t 8 T2T_human.fna R1.fastq.gz R2.fastq.gz \
  | samtools sort -@ 8 -o MoPh7.rnaseq.BWA.bam

samtools view -@ 8 -b -q 30 MoPh7.rnaseq.BWA.bam \
  > MoPh7.rnaseq.BWA.q30.bam
```

В IGV видно: BWA не разбивает риды по экзон-интронным границам,
STAR правильно показывает сплайс-джанкции.

## CAGE-seq (single-end, STAR)

Один файл вместо двух:

```bash
STAR \
  --runThreadN 8 \
  --genomeDir "$STAR_INDEX" \
  --readFilesIn MoPh7_cage_R1.fastq.gz \
  --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix results/star/cage/MoPh7_
```

## Запуск для всех образцов

```bash
bash scripts/run_all_star_tracks.sh

# Принудительный перезапуск:
FORCE=1 bash scripts/run_all_star_tracks.sh
```

## Результаты

```
results/star/rnaseq/MoPh7.rnaseq.STAR.bam
results/star/rnaseq/MoPh7.rnaseq.STAR.q30.bam
results/tracks/rnaseq/MoPh7.rnaseq.STAR.bw
results/tracks/bwa/MoPh7.rnaseq.BWA.q30.bw
results/star/cage/MoPh7.cage.STAR.bam
results/tracks/cage/MoPh7.cage.STAR.bw
```
