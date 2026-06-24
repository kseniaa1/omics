# omics

Пайплайны для анализа омиксных данных макрофагов (MoPh7, MoPh11, MoPh14, MoPh15).

Референсный геном: T2T CHM13 (T2T_human.fna)

## Структура репозитория

```
omics/
├── day1_HiC/            # Hi-C: получение .hic карт через Juicer
├── day2_RNAseq_CAGEseq/ # RNA-seq и CAGE-seq: выравнивание, треки покрытия
└── day3_ChIPseq/        # ChIP-seq: гистоновые метки, peak calling MACS3
```

## Окружение

```bash
conda create -n hic_practice -c conda-forge -c bioconda \
  fastqc cutadapt bwa samtools star bedtools \
  ucsc-bedgraphtobigwig macs3 openjdk=11 wget requests tqdm

conda activate hic_practice
```

## Данные

Исходные данные и результаты в репозитории не хранятся.
