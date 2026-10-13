
# Lab Notebook Wiki - Test 2

**Name:** Jigyasa Somani

**Server:** ISAAC, sphinx

**Course:** EPP 622 - Bioinformatics Applications

## Setup

**Create the Test 2 working directory.**

```bash
mkdir -p /lustre/isaac24/proj/UTK0505/jsomani/test2
```

**Move into the working directory.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
```

**Create directories to organize the input files.**

```bash
mkdir -p raw_data ref check
```

**Create symbolic links to the eight supplied FASTQ files.**

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz raw_data/
```

**Check the supplied yeast reference genome and index files in the ref directory.**

```bash
ls -lh ref/
```

The reference genome `sacCer3.fa` and its index files were already present in the `ref` directory.

**Check the files provided for SNP evaluation.**

```bash
ls -lh check/
```

The `check` directory contains `evaluate_snps_v4.py` and `truth_snps.vcf`.

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

**Move into the Test 2 working directory and activate the SNP calling Conda environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```

**Create a directory to store FastQC and MultiQC results.**

```bash
mkdir -p 01_fastqc
```

**Move into the FastQC directory.**

```bash
cd 01_fastqc
```

**Create a Bash script to run FastQC and MultiQC.**

```bash
nano 01_run_fastqc.sh
```

**The following script runs FastQC on all eight raw FASTQ files and combines the results using MultiQC.**

```bash
#!/bin/bash

for FILE in ../raw_data/*fastq.gz
do
    fastqc -t 2 "$FILE" -o .
done

multiqc . -o .
```

**Execute the Bash script.**

```bash
bash 01_run_fastqc.sh
```

**Move into the raw data directory to calculate the exact read and base counts.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2/raw_data
```

**Calculate the total reads, total bases, and average read length for each FASTQ file.**

```bash
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This command gives the total reads, total bases, and average read length for each FASTQ file. R1 and R2 values were added together for each sample.

### Results

**MultiQC report path and name:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/01_fastqc/multiqc_report.html`

| **Sample** | **Total reads (R1 + R2)** | **Total bases (R1 + R2)** | **Quality issues?** |
| ---------- | -----------------------: | -----------------------: | ------------------- |
| A | 1,609,300 | 241,395,000 | No major quality issues |
| B | 321,860 | 48,279,000 | Low read count; potentially low coverage |
| C | 1,609,300 | 241,395,000 | Adapter contamination and poly-G issues |
| D | 1,609,300 | 241,395,000 | Low sequencing quality |

**Observations:**

Sample A showed no major quality issues and was considered the problem-free sample.

Sample B had substantially fewer reads than the other samples, suggesting that it may have lower sequencing coverage.

Sample C showed adapter contamination and poly-G issues, indicating the need for trimming.

Sample D showed low sequencing quality, which may affect subsequent alignment and SNP calling.


## Step 2: Read Trimming and Filtering (fastp)

### Commands

**Move into the Test 2 working directory and activate the SNP calling environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```

**Create directories for the trimmed FASTQ files, fastp reports, and quality-control results.**

```bash
mkdir -p 02_fastp/trimmed 02_fastp/reports 02_fastp/trimmed_qc
```

**Create a Bash script to run fastp on all four samples.**

```bash
nano 02_fastp/02_run_fastp.sh
```

**The following script uses a loop to process Samples A, B, C, and D. Paired-end adapter detection and poly-G trimming were enabled. Quality filtering was applied with a Phred quality threshold of 20 and a minimum read length of 30 bp.**

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    fastp \
        -i raw_data/Sample_${SAMPLE}_R1.fastq.gz \
        -I raw_data/Sample_${SAMPLE}_R2.fastq.gz \
        -o 02_fastp/trimmed/Sample_${SAMPLE}_R1.trimmed.fastq.gz \
        -O 02_fastp/trimmed/Sample_${SAMPLE}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --qualified_quality_phred 20 \
        --length_required 30 \
        --thread 2 \
        --html 02_fastp/reports/Sample_${SAMPLE}.fastp.html \
        --json 02_fastp/reports/Sample_${SAMPLE}.fastp.json
done
```

**Execute the fastp script.**

```bash
bash 02_fastp/02_run_fastp.sh
```

**Check the trimmed FASTQ files and fastp reports.**

```bash
ls -lh 02_fastp/trimmed/
ls -lh 02_fastp/reports/
```

**Run FastQC on the trimmed FASTQ files to examine their quality after trimming.**

```bash
fastqc -t 2 02_fastp/trimmed/*.fastq.gz -o 02_fastp/trimmed_qc/
```

**Generate a MultiQC report using only the trimmed-read FastQC results, without including the fastp JSON files.**

```bash
multiqc 02_fastp/trimmed_qc/ -o 02_fastp/trimmed_qc/
```

**Move into the trimmed reads directory to calculate the exact number of reads, total bases, and average read length.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2/02_fastp/trimmed
```

**Count the reads, bases, and average read length for each trimmed FASTQ file.**

```bash
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This command gives the total reads, total bases, and average read length for each file. R1 and R2 values were combined for each sample.

### Results

**MultiQC report path and name:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/02_fastp/trimmed_qc/multiqc_report.html`

For each sample, R1 and R2 reads were added together.

| **Sample** | **Reads before** | **Reads after** | **Mean length before** | **Mean length after** |
| ---------- | ----------------: | ---------------: | ----------------------: | ---------------------: |
| A | 1,609,300 | 1,609,300 | 150 bp | 150.0 bp |
| B | 321,860 | 321,860 | 150 bp | 150.0 bp |
| C | 1,609,300 | 1,577,258 | 150 bp | 125.9 bp |
| D | 1,609,300 | 718 | 150 bp | 70.4 bp |

**Observations:**

Sample A retained all reads after trimming, with almost no change in average read length.

Sample B also retained all reads, but its total read count remained much lower than the other samples.

Sample C lost 32,042 reads after trimming, and the average read length decreased from 150 bp to approximately 125.9 bp. This is consistent with the removal of unwanted sequences, including adapters and poly-G tails.

Sample D experienced severe read loss after quality filtering. Only 718 reads remained, with an average length of 70.4 bp. This indicates that most of the original reads did not meet the filtering requirements and may affect downstream SNP calling.


## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

I aligned the trimmed paired-end reads from Samples A, B, C, and D to the yeast reference genome (`sacCer3.fa`) using bwa-mem2. I used a Bash loop to process all four samples, then sorted and indexed the BAM files using samtools.

First, I created the alignment script:

```bash
mkdir -p 03_bwamem2
nano 03_bwamem2/03_run_alignment.sh
```

The script contained:

```bash
#!/bin/bash
set -e
set -o pipefail

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    bwa-mem2 mem -t 2 \
        ref/sacCer3.fa \
        02_fastp/trimmed/Sample_${SAMPLE}_R1.trimmed.fastq.gz \
        02_fastp/trimmed/Sample_${SAMPLE}_R2.trimmed.fastq.gz \
        | samtools sort -@ 2 \
        -o 03_bwamem2/Sample_${SAMPLE}.sorted.bam -

    samtools index 03_bwamem2/Sample_${SAMPLE}.sorted.bam
done
```

I ran the script and checked the output files:

```bash
bash 03_bwamem2/03_run_alignment.sh
ls -lh 03_bwamem2/
```

All four samples produced sorted BAM files and their corresponding `.bai` index files.

Next, I calculated alignment statistics using samtools flagstat, stats, and coverage.

I created a second script:

```bash
mkdir -p 03_bwamem2/stats
nano 03_bwamem2/03_run_stats.sh
```

The script contained:

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    samtools flagstat \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.flagstat.txt

    samtools stats \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.stats.txt

    samtools coverage \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

I executed the statistics script:

```bash
bash 03_bwamem2/03_run_stats.sh
```

I generated a MultiQC report to summarize the alignment results:

```bash
multiqc 03_bwamem2/stats/ -o 03_bwamem2/
```

I calculated the genome-wide mean depth using the samtools coverage output, weighting each reference sequence by its length:

```bash
for SAMPLE in A B C D
do
    echo -n "Sample $SAMPLE: "
    awk 'NR>1 {length_sum+=$3-$2+1; depth_sum+=$7*($3-$2+1)} END {printf "%.4f X\n",depth_sum/length_sum}' 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

### Results

MultiQC report path and name: `03_bwamem2/multiqc_report.html`

| **Sample** | **% mapped** | **% properly paired** | **Mean depth** |
| ---------- | ------------ | --------------------- | -------------- |
| A | 100.00% | 100.00% | 19.9954× |
| B | 100.00% | 100.00% | 3.9992× |
| C | 100.00% | 100.00% | 16.4439× |
| D | 100.00% | 100.00% | 0.0042× |

All four samples showed a 100% mapping rate for the reads remaining after trimming. Sample A had approximately 20× mean depth, while Sample B had lower depth of approximately 4×, which may affect SNP detection. Sample C maintained approximately 16.4× depth after trimming.

Sample D had extremely low mean depth (0.0042×) because most reads were removed during quality filtering. Although all remaining reads mapped, the low sequencing depth makes reliable SNP detection unlikely.

The results show that a high mapping percentage does not necessarily mean a sample has sufficient coverage for reliable SNP calling.


## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

I used bwa-mem2 to align the trimmed paired-end reads of Samples A, B, C, and D against the yeast reference genome (`sacCer3.fa`). I used samtools to sort and index the BAM files. I then calculated alignment statistics and generated a MultiQC report.

```bash
bash 03_bwamem2/03_run_alignment.sh
```

The alignment script contained:

```bash
#!/bin/bash
set -e
set -o pipefail
cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    bwa-mem2 mem -t 2 \
        ref/sacCer3.fa \
        02_fastp/trimmed/Sample_${SAMPLE}_R1.trimmed.fastq.gz \
        02_fastp/trimmed/Sample_${SAMPLE}_R2.trimmed.fastq.gz \
        | samtools sort -@ 2 \
        -o 03_bwamem2/Sample_${SAMPLE}.sorted.bam -

    samtools index 03_bwamem2/Sample_${SAMPLE}.sorted.bam
done
```

To calculate the alignment statistics, I used:

```bash
bash 03_bwamem2/03_run_stats.sh
```

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    samtools flagstat \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.flagstat.txt

    samtools stats \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.stats.txt

    samtools coverage \
        03_bwamem2/Sample_${SAMPLE}.sorted.bam \
        > 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

```bash
multiqc 03_bwamem2/stats/ -o 03_bwamem2/
```

### Results

MultiQC report path and name: `03_bwamem2/multiqc_report.html`

| Sample | % mapped | % properly paired | Mean depth |
|---|---|---|---|
| A | 100% | 100% | 19.9954× |
| B | 100% | 100% | 3.9992× |
| C | 100% | 100.00% (rounded) | 16.4439× |
| D | 100% | 100% | 0.0042× |

All four samples had very high mapping percentages, but their sequencing depths differed considerably. Sample A had the highest depth, followed by Sample C. Sample B had much lower depth, while Sample D had almost no coverage after trimming. This shows that a high mapping percentage does not necessarily mean that enough sequencing data are available for reliable SNP calling.

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

I used `bcftools mpileup` to collect information about the aligned reads at each genomic position and `bcftools call` to identify variants. I performed variant calling separately for Samples A, B, C, and D.

```bash
bash 04_bcftools/04_call_snps.sh
```

```bash
#!/bin/bash
set -e
set -o pipefail
cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    bcftools mpileup \
        -f ref/sacCer3.fa \
        -a FORMAT/DP,FORMAT/AD \
        -Ou 03_bwamem2/Sample_${SAMPLE}.sorted.bam \
    | bcftools call \
        -m -v -Oz \
        -o 04_bcftools/Sample_${SAMPLE}.vcf.gz

    bcftools index -t 04_bcftools/Sample_${SAMPLE}.vcf.gz
done
```

I generated bcftools statistics for each raw VCF using:

```bash
for SAMPLE in A B C D
do
    bcftools stats 04_bcftools/Sample_${SAMPLE}.vcf.gz \
        > 04_bcftools/stats/Sample_${SAMPLE}.raw.stats.txt
done
```

### Results

bcftools stats report paths:

- `04_bcftools/stats/Sample_A.raw.stats.txt`
- `04_bcftools/stats/Sample_B.raw.stats.txt`
- `04_bcftools/stats/Sample_C.raw.stats.txt`
- `04_bcftools/stats/Sample_D.raw.stats.txt`

Combined MultiQC report: `04_bcftools/stats/multiqc_report.html`

| Sample | Raw SNPs |
|---|---:|
| A | 4,839 |
| B | 3,930 |
| C | 4,822 |
| D | 6 |

Samples A and C produced SNP counts close to the 5,000 SNPs present in the truth dataset. Sample B produced fewer SNPs, while Sample D produced only six. These differences are consistent with the differences in sequencing depth observed during alignment.

## Step 5: Filtering (bcftools filter)

### Commands

I applied gentle and stringent filtering to compare how different filtering thresholds affected SNP detection.

Gentle filtering excluded variants with a QUAL score below 20 or a total site depth below 5.

Stringent filtering excluded variants with a QUAL score below 30, a total site depth below 10, or a site-level mapping quality below 40.

```bash
bash 04_bcftools/04_filter_snps.sh
```

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

mkdir -p 04_bcftools/gentle 04_bcftools/stringent

for SAMPLE in A B C D
do
    bcftools filter \
        -e 'QUAL<20 || INFO/DP<5' \
        04_bcftools/Sample_${SAMPLE}.vcf.gz \
        -Oz -o 04_bcftools/gentle/Sample_${SAMPLE}.gentle.vcf.gz

    bcftools index -t \
        04_bcftools/gentle/Sample_${SAMPLE}.gentle.vcf.gz

    bcftools filter \
        -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
        04_bcftools/Sample_${SAMPLE}.vcf.gz \
        -Oz -o 04_bcftools/stringent/Sample_${SAMPLE}.stringent.vcf.gz

    bcftools index -t \
        04_bcftools/stringent/Sample_${SAMPLE}.stringent.vcf.gz
done
```

I generated bcftools statistics for all filtering levels.

```bash
for SAMPLE in A B C D
do
    bcftools stats 04_bcftools/Sample_${SAMPLE}.vcf.gz > 04_bcftools/stats/Sample_${SAMPLE}.raw.stats.txt

    bcftools stats 04_bcftools/gentle/Sample_${SAMPLE}.gentle.vcf.gz > 04_bcftools/stats/Sample_${SAMPLE}.gentle.stats.txt

    bcftools stats 04_bcftools/stringent/Sample_${SAMPLE}.stringent.vcf.gz > 04_bcftools/stats/Sample_${SAMPLE}.stringent.stats.txt
done
```

```bash
multiqc 04_bcftools/stats/ -o 04_bcftools/stats/
```

### Results

Gentle filtering stats reports: `04_bcftools/stats/Sample_A.gentle.stats.txt` through `Sample_D.gentle.stats.txt`

Stringent filtering stats reports: `04_bcftools/stats/Sample_A.stringent.stats.txt` through `Sample_D.stringent.stats.txt`

Combined MultiQC report: `04_bcftools/stats/multiqc_report.html`

| Sample | VCF | Number of SNPs |
|---|---|---:|
| A | Raw | 4,839 |
| A | Gentle | 4,825 |
| A | Stringent | 4,704 |
| B | Raw | 3,930 |
| B | Gentle | 1,524 |
| B | Stringent | 54 |
| C | Raw | 4,822 |
| C | Gentle | 4,784 |
| C | Stringent | 4,539 |
| D | Raw | 6 |
| D | Gentle | 1 |
| D | Stringent | 0 |

Samples A and C retained most SNPs after filtering. Sample B lost a large number of SNPs, especially after stringent filtering. Sample D had only one SNP remaining after gentle filtering and none after stringent filtering. This indicates that the effects of filtering depend strongly on the quality and depth of the sequencing data.

## Step 6: Evaluation Against the Truth Set

### Commands

I used the provided evaluation script to compare my SNP calls against the truth dataset containing 5,000 known SNPs.

Evaluation script: [evaluate_snps_v4.py](https://github.com/mestato/EPP622_2026/wiki/Test-2:-A-celebration-of-your-new-SNP-calling-expertise)

Truth dataset: `check/truth_snps.vcf` (provided with the assignment).

```bash
bash 05_evaluation/05_evaluate_snps.sh
```

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

for SAMPLE in A B C D
do
    python check/evaluate_snps_v4.py \
        --truth check/truth_snps.vcf \
        --calls 04_bcftools/Sample_${SAMPLE}.vcf.gz \
        --outdir 05_evaluation \
        --label Sample_${SAMPLE} \
        --tag raw \
        --depth-vcf 04_bcftools/Sample_${SAMPLE}.vcf.gz \
        --bam 03_bwamem2/Sample_${SAMPLE}.sorted.bam

    python check/evaluate_snps_v4.py \
        --truth check/truth_snps.vcf \
        --calls 04_bcftools/gentle/Sample_${SAMPLE}.gentle.vcf.gz \
        --outdir 05_evaluation \
        --label Sample_${SAMPLE} \
        --tag gentle \
        --depth-vcf 04_bcftools/Sample_${SAMPLE}.vcf.gz \
        --bam 03_bwamem2/Sample_${SAMPLE}.sorted.bam

    python check/evaluate_snps_v4.py \
        --truth check/truth_snps.vcf \
        --calls 04_bcftools/stringent/Sample_${SAMPLE}.stringent.vcf.gz \
        --outdir 05_evaluation \
        --label Sample_${SAMPLE} \
        --tag stringent \
        --depth-vcf 04_bcftools/Sample_${SAMPLE}.vcf.gz \
        --bam 03_bwamem2/Sample_${SAMPLE}.sorted.bam
done
```


## Directory structure

From my `test2` analysis folder, I generated the directory structure using:

```bash
tree . > directory_structure.txt
```

The complete output is saved in `directory_structure.txt`. The main analysis folders are shown below:

```text
.
├── 01_fastqc
│   ├── 01_run_fastqc.sh
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   ├── Sample_D_R2_fastqc.zip
│   ├── multiqc_data
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   └── multiqc_report.html
├── 02_fastp
│   ├── 02_run_fastp.sh
│   ├── reports
│   │   ├── Sample_A.fastp.html
│   │   ├── Sample_A.fastp.json
│   │   ├── Sample_B.fastp.html
│   │   ├── Sample_B.fastp.json
│   │   ├── Sample_C.fastp.html
│   │   ├── Sample_C.fastp.json
│   │   ├── Sample_D.fastp.html
│   │   └── Sample_D.fastp.json
│   ├── trimmed
│   │   ├── Sample_A_R1.trimmed.fastq.gz
│   │   ├── Sample_A_R2.trimmed.fastq.gz
│   │   ├── Sample_B_R1.trimmed.fastq.gz
│   │   ├── Sample_B_R2.trimmed.fastq.gz
│   │   ├── Sample_C_R1.trimmed.fastq.gz
│   │   ├── Sample_C_R2.trimmed.fastq.gz
│   │   ├── Sample_D_R1.trimmed.fastq.gz
│   │   └── Sample_D_R2.trimmed.fastq.gz
│   └── trimmed_qc
│       ├── Sample_A_R1.trimmed_fastqc.html
│       ├── Sample_A_R1.trimmed_fastqc.zip
│       ├── Sample_A_R2.trimmed_fastqc.html
│       ├── Sample_A_R2.trimmed_fastqc.zip
│       ├── Sample_B_R1.trimmed_fastqc.html
│       ├── Sample_B_R1.trimmed_fastqc.zip
│       ├── Sample_B_R2.trimmed_fastqc.html
│       ├── Sample_B_R2.trimmed_fastqc.zip
│       ├── Sample_C_R1.trimmed_fastqc.html
│       ├── Sample_C_R1.trimmed_fastqc.zip
│       ├── Sample_C_R2.trimmed_fastqc.html
│       ├── Sample_C_R2.trimmed_fastqc.zip
│       ├── Sample_D_R1.trimmed_fastqc.html
│       ├── Sample_D_R1.trimmed_fastqc.zip
│       ├── Sample_D_R2.trimmed_fastqc.html
│       ├── Sample_D_R2.trimmed_fastqc.zip
│       ├── multiqc_data
│       │   ├── fastqc-status-check-heatmap.txt
│       │   ├── fastqc_adapter_content_plot.txt
│       │   ├── fastqc_overrepresented_sequences_plot.txt
│       │   ├── fastqc_per_base_n_content_plot.txt
│       │   ├── fastqc_per_base_sequence_quality_plot.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│       │   ├── fastqc_per_sequence_quality_scores_plot.txt
│       │   ├── fastqc_sequence_counts_plot.txt
│       │   ├── fastqc_sequence_duplication_levels_plot.txt
│       │   ├── fastqc_sequence_length_distribution_plot.txt
│       │   ├── fastqc_top_overrepresented_sequences_table.txt
│       │   ├── llms-full.txt
│       │   ├── multiqc.log
│       │   ├── multiqc.parquet
│       │   ├── multiqc_citations.txt
│       │   ├── multiqc_data.json
│       │   ├── multiqc_fastqc.txt
│       │   ├── multiqc_general_stats.txt
│       │   ├── multiqc_software_versions.txt
│       │   └── multiqc_sources.txt
│       └── multiqc_report.html
├── 03_bwamem2
│   ├── 03_run_alignment.sh
│   ├── 03_run_stats.sh
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   ├── multiqc_data
│   │   ├── llms-full.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc_samtools_coverage.txt
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools-coverage-table.txt
│   │   ├── samtools-coverage_BQ.txt
│   │   ├── samtools-coverage_Bases.txt
│   │   ├── samtools-coverage_Coverage.txt
│   │   ├── samtools-coverage_MQ.txt
│   │   ├── samtools-coverage_Mean_depth.txt
│   │   ├── samtools-coverage_Reads.txt
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools-stats-dp.txt
│   │   ├── samtools_alignment_plot.txt
│   │   └── samtools_insert_size.txt
│   ├── multiqc_report.html
│   └── stats
│       ├── Sample_A.coverage.txt
│       ├── Sample_A.flagstat.txt
│       ├── Sample_A.stats.txt
│       ├── Sample_B.coverage.txt
│       ├── Sample_B.flagstat.txt
│       ├── Sample_B.stats.txt
│       ├── Sample_C.coverage.txt
│       ├── Sample_C.flagstat.txt
│       ├── Sample_C.stats.txt
│       ├── Sample_D.coverage.txt
│       ├── Sample_D.flagstat.txt
│       └── Sample_D.stats.txt
├── 04_bcftools
│   ├── 04_call_snps.sh
│   ├── 04_filter_snps.sh
│   ├── Sample_A.vcf.gz
│   ├── Sample_A.vcf.gz.tbi
│   ├── Sample_B.vcf.gz
│   ├── Sample_B.vcf.gz.tbi
│   ├── Sample_C.vcf.gz
│   ├── Sample_C.vcf.gz.tbi
│   ├── Sample_D.vcf.gz
│   ├── Sample_D.vcf.gz.tbi
│   ├── gentle
│   │   ├── Sample_A.gentle.vcf.gz
│   │   ├── Sample_A.gentle.vcf.gz.tbi
│   │   ├── Sample_B.gentle.vcf.gz
│   │   ├── Sample_B.gentle.vcf.gz.tbi
│   │   ├── Sample_C.gentle.vcf.gz
│   │   ├── Sample_C.gentle.vcf.gz.tbi
│   │   ├── Sample_D.gentle.vcf.gz
│   │   └── Sample_D.gentle.vcf.gz.tbi
│   ├── stats
│   │   ├── Sample_A.gentle.stats.txt
│   │   ├── Sample_A.raw.stats.txt
│   │   ├── Sample_A.stringent.stats.txt
│   │   ├── Sample_B.gentle.stats.txt
│   │   ├── Sample_B.raw.stats.txt
│   │   ├── Sample_B.stringent.stats.txt
│   │   ├── Sample_C.gentle.stats.txt
│   │   ├── Sample_C.raw.stats.txt
│   │   ├── Sample_C.stringent.stats.txt
│   │   ├── Sample_D.gentle.stats.txt
│   │   ├── Sample_D.raw.stats.txt
│   │   ├── Sample_D.stringent.stats.txt
│   │   ├── multiqc_data
│   │   │   ├── bcftools-stats-subtypes.txt
│   │   │   ├── bcftools_stats_indel-lengths.txt
│   │   │   ├── bcftools_stats_variant_depths.txt
│   │   │   ├── bcftools_stats_vqc_Count_Indels.txt
│   │   │   ├── bcftools_stats_vqc_Count_SNP.txt
│   │   │   ├── bcftools_stats_vqc_Count_Transitions.txt
│   │   │   ├── bcftools_stats_vqc_Count_Transversions.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_bcftools_stats.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   └── multiqc_report.html
│   └── stringent
│       ├── Sample_A.stringent.vcf.gz
│       ├── Sample_A.stringent.vcf.gz.tbi
│       ├── Sample_B.stringent.vcf.gz
│       ├── Sample_B.stringent.vcf.gz.tbi
│       ├── Sample_C.stringent.vcf.gz
│       ├── Sample_C.stringent.vcf.gz.tbi
│       ├── Sample_D.stringent.vcf.gz
│       └── Sample_D.stringent.vcf.gz.tbi
├── 05_evaluation
│   ├── 05_evaluate_snps.sh
│   ├── Sample_A_gentle_false_negatives.tsv
│   ├── Sample_A_gentle_false_positives.tsv
│   ├── Sample_A_gentle_genotype_confusion.tsv
│   ├── Sample_A_raw_false_negatives.tsv
│   ├── Sample_A_raw_false_positives.tsv
│   ├── Sample_A_raw_genotype_confusion.tsv
│   ├── Sample_A_stringent_false_negatives.tsv
│   ├── Sample_A_stringent_false_positives.tsv
│   ├── Sample_A_stringent_genotype_confusion.tsv
│   ├── Sample_B_gentle_false_negatives.tsv
│   ├── Sample_B_gentle_false_positives.tsv
│   ├── Sample_B_gentle_genotype_confusion.tsv
│   ├── Sample_B_raw_false_negatives.tsv
│   ├── Sample_B_raw_false_positives.tsv
│   ├── Sample_B_raw_genotype_confusion.tsv
│   ├── Sample_B_stringent_false_negatives.tsv
│   ├── Sample_B_stringent_false_positives.tsv
│   ├── Sample_B_stringent_genotype_confusion.tsv
│   ├── Sample_C_gentle_false_negatives.tsv
│   ├── Sample_C_gentle_false_positives.tsv
│   ├── Sample_C_gentle_genotype_confusion.tsv
│   ├── Sample_C_raw_false_negatives.tsv
│   ├── Sample_C_raw_false_positives.tsv
│   ├── Sample_C_raw_genotype_confusion.tsv
│   ├── Sample_C_stringent_false_negatives.tsv
│   ├── Sample_C_stringent_false_positives.tsv
│   ├── Sample_C_stringent_genotype_confusion.tsv
│   ├── Sample_D_gentle_false_negatives.tsv
│   ├── Sample_D_gentle_false_positives.tsv
│   ├── Sample_D_gentle_genotype_confusion.tsv
│   ├── Sample_D_raw_false_negatives.tsv
│   ├── Sample_D_raw_false_positives.tsv
│   ├── Sample_D_raw_genotype_confusion.tsv
│   ├── Sample_D_stringent_false_negatives.tsv
│   ├── Sample_D_stringent_false_positives.tsv
│   ├── Sample_D_stringent_genotype_confusion.tsv
│   └── summary_all_runs.tsv
├── check
│   ├── evaluate_snps_v4.py
│   └── truth_snps.vcf
├── directory_structure.txt
├── raw_data
│   ├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
│   ├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
│   ├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
│   ├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
│   └── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
├── reads
│   ├── Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz
│   ├── Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz
│   ├── Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz
│   ├── Sample_D_R1.fastq.gz
│   └── Sample_D_R2.fastq.gz
└── ref
    ├── sacCer3.fa
    ├── sacCer3.fa.0123
    ├── sacCer3.fa.amb
    ├── sacCer3.fa.ann
    ├── sacCer3.fa.bwt.2bit.64
    ├── sacCer3.fa.fai
    └── sacCer3.fa.pac
```

## Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| ---------- | ---------- | ------ | ------ | ------ | ------------- | ---------- | ------ |
| A | raw | 4839 | 0 | 161 | 1.0000 | 0.9678 | 0.9836 |
| A | gentle | 4825 | 0 | 175 | 1.0000 | 0.9650 | 0.9822 |
| A | strict | 4704 | 0 | 296 | 1.0000 | 0.9408 | 0.9695 |
| B | raw | 3728 | 202 | 1272 | 0.9486 | 0.7456 | 0.8349 |
| B | gentle | 1524 | 0 | 3476 | 1.0000 | 0.3048 | 0.4672 |
| B | strict | 54 | 0 | 4946 | 1.0000 | 0.0108 | 0.0214 |
| C | raw | 4822 | 0 | 178 | 1.0000 | 0.9644 | 0.9819 |
| C | gentle | 4784 | 0 | 216 | 1.0000 | 0.9568 | 0.9779 |
| C | strict | 4539 | 0 | 461 | 1.0000 | 0.9078 | 0.9517 |
| D | raw | 2 | 4 | 4998 | 0.3333 | 0.0004 | 0.0008 |
| D | gentle | 1 | 0 | 4999 | 1.0000 | 0.0002 | 0.0004 |
| D | strict | 0 | 0 | 5000 | 0.0000 | 0.0000 | 0.0000 |

The evaluation showed that Samples A and C had the highest accuracy. Sample B had lower recall and more false positives in the raw VCF, while Sample D performed very poorly because of insufficient sequencing data. Stringent filtering reduced the number of variants but also increased false negatives, particularly in Samples B and D.

### Additional genotyping results

| Sample | Filter | Het recall | Hom recall | GT concordance | Ref dropout | Allelic dropout | Indels |
|---|---|---:|---:|---:|---:|---:|---:|
| A | Raw | 0.9641 | 0.9731 | 0.9998 | 1 | 106 | 0 |
| A | Gentle | 0.9597 | 0.9726 | 0.9998 | 1 | 119 | 0 |
| A | Strict | 0.9353 | 0.9487 | 0.9998 | 1 | 191 | 0 |
| B | Raw | 0.6114 | 0.9394 | 0.9026 | 363 | 1148 | 0 |
| B | Gentle | 0.2756 | 0.3470 | 0.9849 | 23 | 2140 | 0 |
| B | Strict | 0.0098 | 0.0122 | 1.0000 | 0 | 2925 | 0 |
| C | Raw | 0.9584 | 0.9731 | 0.9992 | 4 | 123 | 0 |
| C | Gentle | 0.9475 | 0.9702 | 0.9994 | 3 | 155 | 0 |
| C | Strict | 0.9012 | 0.9174 | 0.9998 | 1 | 292 | 0 |
| D | Raw | 0.0003 | 0.0005 | 1.0000 | 0 | 2953 | 0 |
| D | Gentle | 0.0003 | 0.0000 | 1.0000 | 0 | 2953 | 0 |
| D | Strict | 0.0000 | 0.0000 | N/A | 0 | 2954 | 0 |

The difference between heterozygous and homozygous recall was especially noticeable in Sample B. Low sequencing depth made it harder to detect both alleles at heterozygous positions. The raw Sample B results also showed 363 reference-dropout cases. This demonstrates how sequencing depth can affect both SNP detection and correct genotype identification.

## Assignment Analysis - Questions to Answer

### How did samples differ from each other in read count versus read quality? Why does each matter for SNP calling?

Samples A, B, C, and D differed in both the number of reads and their sequencing quality. Sample A had a high number of good-quality reads and approximately 20× sequencing depth. Sample B had fewer reads, resulting in only about 4× depth, even though its reads were generally of good quality. Sample C initially contained adapter contamination and poly-G sequences, but trimming improved its quality and it retained approximately 16.4× depth. Sample D had very poor read quality, and almost all its reads were removed during trimming, leaving only about 0.0042× depth. Read count is important because sufficient coverage is needed to identify SNPs reliably, particularly heterozygous SNPs. Read quality is also important because sequencing errors can lead to incorrect SNP calls. These results show that both read quantity and read quality are important for accurate variant calling.

### What are the relative merits and drawbacks of filtering?

Filtering can improve SNP-calling accuracy by removing low-quality variants and reducing false positives. However, it can also remove true SNPs and increase false negatives. This was particularly clear in Sample B, where raw calling identified 3,728 true SNPs but also produced 202 false positives. Gentle filtering removed all false positives, but the number of correctly detected SNPs decreased to 1,524. Stringent filtering reduced this number further to only 54. In Samples A and C, raw calling already had high precision, so additional filtering mainly removed true variants without improving precision. Sample D had extremely low coverage, and filtering could not recover the missing information. Therefore, filtering is useful when low-quality calls produce false positives, but overly strict thresholds can be harmful when sequencing depth is low. The filtering thresholds should be selected based on the characteristics of the sequencing data rather than applying the same strict thresholds to every dataset.

### Pick two false negatives and two false positives.

**Pending: IGV/JBrowse inspection.**

The evaluation script generated the following files that can be used to select variants:

- `05_evaluation/Sample_B_raw_false_positives.tsv`
- `05_evaluation/Sample_D_raw_false_positives.tsv`
- `05_evaluation/Sample_A_raw_false_negatives.tsv`
- `05_evaluation/Sample_C_raw_false_negatives.tsv`

For each selected variant, I will record its chromosome and coordinate, include an IGV or JBrowse screenshot, and explain the likely cause based on the aligned reads.

## AI Analysis - Pipeline Audit

**Model used:** [Enter the model used for the original pipeline]

**Date generated:** [Enter original generation date]

**Exact prompt:** [Paste the original prompt]

### Three things it got right

[To be completed after reviewing the original AI-generated pipeline.]

### Three things I did not understand and wanted to learn more about

[To be completed after reviewing the original AI-generated pipeline.]

### How specifically would I assess the results of this pipeline for accuracy?

[Compare the original pipeline's planned evaluation methods with the actual truth-set comparison, false positives, false negatives, genotype concordance, and coverage results.]

### What did the labs teach me that mattered for evaluating the AI-generated code?

[Discuss the concepts learned in the labs, supported by specific differences between the original pipeline and the commands actually used.]

### What is the value of learning about a computational genomics task before using AI for it?

[Complete after reviewing the original pipeline and reflecting on which commands required manual verification or correction.]
