# Lab Notebook Wiki - Test 2

**Name:** Jigyasa Somani

**Server:** Sphinx

**Repository URL:** https://github.com/jsomani31/EPP622-Test2/wiki

## Setup

**Create the Test 2 working directory.**

```bash
mkdir /lustre/isaac24/proj/UTK0505/jsomani/test2
```

**Move into the working directory.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
```

**Create directories to organize the input files.**

```bash
mkdir raw_data ref check reads
```

### Copying the Input Files

**Copy the sequencing reads, reference genome, and evaluation files into my personal Test 2 directory.**

**Copy the paired-end sequencing reads into the `reads` directory.**

```bash
cp /lustre/isaac24/proj/UTK0505/test2/reads/* /lustre/isaac24/proj/UTK0505/jsomani/test2/reads/
```

**Copy the reference genome files into the `ref` directory.**

```bash
cp /lustre/isaac24/proj/UTK0505/test2/ref/* /lustre/isaac24/proj/UTK0505/jsomani/test2/ref/
```

**Copy the evaluation files into the `check` directory.**

```bash
cp /lustre/isaac24/proj/UTK0505/test2/check/* /lustre/isaac24/proj/UTK0505/jsomani/test2/check/
```

**Create symbolic links to the eight supplied FASTQ files.**

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*fastq.gz raw_data/
```
## Step 1: Quality Control (FastQC + MultiQC)

### Commands

**Move into the Test 2 working directory and activate the SNP calling Conda environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```
**Create a directory to store FastQC and MultiQC results.**

```bash
mkdir 01_fastqc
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

## Step 2: Read Trimming and Filtering (fastp)

### Commands

**Move into the Test 2 working directory and activate the SNP calling environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```

**Create directories for the trimmed FASTQ files, fastp reports, and quality-control results.**

```bash
mkdir 02_fastp
mkdir 02_fastp/trimmed 02_fastp/reports 02_fastp/trimmed_qc
```

**Create a Bash script to run fastp on all four samples.**

```bash
nano 02_fastp/02_run_fastp.sh
```

**The following script uses a loop to process Samples A, B, C, and D. Paired-end adapter detection and poly-G trimming were enabled. Quality and length filtering were disabled to investigate the severe read loss previously observed in Sample D.**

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
| D | 1,609,300 | 1,609,300 | 150 bp | 150.0 bp |

## Step 3: Read Alignment (bwa-mem2 and samtools)

### Commands

**Move into the Test 2 working directory and activate the SNP calling environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```

**Create a directory for the alignment files.**

```bash
mkdir 03_bwamem2
```

**Create a Bash script to align the trimmed reads from all four samples to the yeast reference genome.**

```bash
nano 03_bwamem2/03_run_alignment.sh
```

**The following script uses a loop to align Samples A, B, C, and D to the sacCer3 reference genome using bwa-mem2. The alignments are sorted and indexed using samtools.**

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

**Check the alignment script before running it.**

```bash
cat 03_bwamem2/03_run_alignment.sh
```

**Execute the alignment script.**

```bash
bash 03_bwamem2/03_run_alignment.sh
```

**Check that the sorted BAM files and their index files were generated.**

```bash
ls -lh 03_bwamem2/
```

**Calculate alignment statistics for each sample using samtools flagstat.**

```bash
for SAMPLE in A B C D
do
    echo "===== Sample $SAMPLE ====="
    samtools flagstat 03_bwamem2/Sample_${SAMPLE}.sorted.bam
done
```

**Calculate the average of the per-reference-sequence mean coverage depths for each sample.**

```bash
for SAMPLE in A B C D
do
    echo "===== Sample $SAMPLE ====="
    samtools coverage 03_bwamem2/Sample_${SAMPLE}.sorted.bam | tail -n +2 | awk '{sum+=$7; n++} END{printf "Mean coverage depth: %.2fx\n", sum/n}'
done
```

**Verify the integrity of the BAM files using samtools quickcheck.**

```bash
for SAMPLE in A B C D
do
    echo "===== Sample $SAMPLE ====="
    samtools quickcheck -v 03_bwamem2/Sample_${SAMPLE}.sorted.bam && echo "BAM file OK"
done
```

### Results

**Alignment output directory:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/03_bwamem2/`

All four samples generated sorted BAM files and corresponding BAM index files.

| **Sample** | **Total primary reads** | **Mapped reads (%)** | **Properly paired (%)** | **Mean coverage depth** |
| ---------- | ----------------------: | -------------------: | ----------------------: | ----------------------: |
| A | 1,609,300 | 100.00% | 100.00% | 19.99× |
| B | 321,860 | 100.00% | 100.00% | 4.00× |
| C | 1,577,258 | 100.00% | 100.00% | 16.44× |
| D | 1,609,300 | 100.00% | 100.00% | 19.13× |

## Step 4: SNP Calling and Filtering (bcftools)

### Commands

**Move into the Test 2 working directory and activate the SNP calling environment.**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
```

**Create a directory for the SNP calling results.**

```bash
mkdir 04_bcftools
```

**Create a Bash script to perform joint variant calling on all four samples.**

```bash
nano 04_bcftools/04_run_bcftools.sh
```

**The following script uses bcftools mpileup to calculate genotype likelihoods from the aligned reads of Samples A, B, C, and D. The output is piped directly into bcftools call to identify variants across all four samples. The resulting VCF file is compressed and indexed.**

```bash
#!/bin/bash
set -e
set -o pipefail

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

bcftools mpileup \
    -f ref/sacCer3.fa \
    -Ou \
    03_bwamem2/Sample_A.sorted.bam \
    03_bwamem2/Sample_B.sorted.bam \
    03_bwamem2/Sample_C.sorted.bam \
    03_bwamem2/Sample_D.sorted.bam \
    | bcftools call -m -v -Oz \
    -o 04_bcftools/all_samples.raw.vcf.gz

bcftools index -t 04_bcftools/all_samples.raw.vcf.gz
```

**Check the script before executing it.**

```bash
cat 04_bcftools/04_run_bcftools.sh
```

**Execute the SNP calling script.**

```bash
bash 04_bcftools/04_run_bcftools.sh
```

**Check that the raw VCF file and its index were generated.**

```bash
ls -lh 04_bcftools/
```

**Count the total number of variant records in the raw VCF file.**

```bash
bcftools view -H 04_bcftools/all_samples.raw.vcf.gz | wc -l
```

**Count the SNP records in the raw VCF file.**

```bash
bcftools view -v snps -H 04_bcftools/all_samples.raw.vcf.gz | wc -l
```

**Filter the SNPs using variant quality (QUAL) and mapping quality (MQ). The -e option excludes variants with QUAL less than or equal to 20 or MQ less than or equal to 40.**

```bash
bcftools filter \
    -e 'QUAL<=20 || INFO/MQ<=40' \
    -Oz \
    -o 04_bcftools/all_samples.filtered.vcf.gz \
    04_bcftools/all_samples.raw.vcf.gz
```

**Count the variant records remaining after filtering.**

```bash
bcftools view -H 04_bcftools/all_samples.filtered.vcf.gz | wc -l
```

**Index the filtered VCF file.**

```bash
bcftools index -t 04_bcftools/all_samples.filtered.vcf.gz
```

**Generate statistics for the raw VCF file.**

```bash
bcftools stats 04_bcftools/all_samples.raw.vcf.gz > 04_bcftools/all_samples.raw.stats.txt
```

**Generate statistics for the filtered VCF file.**

```bash
bcftools stats 04_bcftools/all_samples.filtered.vcf.gz > 04_bcftools/all_samples.filtered.stats.txt
```

**Verify that all VCF files, indexes, and statistics files were generated.**

```bash
ls -lh 04_bcftools/
```

### Results

**Raw VCF file:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/all_samples.raw.vcf.gz`

**Filtered VCF file:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/all_samples.filtered.vcf.gz`

Joint variant calling was performed using the sorted BAM files from Samples A, B, C, and D.

| **Result** | **SNP count** |
| ---------- | ------------: |
| Raw SNPs | 4,898 |
| SNPs after filtering | 4,746 |
| SNPs excluded | 152 |
| SNPs retained (%) | 96.90% |

The filtering criteria were QUAL > 20 and MQ > 40. These thresholds were applied using the `-e` option to exclude variants that did not meet either requirement.

Both raw and filtered VCF files were indexed, and bcftools statistics reports were generated successfully.

