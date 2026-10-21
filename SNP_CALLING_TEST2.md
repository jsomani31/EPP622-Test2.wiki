# Lab Notebook Wiki - Test 2

**Name:** Jigyasa Somani

**Server:** Sphinx

**Repository URL:** https://github.com/jsomani31/EPP622-Test2/wiki/SNP_CALLING_TEST2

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

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

Aligned the trimmed paired-end reads from Samples A, B, C, and D to the yeast reference genome (`sacCer3.fa`) using bwa-mem2. Used a Bash loop to process all four samples, then sorted and indexed the BAM files using samtools.

First, created the alignment script:

```bash
mkdir -p 03_bwamem2
nano 03_bwamem2/03_run_alignment.sh
```

The script content:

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

Ran the script and checked the output files:

```bash
bash 03_bwamem2/03_run_alignment.sh
ls -lh 03_bwamem2/
```

All four samples produced sorted BAM files and their corresponding `.bai` index files.
Next, Calculated alignment statistics using samtools flagstat, stats, and coverage.

Created a second script:

```bash
mkdir -p 03_bwamem2/stats
nano 03_bwamem2/03_run_stats.sh
```

The script content:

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

Executed the statistics script:

```bash
bash 03_bwamem2/03_run_stats.sh
```

Generated a MultiQC report to summarize the alignment results:

```bash
multiqc 03_bwamem2/stats/ -o 03_bwamem2/
```

Calculated the genome-wide mean depth using the samtools coverage output, weighting each reference sequence by its length:

```bash
for SAMPLE in A B C D
do
    echo -n "Sample $SAMPLE: "
    awk 'NR>1 {length_sum+=$3-$2+1; depth_sum+=$7*($3-$2+1)} END {printf "%.4f X\n",depth_sum/length_sum}' 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/jsomani/test2/03_bwamem2/multiqc_report.html`

| **Sample** | **% mapped** | **% properly paired** | **Mean depth** |

| ---------- | ------------ | --------------------- | -------------- |

| A | 100.00% | 100.00% | 19.9954× |

| B | 100.00% | 100.00% | 3.9992× |

| C | 100.00% | 100.00% | 16.4439× |

| D | 100.00%| 100.00% | 19.1272× |


## Step 4: SNP Calling and Filtering (bcftools)

### Commands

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
**bcftools statistics report paths:** 

```
/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/all_samples.raw.stats.txt
```



## Step 5: Filtering (bcftools filter)

### Commands

**Create the filtering script:**

```bash
nano 04_bcftools/04_filter_snps.sh
```

The corrected script contains:

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

# Filtering gentle
bcftools filter \
    -e 'QUAL<20 | INFO/DP<5' \
    -Oz \
    -o 04_bcftools/all_samples.gentle.vcf.gz \
    04_bcftools/all_samples.raw.vcf.gz

bcftools index -t 04_bcftools/all_samples.gentle.vcf.gz

# Filtering stringent
bcftools filter \
    -e 'QUAL<30 | INFO/DP<10 | INFO/MQ<40' \
    -Oz \
    -o 04_bcftools/all_samples.stringent.vcf.gz \
    04_bcftools/all_samples.raw.vcf.gz

bcftools index -t 04_bcftools/all_samples.stringent.vcf.gz
```

**Run the filtering script:**

```bash
bash 04_bcftools/04_filter_snps.sh
```

**Generate bcftools statistics:**

```bash
# bcftools stats on gentle
bcftools stats 04_bcftools/all_samples.gentle.vcf.gz > 04_bcftools/all_samples.gentle.stats.txt

# bcftools stats on stringent
bcftools stats 04_bcftools/all_samples.stringent.vcf.gz > 04_bcftools/all_samples.stringent.stats.txt
```

**Check the number of SNPs:**

```bash
grep 'number of SNPs:' 04_bcftools/all_samples.*.stats.txt
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/all_samples.gentle.stats.txt`

bcftools stats report path and name for stringent filtering: `/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/all_samples.stringent.stats.txt`

| **VCF** | **number of SNPs** |
| ------- | ------------------ |
| raw | 4898 |
| gentle | 4862 |
| stringent | 4749 |


## Step 6: Evaluation Against the Truth Set

### Commands

Used the provided evaluation script to compare my SNP calls against the truth dataset containing 5,000 known SNPs per sample.

Since I performed joint variant calling, I evaluated the raw, gentle, and stringent joint VCF files for all four samples (A, B, C, and D).

**Create the evaluation script**

```bash
mkdir -p 05_evaluation
nano 05_evaluation/05_evaluate_joint_snps.sh
```

**The script content**

```bash
#!/bin/bash
set -e

cd /lustre/isaac24/proj/UTK0505/jsomani/test2

# Evaluate raw, gentle, and stringent joint VCFs for all samples.
for TYPE in raw gentle stringent; do
  case "$TYPE" in
    raw) VCF=04_bcftools/all_samples.raw.vcf.gz ;;
    gentle) VCF=04_bcftools/all_samples.gentle.vcf.gz ;;
    stringent) VCF=04_bcftools/all_samples.stringent.vcf.gz ;;
  esac

  python check/evaluate_snps_v4.py \
    --truth check/truth_snps.vcf \
    --calls "$VCF" \
    --all-samples \
    --tag "$TYPE" \
    --label joint_samples \
    --outdir 05_evaluation \
    --depth-vcf 04_bcftools/all_samples.raw.vcf.gz
done
```

**Run the script**

```bash
bash 05_evaluation/05_evaluate_joint_snps.sh
```

**Check the evaluation summary**

```bash
cat 05_evaluation/summary_all_runs.tsv
```

## Directory structure

From my `test2` analysis folder, I generated the directory structure using:

```bash
tree . > directory_structure.txt
```

The complete output is saved in `directory_structure.txt`. The main analysis folders are shown below:

```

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
│       │   ├── fastqc_per_base_n_content_plot.txt
│       │   ├── fastqc_per_base_sequence_quality_plot.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│       │   ├── fastqc_per_sequence_quality_scores_plot.txt
│       │   ├── fastqc_sequence_counts_plot.txt
│       │   ├── fastqc_sequence_duplication_levels_plot.txt
│       │   ├── fastqc_sequence_length_distribution_plot.txt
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
│   ├── 04_filter_snps.sh
│   ├── 04_run_bcftools.sh
│   ├── all_samples.filtered.stats.txt
│   ├── all_samples.filtered.vcf.gz
│   ├── all_samples.filtered.vcf.gz.tbi
│   ├── all_samples.gentle.stats.txt
│   ├── all_samples.gentle.vcf.gz
│   ├── all_samples.gentle.vcf.gz.tbi
│   ├── all_samples.raw.stats.txt
│   ├── all_samples.raw.vcf.gz
│   ├── all_samples.raw.vcf.gz.tbi
│   ├── all_samples.stringent.stats.txt
│   ├── all_samples.stringent.vcf.gz
│   ├── all_samples.stringent.vcf.gz.tbi
│   ├── gentle
│   └── stringent
├── 05_evaluation
│   ├── 05_evaluate_joint_snps.sh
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

### Results

Evaluation summary report:

`/lustre/isaac24/proj/UTK0505/jsomani/test2/05_evaluation/summary_all_runs.tsv`

| **Sample** | **Filter** | **TP** | **FP** | **FN** | **Precision** | **Recall** | **F1** |
| ---------- | ---------- | ------ | ------ | ------ | ------------- | ---------- | ------ |
| A | raw | 4858 | 0 | 142 | 1.0000 | 0.9716 | 0.9856 |
| A | gentle | 4855 | 0 | 145 | 1.0000 | 0.9710 | 0.9853 |
| A | strict | 4747 | 0 | 253 | 1.0000 | 0.9494 | 0.9740 |
| B | raw | 4426 | 22 | 574 | 0.9951 | 0.8852 | 0.9369 |
| B | gentle | 4422 | 0 | 578 | 1.0000 | 0.8844 | 0.9387 |
| B | strict | 4327 | 0 | 673 | 1.0000 | 0.8654 | 0.9278 |
| C | raw | 4862 | 0 | 138 | 1.0000 | 0.9724 | 0.9860 |
| C | gentle | 4857 | 0 | 143 | 1.0000 | 0.9714 | 0.9855 |
| C | strict | 4747 | 0 | 253 | 1.0000 | 0.9494 | 0.9740 |
| D | raw | 4844 | 11 | 156 | 0.9977 | 0.9688 | 0.9831 |
| D | gentle | 4841 | 1 | 159 | 0.9998 | 0.9682 | 0.9837 |
| D | strict | 4736 | 0 | 264 | 1.0000 | 0.9472 | 0.9729 |


### Assignment Analysis_ Questions to Answer

###How did samples differ from each other in read count versus read quality? Why does each matter for SNP calling?

Samples A, C, and D each started with 804,650 read pairs, while Sample B had only 160,930 read pairs, which is five times fewer. However, their read quality differed. Samples A and B had good quality, with 90.66% of bases having Q30 scores or higher. Sample C had slightly lower initial quality (87.71% Q30), which improved to 91.03% after filtering, with 98.01% of reads retained. Sample D had the poorest quality, with only 16.59% Q30 bases, although fastp reported 100% read retention.

Read count matters because more reads generally provide higher sequencing coverage, making SNP detection more reliable, especially for heterozygous variants. Read quality matters because sequencing errors can produce false SNP calls or reduce confidence in detecting true variants. Sample B had lower SNP recall (0.8852), consistent with its lower sequencing depth. Sample D shows that having a high read count does not necessarily mean having high-quality data.

Overall, both read count and read quality are important for accurate SNP calling.

### What are the relative merits and drawbacks of filtering?

Filtering helps improve SNP-calling accuracy by removing low-confidence variants based on quality scores, read depth, and mapping quality. Its main advantage is reducing false positives and improving the reliability of SNP calls. This is especially useful when high confidence in the identified variants is important.

However, filtering also has drawbacks. Strict filtering can remove true SNPs along with false positives, increasing false negatives and reducing sensitivity. This is particularly problematic for variants supported by fewer reads or samples with low sequencing coverage.

Overall, filtering involves a trade-off between precision and recall. Gentle filtering retains more potential variants but may allow some false positives, while stringent filtering increases confidence in the retained variants at the risk of missing true SNPs. The choice of filtering thresholds depends on the goals of the analysis.

### Two false negatives and two false positives.


### False Negative 1: Sample B

**Sample:** B  
**Chromosome:** NC_001133.9  
**Position:** 8027  
**Reference allele:** A  
**Alternative allele:** G  
**True genotype:** 0/1 (A/G)  
**Called genotype:** 0/0 (A/A)  
**Allelic depth (AD):** 3,0  

**JBrowse Screenshot:**

<img width="1892" height="900" alt="image" src="https://github.com/user-attachments/assets/8674fcee-4ecb-456b-8d41-2dafded06087" />

**Explanation:**

This SNP was classified as a false negative because the truth set identifies Sample B as heterozygous (A/G), but the SNP caller identified it as homozygous reference (A/A). The JBrowse alignment showed only three reads covering this position, all supporting the reference allele A, with no reads supporting the alternative allele G (AD = 3,0). This suggests that low sequencing coverage led to allelic dropout, causing the true heterozygous SNP to be missed.


### False Negative 2: Sample B

**Sample:** B  
**Chromosome:** NC_001133.9  
**Position:** 23715  
**Reference allele:** A  
**Alternative allele:** G  
**True genotype:** 0/1 (A/G)  
**Called genotype:** 0/0 (A/A)  
**Allelic depth (AD):** 2,0  

**JBrowse Screenshot:**
<img width="1817" height="875" alt="image" src="https://github.com/user-attachments/assets/46605253-0be7-4ec0-85ca-d884416b022c" />


**Explanation:**

This SNP was classified as a false negative because the truth set identifies Sample B as heterozygous (A/G), but the SNP caller identified it as homozygous reference (A/A). The JBrowse alignment showed only two reads covering this position, both supporting the reference allele A, with no reads supporting the alternative allele G (AD = 2,0). This suggests that low sequencing coverage resulted in allelic dropout, causing the true heterozygous SNP to be missed.


### False Positive 1: Sample B

**Sample:** B  
**Chromosome:** NC_001136.10  
**Position:** 139214  
**Reference allele:** T  
**Alternative allele:** A  
**Called genotype:** 0/1 (T/A)  
**Allelic depth (AD):** 4,2  
**Read coverage:** 6×  
**Variant quality (QUAL):** 3.4  

**JBrowse Screenshot:**

<img width="1742" height="826" alt="image" src="https://github.com/user-attachments/assets/0ee4bfa4-e055-4cef-b986-5e28695b1f78" />


**Explanation:**

This SNP was classified as a false positive because the variant caller identified a heterozygous T/A SNP that was not present in the truth set. The JBrowse alignment showed six reads covering this position, with four supporting the reference allele T and only two supporting the alternative allele A (AD = 4,2). The low coverage and limited alternative-allele support, together with the low variant quality score (QUAL = 3.4), suggest that this was a low-confidence SNP call. The exact source of the alternative-allele observations cannot be determined from this evidence alone.



### False Positive 2: Sample B

**Sample:** B  
**Chromosome:** NC_001136.10  
**Position:** 801924  
**Reference allele:** T  
**Alternative allele:** C  
**Called genotype:** 0/1 (T/C)  
**Allelic depth (AD):** 3,2  
**Read coverage:** 5×  
**Variant quality (QUAL):** 7.1  

**JBrowse Screenshot:**

<img width="1746" height="840" alt="image" src="https://github.com/user-attachments/assets/317b9dc6-b023-47bf-b632-3d89a49eb00d" />

**Explanation:**

This SNP was classified as a false positive because the variant caller identified a heterozygous T/C SNP that was absent from the truth set. The JBrowse alignment showed five reads covering this position, with three supporting the reference allele T and two supporting the alternative allele C (AD = 3,2). The low read coverage and variant quality score (QUAL = 7.1) indicate a low-confidence call. Limited sequencing evidence may have contributed to the false-positive result, although the exact cause cannot be confirmed from the alignment alone.


## AI Analysis - Pipeline Audit

**Model used:** Claude Sonnet 5 (Anthropic), accessed via the Claude web/app chat interface

**Date generated:** September 14, 2026

**Exact prompt:**

Write me a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired-end FASTQ files and ending with a filtered VCF file. Include all required steps, software and tools and command-line commands in the correct order. Assume I have a reference genome FASTA file and paired reads named sample_R1.fastq.gz and sample_R2.fastq.gz. Include read quality control, trimming if appropriate, reference preparation, read alignment, BAM processing, variant calling with the correct haploid ploidy setting and SNP filtering. Make the pipeline complete and directly runnable on a Linux command line. Do not omit commands or replace them with descriptions.

### Three things it got right

1. **Included the major steps of SNP calling in the correct order.** The AI started with quality control, followed by read trimming, reference preparation, alignment, BAM processing, variant calling, and SNP filtering. This follows the general workflow we learned in the labs.

2. **Included quality control before and after trimming.** The pipeline used FastQC to examine sequencing quality and fastp to trim reads. Checking read quality at different stages is important because low-quality bases and adapter contamination can affect alignment and SNP calling.

3. **Included important reference preparation and alignment steps.** The AI used BWA for reference indexing and alignment, samtools for BAM sorting and indexing, and included read-group information. It also recognized that ploidy needs to be considered when calling variants in a haploid organism.

### Three things I did not understand and wanted to learn more about

1. **GATK HaplotypeCaller versus bcftools.** The AI used GATK HaplotypeCaller and GenotypeGVCFs for variant calling. I wanted to understand how this approach differs from bcftools and what factors determine which tool is more appropriate.

2. **Duplicate marking.** The AI included GATK MarkDuplicates. I wanted to understand why duplicate reads are marked, how they affect SNP calling, and whether this step is necessary for all sequencing experiments.

3. **Different SNP filtering parameters.** The AI included QD, FS, MQ, MQRankSum, ReadPosRankSum, and SOR. I wanted to learn what these measurements mean, how their thresholds are selected, and whether they are appropriate for a haploid fungal genome.

### How specifically would I assess the results of this pipeline for accuracy?

I would first examine the FastQC and fastp reports to check sequencing quality, adapter contamination, and the number of reads retained after trimming. I would then examine the alignment statistics using samtools to evaluate mapping rates, coverage, and alignment quality.

Next, I would inspect the VCF file using bcftools to check the number of SNPs, quality scores, read depth, and genotype information. I would also verify that the variant caller used the correct ploidy setting.

If a reliable truth set were available, I would compare the called SNPs against it to calculate true positives, false positives, and false negatives. From these values, I would calculate precision, recall, and F1 score to evaluate the accuracy of SNP detection.

I would compare the results before and after filtering to determine whether filtering improved precision without removing too many true variants. I would also use JBrowse to visually examine selected SNP positions and investigate possible sequencing errors, low coverage, or alignment problems.

### What did the labs teach me that mattered for evaluating the AI-generated code?

The labs taught me how the different steps of a SNP-calling pipeline are connected and why each step is necessary.

I learned how to examine sequencing quality using FastQC and MultiQC, process reads using fastp, align reads to a reference genome using BWA-MEM2, process BAM files using samtools, and perform variant calling and filtering using bcftools.

I also learned that sequencing depth and read quality are not the same thing. Both influence SNP calling, but in different ways. Having more reads can improve coverage, while high-quality reads help reduce uncertainty caused by sequencing errors.

Another important lesson was understanding the difference between precision and recall. Filtering can remove false-positive calls, but overly stringent filtering can also remove true variants.

The labs also introduced me to JBrowse, which helped me understand how to examine aligned reads and investigate why a variant might have been missed or incorrectly called.

Most importantly, I learned that a pipeline completing without errors does not necessarily mean its results are accurate. Every step needs to be checked, and the final output must be evaluated.

### What is the value of learning about a computational genomics task before using AI for it?

Learning the fundamentals of computational genomics before using AI is important because it helps me understand what the generated commands are doing and whether they are scientifically appropriate.

AI can help organize workflows, suggest tools, and explain commands, but it can also produce incorrect syntax, inappropriate parameters, or unnecessary steps.

For instance, the generated pipeline includes ploidy arguments that need to be verified against the GATK version being used. It also runs the final statistics command on a file produced by an optional filtering step, which could cause the pipeline to fail if that step is skipped.

Without understanding the workflow, I might overlook these problems and assume the pipeline is correct simply because it was generated by AI.

Learning the task allows me to critically evaluate AI-generated code, troubleshoot errors, interpret results, and make informed decisions about the analysis.

Overall, AI can make computational genomics more efficient, but understanding the underlying methods is essential for producing reliable and reproducible scientific results.
