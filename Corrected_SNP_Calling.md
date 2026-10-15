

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

**The following script uses a loop to process Samples A, B, C, and D. Paired-end adapter detection and poly-G trimming were enabled. Quality and length filtering were disabled to preserve low-quality reads in Sample D while trimming adapters and poly-G tails.**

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
        --disable_quality_filtering \
        --disable_length_filtering \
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

| D | 1,609,300 | 1,609,300 | 150 bp | **[Enter corrected mean length from FASTQ count]** |

**Observations:**

Sample A retained all reads after trimming, with almost no change in average read length.

Sample B also retained all reads, but its total read count remained much lower than the other samples.

Sample C lost 32,042 reads after trimming, and the average read length decreased from 150 bp to approximately 125.9 bp. This is consistent with the removal of unwanted sequences, including adapters and poly-G tails.

Sample D initially lost almost all its reads under the earlier quality and length filters. After disabling those filters and retaining adapter/poly-G trimming, all 1,609,300 reads were preserved for downstream alignment. Its low read quality remains important when interpreting SNP calls.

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

| D | **[Recheck flagstat]** | **[Recheck flagstat]** | 19.1272× |

The mapping and properly paired percentages should be confirmed against the updated alignment reports, especially for Sample D. Sample A had approximately 20× mean depth, while Sample B had lower depth of approximately 4×, which may affect SNP detection. Sample C maintained approximately 16.4× depth after trimming.

After correcting the trimming settings, Sample D had approximately 19.13× mean depth instead of the earlier 0.0042×. Its reads still had low sequencing quality, which could affect variant accuracy.

The results show that a high mapping percentage does not necessarily mean a sample has sufficient coverage for reliable SNP calling.

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Used `bcftools mpileup` to collect information about the aligned reads at each genomic position and `bcftools call` to identify variants. **Performed joint variant calling on Samples A, B, C, and D together**, as requested by the instructor.

**Create the variant-calling script**

```bash
mkdir -p 04_bcftools
nano 04_bcftools/04_joint_call.sh
```

**The Script Content:**

```bash
#!/bin/bash
set -e
set -o pipefail
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
bcftools mpileup -f ref/sacCer3.fa -a FORMAT/DP,FORMAT/AD -Ou \
  03_bwamem2/Sample_A.sorted.bam \
  03_bwamem2/Sample_B.sorted.bam \
  03_bwamem2/Sample_C.sorted.bam \
  03_bwamem2/Sample_D.sorted.bam \
| bcftools call -m -v -Oz -o 04_bcftools/joint_samples.vcf.gz
bcftools index -t 04_bcftools/joint_samples.vcf.gz
```

**Run the script**

```bash
bash 04_bcftools/04_joint_call.sh
```

Generated bcftools statistics for the raw joint VCF using:

```bash
bcftools stats 04_bcftools/joint_samples.vcf.gz > 04_bcftools/joint_raw.stats.txt
```

### Results

**bcftools statistics report path:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/joint_raw.stats.txt`

The joint VCF contained **4,898 SNP records**. Joint calling uses information across the four samples rather than calling each sample independently. The original separate-sample SNP counts were replaced with the joint result.

## Step 5: Filtering (bcftools filter)

### Commands

Applied gentle and stringent filtering to compare how different filtering thresholds affected SNP detection.

Gentle filtering excluded variants with a QUAL score below 20 or a **total site depth across all samples** below 5.

Stringent filtering excluded variants with a QUAL score below 30, a **total site depth across all samples** below 10, or a site-level mapping quality below 40.

**Create filtering script**

```bash
nano 04_bcftools/04_filter_joint_snps.sh
```

**The script content**

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
# Gentle filtering of the joint VCF using total site depth.
bcftools filter -e 'QUAL<20 || INFO/DP<5' \
  04_bcftools/joint_samples.vcf.gz \
  -Oz -o 04_bcftools/joint_gentle.vcf.gz
bcftools index -t 04_bcftools/joint_gentle.vcf.gz
# Stringent filtering of the same joint VCF.
bcftools filter -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
  04_bcftools/joint_samples.vcf.gz \
  -Oz -o 04_bcftools/joint_stringent.vcf.gz
bcftools index -t 04_bcftools/joint_stringent.vcf.gz
```

**Run the script**

```bash
bash 04_bcftools/04_filter_joint_snps.sh
```

Generated bcftools statistics for all filtering levels.

```bash
for TYPE in raw gentle stringent; do
  case "$TYPE" in
    raw) VCF=04_bcftools/joint_samples.vcf.gz ;;
    gentle) VCF=04_bcftools/joint_gentle.vcf.gz ;;
    stringent) VCF=04_bcftools/joint_stringent.vcf.gz ;;
  esac
  bcftools stats "$VCF" > 04_bcftools/joint_${TYPE}.stats.txt
done
```

### Results

**Gentle filtering statistics report:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/joint_gentle.stats.txt`

**Stringent filtering statistics report:**

`/lustre/isaac24/proj/UTK0505/jsomani/test2/04_bcftools/joint_stringent.stats.txt`

| VCF | Number of SNPs |
| --- | ---: |
| Raw | 4,898 |
| Gentle | 4,862 |
| Stringent | 4,749 |

Gentle filtering removed 36 SNP records, whereas stringent filtering removed 149 records compared with the raw joint VCF. Stringent filtering was more restrictive, but whether these exclusions improved accuracy must be evaluated against the truth set.

## Step 6: Evaluation Against the Truth Set

### Commands

Used the provided evaluation script to compare my SNP calls against the truth dataset containing 5,000 known SNPs per sample.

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
    raw) VCF=04_bcftools/joint_samples.vcf.gz ;;
    gentle) VCF=04_bcftools/joint_gentle.vcf.gz ;;
    stringent) VCF=04_bcftools/joint_stringent.vcf.gz ;;
  esac
  python check/evaluate_snps_v4.py \
    --truth check/truth_snps.vcf \
    --calls "$VCF" \
    --all-samples \
    --tag "$TYPE" \
    --label joint_samples \
    --outdir 05_evaluation \
    --depth-vcf 04_bcftools/joint_samples.vcf.gz
done
```

**Run the script**

```bash
bash 05_evaluation/05_evaluate_joint_snps.sh
```

**Display the last 12 evaluation results:**

```bash
tail -n 12 05_evaluation/summary_all_runs.tsv
```

## Directory structure

From my `test2` analysis folder, I generated the directory structure using:

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
tree . > directory_structure.txt
cat directory_structure.txt
```

**[Paste the updated `tree .` output here. The original tree was generated before joint calling and no longer represents the current analysis files.]**

## Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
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

The evaluation showed that Samples A and C had the highest accuracy. Sample B had lower recall due to limited sequencing depth. Gentle filtering eliminated the 22 false positives in Sample B and reduced Sample D's false positives from 11 to 1, with small increases in false negatives. Stringent filtering removed more true variants and lowered recall across all four samples.

### Additional evaluation metrics requested by the script

| Sample | Filter | Recall het | Recall hom-alt | GT concordance | Ref dropout | Allelic dropout | Indels |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | raw | 0.9689 | 0.9756 | 0.9996 | 2 | 92 | 0 |
| A | gentle | 0.9682 | 0.9751 | 0.9996 | 2 | 94 | 0 |
| A | strict | 0.9469 | 0.9531 | 1.0000 | 0 | 157 | 0 |
| B | raw | 0.8368 | 0.9550 | 0.9173 | 366 | 482 | 0 |
| B | gentle | 0.8358 | 0.9545 | 0.9172 | 366 | 485 | 0 |
| B | strict | 0.8182 | 0.9335 | 0.9177 | 356 | 537 | 0 |
| C | raw | 0.9702 | 0.9756 | 0.9996 | 2 | 88 | 0 |
| C | gentle | 0.9689 | 0.9751 | 0.9996 | 2 | 92 | 0 |
| C | strict | 0.9469 | 0.9531 | 0.9998 | 1 | 157 | 0 |
| D | raw | 0.9641 | 0.9756 | 0.9981 | 9 | 106 | 0 |
| D | gentle | 0.9634 | 0.9751 | 0.9981 | 9 | 108 | 0 |
| D | strict | 0.9431 | 0.9531 | 0.9985 | 7 | 168 | 0 |

The lower heterozygous recall and higher dropout values in Sample B are consistent with its low coverage. All evaluated SNP sets reported zero indels.

## Assignment Analysis - Questions to Answer

### How did samples differ from each other in read count versus read quality? Why does each matter for SNP calling?

Samples A, B, C, and D differed in both the number of reads and their sequencing quality. Sample A had a high number of good-quality reads and approximately 20× sequencing depth. Sample B had fewer reads, resulting in only about 4× depth, even though its reads were generally of good quality. Sample C initially contained adapter contamination and poly-G sequences, but trimming improved its quality and it retained approximately 16.4× depth. Sample D had very poor read quality, but after correcting the trimming settings to avoid excessive read removal, it retained approximately 19.13× depth. Read count is important because sufficient coverage is needed to identify SNPs reliably, particularly heterozygous SNPs. Read quality is also important because sequencing errors can lead to incorrect SNP calls. These results show that both read quantity and read quality are important for accurate variant calling.

### What are the relative merits and drawbacks of filtering?

Filtering can improve SNP-calling accuracy by removing low-quality variants and reducing false positives. However, it can also remove true SNPs and increase false negatives. This was particularly clear in Sample B, where raw joint calling identified 4,426 true SNPs but also produced 22 false positives. Gentle filtering removed all false positives, but the number of correctly detected SNPs decreased slightly to 4,422. Stringent filtering reduced this number further to 4,327. In Samples A and C, raw calling already had high precision, so additional filtering mainly removed true variants without improving precision. Sample D also benefited slightly from gentle filtering, which reduced false positives from 11 to 1, but stringent filtering increased false negatives. Therefore, filtering is useful when low-quality calls produce false positives, but overly strict thresholds can be harmful when they remove true SNPs. The filtering thresholds should be selected based on the characteristics of the sequencing data rather than applying the same strict thresholds to every dataset.

### Pick two false negatives and two false positives.

**Working on it**

## AI Analysis - Pipeline Audit

**Model used:** **Claude Sonnet 5 (Anthropic), accessed via the Claude web/app chat

interface**

**Date generated:** **September 14, 2026**

**Exact prompt:** Write me a complete short-read SNP calling pipeline for a haploid fungal genome,

starting from paired-end FASTQ files and ending with a filtered VCF file. Include all

required steps, software and tools and command-line commands in the correct order.

Assume I have a reference genome FASTA file and paired reads named

sample_R1.fastq.gz and sample_R2.fastq.gz. Include read quality control, trimming if

appropriate, reference preparation, read alignment, BAM processing, variant calling

with the correct haploid ploidy setting and SNP filtering. Make the pipeline complete

and directly runnable on a Linux command line. Do not omit commands or replace

them with descriptions.&#x20;

### Three things it got right

**Working on it**

### Three things I did not understand and wanted to learn more about

**Working on it**

### How specifically would I assess the results of this pipeline for accuracy?

**Working on it**

### What did the labs teach me that mattered for evaluating the AI-generated code?

**Working on it**

### What is the value of learning about a computational genomics task before using AI for it?

**Working on it**