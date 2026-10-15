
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

**Run the Bash script.**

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

**Return to the Test 2 working directory and activate the environment:**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
conda activate snps
mkdir -p 02_fastp/trimmed 02_fastp/reports 02_fastp/trimmed_qc
```

**Create the corrected fastp script:**

```bash
nano 02_fastp/02_run_fastp.sh
```

**Script content:**

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
mkdir -p 02_fastp/trimmed 02_fastp/reports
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

The loop processes the four paired-end samples. I retained paired-end adapter detection and poly-G trimming but disabled quality and length filtering after the original settings removed almost all Sample D reads.

**Run fastp and post-trimming QC:**

```bash
bash 02_fastp/02_run_fastp.sh
fastqc -t 2 02_fastp/trimmed/*.fastq.gz -o 02_fastp/trimmed_qc/
multiqc 02_fastp/trimmed_qc/ -o 02_fastp/trimmed_qc/ -f
```

**Count reads and bases in the trimmed FASTQ files:**

```bash
for f in 02_fastp/trimmed/*.fastq.gz; do
    echo -ne "$f\t"
    zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n",r,b,b/r}'
done | column -t
```

### Results

**Post-trimming MultiQC:** `02_fastp/trimmed_qc/multiqc_report.html`

*Read counts combine R1 and R2.*

| Sample | Reads before | Reads after | Reads retained |
|---|---:|---:|---:|
| A | 1,609,300 | 1,609,300 | 100% |
| B | 321,860 | 321,860 | 100% |
| C | 1,609,300 | 1,577,258 | 98.01% |
| D | 1,609,300 | 1,609,300 | 100% |

### Observations

In my original analysis, Sample D retained only 718 reads after trimming. The previous script used `--qualified_quality_phred 20` and `--length_required 30`, which led to excessive read removal. I corrected the script to retain low-quality reads for downstream analysis while still trimming adapters and poly-G tails.

Samples A and B retained all reads. Sample C retained 98.01% of its reads, with 32,042 reads removed due to adapter dimers. Sample D retained all 1,609,300 reads. However, its read quality remained low: approximately 48.94% of bases were Q20 or higher, and 16.59% were Q30 or higher. Retaining these reads restored coverage; it did not improve their original base-call quality.

---

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands

**Create the alignment script:**

```bash
mkdir -p 03_bwamem2
nano 03_bwamem2/03_run_alignment.sh
```

**Script content:**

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
    | samtools sort -@ 2 -o 03_bwamem2/Sample_${SAMPLE}.sorted.bam -
    samtools index 03_bwamem2/Sample_${SAMPLE}.sorted.bam
done
```

**Run alignment:**

```bash
bash 03_bwamem2/03_run_alignment.sh
ls -lh 03_bwamem2/*.sorted.bam*
```

**Create the alignment statistics script:**

```bash
mkdir -p 03_bwamem2/stats
nano 03_bwamem2/03_run_stats.sh
```

**Script content:**

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
for SAMPLE in A B C D
do
    samtools flagstat 03_bwamem2/Sample_${SAMPLE}.sorted.bam > 03_bwamem2/stats/Sample_${SAMPLE}.flagstat.txt
    samtools stats 03_bwamem2/Sample_${SAMPLE}.sorted.bam > 03_bwamem2/stats/Sample_${SAMPLE}.stats.txt
    samtools coverage 03_bwamem2/Sample_${SAMPLE}.sorted.bam > 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

**Run statistics and MultiQC:**

```bash
bash 03_bwamem2/03_run_stats.sh
multiqc 03_bwamem2/stats/ -o 03_bwamem2/ -f
```

**Calculate length-weighted mean depth:**

```bash
for SAMPLE in A B C D; do
    echo -n "Sample $SAMPLE: "
    awk 'NR>1 {n+=$3-$2+1; d+=$7*($3-$2+1)} END {printf "%.4f X\n",d/n}' 03_bwamem2/stats/Sample_${SAMPLE}.coverage.txt
done
```

### Results

**Alignment MultiQC:** `03_bwamem2/multiqc_report.html`

| Sample | Mean depth after correction |
|---|---:|
| A | 19.9954× |
| B | 3.9992× |
| C | 16.4439× |
| D | 19.1272× |

### Observations

After rerunning alignment with the corrected trimmed reads, Samples A, B, and C had approximately 20×, 4×, and 16.44× mean depth, respectively. Sample D improved from 0.0042× in my previous analysis to 19.1272×. This shows that the original loss of coverage in Sample D was caused by excessive filtering. Sample B still has low coverage, which can affect SNP detection and genotyping even when reads align successfully.

---

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

I changed from calling each sample separately to jointly calling all four BAM files.

**Create the joint-calling script:**

```bash
nano 04_bcftools/04_joint_call.sh
```

**Script content:**

```bash
#!/bin/bash
set -e
set -o pipefail
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
bcftools mpileup \
  -f ref/sacCer3.fa \
  -a FORMAT/DP,FORMAT/AD \
  -Ou \
  03_bwamem2/Sample_A.sorted.bam \
  03_bwamem2/Sample_B.sorted.bam \
  03_bwamem2/Sample_C.sorted.bam \
  03_bwamem2/Sample_D.sorted.bam \
| bcftools call -m -v -Oz -o 04_bcftools/joint_samples.vcf.gz
bcftools index -t 04_bcftools/joint_samples.vcf.gz
```

**Run and inspect the joint VCF:**

```bash
bash 04_bcftools/04_joint_call.sh
bcftools query -l 04_bcftools/joint_samples.vcf.gz
bcftools stats 04_bcftools/joint_samples.vcf.gz > 04_bcftools/joint_samples.stats.txt
```

### Results

| Parameter | Result |
|---|---:|
| Samples | 4 |
| Joint variant records | 4,898 |
| SNP records | 4,898 |
| Indels | 0 |
| Multiallelic sites | 0 |

**Joint VCF:** `04_bcftools/joint_samples.vcf.gz`

### Observations

My previous analysis called SNPs independently for each sample. Following feedback, I used one `bcftools mpileup` command on all four sorted BAMs and one `bcftools call` command to generate a joint VCF. The result contained 4,898 SNP sites. Because a joint VCF includes genotypes for all four samples, a record at a site does not necessarily mean that every sample carries the alternative allele. Joint calling improved variant detection for low-coverage Sample B compared with separate calling.

---

## Step 5: SNP Filtering (bcftools filter)

### Commands

**Extract single-sample VCFs from the joint VCF:**

```bash
nano 04_bcftools/05_extract_samples.sh
```

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
for SAMPLE in A B C D
do
    bcftools view -s "03_bwamem2/Sample_${SAMPLE}.sorted.bam" \
      -Oz -o 04_bcftools/Sample_${SAMPLE}.vcf.gz \
      04_bcftools/joint_samples.vcf.gz
    bcftools index -t 04_bcftools/Sample_${SAMPLE}.vcf.gz
done
```

```bash
bash 04_bcftools/05_extract_samples.sh
```

**Create the gentle/stringent filtering script:**

```bash
nano 04_bcftools/05_filter_snps.sh
```

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
for SAMPLE in A B C D
do
    bcftools filter -e 'QUAL<20 || FMT/DP<5' \
      04_bcftools/Sample_${SAMPLE}.vcf.gz \
      -Oz -o 04_bcftools/Sample_${SAMPLE}.gentle.vcf.gz
    bcftools index -t 04_bcftools/Sample_${SAMPLE}.gentle.vcf.gz

    bcftools filter -e 'QUAL<30 || FMT/DP<10 || INFO/MQ<40' \
      04_bcftools/Sample_${SAMPLE}.vcf.gz \
      -Oz -o 04_bcftools/Sample_${SAMPLE}.stringent.vcf.gz
    bcftools index -t 04_bcftools/Sample_${SAMPLE}.stringent.vcf.gz
done
```

```bash
bash 04_bcftools/05_filter_snps.sh
```

The numerical filtering thresholds were retained from my original analysis. Because the VCFs came from joint calling, I used `FMT/DP` to apply a per-sample depth requirement rather than `INFO/DP`, which is site-level depth.

### Results

| Sample | Gentle VCF records | Stringent VCF records |
|---|---:|---:|
| A | 4,862 | 4,719 |
| B | 1,748 | 37 |
| C | 4,861 | 4,580 |
| D | 4,862 | 4,687 |

*These are retained VCF records, not necessarily non-reference genotype calls. Some retained records have genotype `0/0`.*

### Observations

Samples A, C, and D retained most records after gentle filtering, while stringent filtering removed more records. Sample B showed the greatest loss: 1,748 gentle records and only 37 stringent records. Sample B has approximately 4× mean depth, so many positions fail the 10× minimum depth used by the stringent filter. This shows that filtering criteria must be interpreted in the context of coverage.

---

## Step 6: Evaluation Against the Truth Set

### Commands

I used the provided `evaluate_snps_v4.py` program to evaluate raw joint calls and the separately filtered calls against the truth set of 5,000 SNPs per sample.

**Evaluate the raw joint VCF:**

```bash
mkdir -p 05_evaluation
python check/evaluate_snps_v4.py \
  --truth check/truth_snps.vcf \
  --calls 04_bcftools/joint_samples.vcf.gz \
  --outdir 05_evaluation \
  --label joint_samples \
  --tag raw \
  --all-samples \
  --depth-vcf 04_bcftools/joint_samples.vcf.gz
```

**Create the filtered evaluation script:**

```bash
nano 05_evaluation/06_evaluate_filtered.sh
```

```bash
#!/bin/bash
set -e
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
for SAMPLE in A B C D
do
    for TYPE in gentle stringent
    do
        python check/evaluate_snps_v4.py \
          --truth check/truth_snps.vcf \
          --calls 04_bcftools/Sample_${SAMPLE}.${TYPE}.vcf.gz \
          --outdir 05_evaluation \
          --label Sample_${SAMPLE} \
          --tag ${TYPE} \
          --sample "03_bwamem2/Sample_${SAMPLE}.sorted.bam" \
          --depth-vcf 04_bcftools/Sample_${SAMPLE}.vcf.gz \
          --bam 03_bwamem2/Sample_${SAMPLE}.sorted.bam
    done
done
```

```bash
bash 05_evaluation/06_evaluate_filtered.sh
cat 05_evaluation/summary_all_runs.tsv
```

### Results: Raw SNP Detection

| Sample | TP | FP | FN | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| A | 4,858 | 0 | 142 | 1.0000 | 0.9716 | 0.9856 |
| B | 4,426 | 22 | 574 | 0.9951 | 0.8852 | 0.9369 |
| C | 4,862 | 0 | 138 | 1.0000 | 0.9724 | 0.9860 |
| D | 4,844 | 11 | 156 | 0.9977 | 0.9688 | 0.9831 |

### Results: Raw Genotyping Accuracy

| Metric | A | B | C | D |
|---|---:|---:|---:|---:|
| Heterozygous recall | 0.9689 | 0.8368 | 0.9702 | 0.9641 |
| Homozygous-alt recall | 0.9756 | 0.9550 | 0.9756 | 0.9756 |
| Genotype concordance | 0.9996 | 0.9173 | 0.9996 | 0.9981 |
| Reference dropout | 2 | 366 | 2 | 9 |
| Allelic dropout | 92 | 482 | 88 | 106 |
| Indels | 0 | 0 | 0 | 0 |

### Results: Raw, Gentle, and Stringent Calls

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
| A | raw | 4,858 | 0 | 142 | 1.0000 | 0.9716 | 0.9856 |
| A | gentle | 4,855 | 0 | 145 | 1.0000 | 0.9710 | 0.9853 |
| A | stringent | 4,717 | 0 | 283 | 1.0000 | 0.9434 | 0.9709 |
| B | raw | 4,426 | 22 | 574 | 0.9951 | 0.8852 | 0.9369 |
| B | gentle | 1,721 | 0 | 3,279 | 1.0000 | 0.3442 | 0.5121 |
| B | stringent | 37 | 0 | 4,963 | 1.0000 | 0.0074 | 0.0147 |
| C | raw | 4,862 | 0 | 138 | 1.0000 | 0.9724 | 0.9860 |
| C | gentle | 4,856 | 0 | 144 | 1.0000 | 0.9712 | 0.9854 |
| C | stringent | 4,580 | 0 | 420 | 1.0000 | 0.9160 | 0.9562 |
| D | raw | 4,844 | 11 | 156 | 0.9977 | 0.9688 | 0.9831 |
| D | gentle | 4,841 | 1 | 159 | 0.9998 | 0.9682 | 0.9837 |
| D | stringent | 4,674 | 0 | 326 | 1.0000 | 0.9348 | 0.9663 |

### Observations

**Sample A:** Raw calling detected 4,858 true positives and no false positives, with F1 = 0.9856. Gentle filtering made little difference; stringent filtering lowered recall without improving precision.

**Sample B:** Raw joint calling detected 4,426 true positives, compared with 3,728 in the earlier separately called analysis. However, low depth (about 4×) continued to affect genotyping: genotype concordance was 0.9173, with 366 reference-dropout and 482 allelic-dropout events. Gentle filtering reduced recall to 0.3442, and stringent filtering reduced it to 0.0074 because many positions failed the depth requirement.

**Sample C:** Raw calling detected 4,862 true positives with no false positives (F1 = 0.9860). The result remained similar after gentle filtering, but stringent filtering removed additional true SNPs.

**Sample D:** The correction to trimming restored mean depth to 19.1272×. Raw joint calling detected 4,844 true positives, compared with only 2 in the previous analysis. Gentle filtering slightly improved F1 from 0.9831 to 0.9837; stringent filtering reduced recall.

Overall, filtering reduced false positives in Samples B and D but also removed many true SNPs, especially in low-coverage Sample B. These results demonstrate why filtering thresholds and sequencing depth must be considered together.

---

## Directory Structure

**Generate an updated directory listing after completing the corrected workflow:**

```bash
cd /lustre/isaac24/proj/UTK0505/jsomani/test2
tree . > directory_structure.txt
```

The key output files in the corrected analysis are:

```text
01_fastqc/multiqc_report.html
02_fastp/02_run_fastp.sh
02_fastp/trimmed/
02_fastp/reports/
02_fastp/trimmed_qc/multiqc_report.html
03_bwamem2/03_run_alignment.sh
03_bwamem2/03_run_stats.sh
03_bwamem2/Sample_A.sorted.bam
03_bwamem2/Sample_B.sorted.bam
03_bwamem2/Sample_C.sorted.bam
03_bwamem2/Sample_D.sorted.bam
03_bwamem2/multiqc_report.html
04_bcftools/04_joint_call.sh
04_bcftools/joint_samples.vcf.gz
04_bcftools/05_extract_samples.sh
04_bcftools/05_filter_snps.sh
04_bcftools/Sample_A.gentle.vcf.gz
04_bcftools/Sample_A.stringent.vcf.gz
04_bcftools/Sample_B.gentle.vcf.gz
04_bcftools/Sample_B.stringent.vcf.gz
04_bcftools/Sample_C.gentle.vcf.gz
04_bcftools/Sample_C.stringent.vcf.gz
04_bcftools/Sample_D.gentle.vcf.gz
04_bcftools/Sample_D.stringent.vcf.gz
05_evaluation/06_evaluate_filtered.sh
05_evaluation/summary_all_runs.tsv
check/truth_snps.vcf
check/evaluate_snps_v4.py
```

This is a list of important files, not a full `tree` output. The complete current tree should be generated directly from Sphinx so that no obsolete paths are presented as current.

---

## Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
| A | raw | 4858 | 0 | 142 | 1.0000 | 0.9716 | 0.9856 |
| A | gentle | 4855 | 0 | 145 | 1.0000 | 0.9710 | 0.9853 |
| A | stringent | 4717 | 0 | 283 | 1.0000 | 0.9434 | 0.9709 |
| B | raw | 4426 | 22 | 574 | 0.9951 | 0.8852 | 0.9369 |
| B | gentle | 1721 | 0 | 3279 | 1.0000 | 0.3442 | 0.5121 |
| B | stringent | 37 | 0 | 4963 | 1.0000 | 0.0074 | 0.0147 |
| C | raw | 4862 | 0 | 138 | 1.0000 | 0.9724 | 0.9860 |
| C | gentle | 4856 | 0 | 144 | 1.0000 | 0.9712 | 0.9854 |
| C | stringent | 4580 | 0 | 420 | 1.0000 | 0.9160 | 0.9562 |
| D | raw | 4844 | 11 | 156 | 0.9977 | 0.9688 | 0.9831 |
| D | gentle | 4841 | 1 | 159 | 0.9998 | 0.9682 | 0.9837 |
| D | stringent | 4674 | 0 | 326 | 1.0000 | 0.9348 | 0.9663 |

## Assignment Analysis - Questions to Answer

### How did samples differ from each other in read count versus read quality? Why does each matter for SNP calling?

Sample A had 1,609,300 reads (R1 + R2), no major quality problem, and approximately 20× mean depth. Sample B had only 321,860 reads, producing about 4× depth despite generally good read quality. Sample C had adapter and poly-G contamination; trimming removed unwanted sequences, and its corrected mean depth was about 16.44×. Sample D had the same original read count as A and C but low base-call quality. My first trimming settings removed nearly all Sample D reads, leaving 0.0042× depth. After correcting trimming, its depth increased to 19.1272×.

Read count affects how often each position is sequenced. Low depth makes it difficult to distinguish heterozygous genotypes and can cause true SNPs to be missed. Read quality affects confidence in each observed base; sequencing errors can create false-positive calls or incorrect genotypes. Sample B illustrates the effect of low read count, while Sample D illustrates the effect of low read quality and overly aggressive trimming.

### What are the relative merits and drawbacks of filtering?

Filtering can remove low-confidence calls and reduce false positives, but it can also remove true variants and increase false negatives. In Sample B, raw joint calling detected 4,426 true positives and 22 false positives. Gentle filtering removed the false positives but retained only 1,721 true positives; stringent filtering retained just 37. The strong reduction is consistent with its approximately 4× mean depth and the minimum-depth thresholds of 5× and 10×. Samples A and C already had no false positives in the raw calls, so filtering mainly reduced recall. Sample D's gentle filtering reduced false positives from 11 to 1 while losing only three true positives, slightly improving its F1 score. Thus, stricter filtering is not automatically better, particularly for low-depth samples.

### Pick two false negatives and two false positives.

**Needs actual genomic coordinates from the evaluation output. Do not invent these examples.** Select two entries from the corrected `05_evaluation/Sample_B_raw_false_negatives.tsv` or `Sample_D_raw_false_negatives.tsv`, and two entries from `05_evaluation/Sample_B_raw_false_positives.tsv` or `Sample_D_raw_false_positives.tsv`. Report the chromosome, position, expected/called genotype where available, and a brief explanation based on the evidence. The relevant files were generated by the professor's evaluation script.

---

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
them with descriptions. 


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
