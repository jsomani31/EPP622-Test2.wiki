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

