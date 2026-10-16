Welcome to the EPP622-2026-SNPCalling wiki!

# Lab Notebook Wiki 

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Sydney Reeves

Server: - /lustre/isaac24/proj/UTK0505/sydareev

Repository URL: https://github.com/sydareev/EPP622-2026-SNPCalling/wiki

## Setup

Create directory and symbolically link provided files.

```bash
## I created a directory for the Test 2 analysis within my EPP622 analyses directory and created separate subdirectories for each major step of the SNP-calling pipeline.

cd /lustre/isaac24/proj/UTK0505/sydareev/analyses
mkdir test2
cd test2
mkdir 01_fastqc 02_fastp 03_bwamem2 04_bcftools 05_filtering 06_evaluation

## The analysis directory is:

    /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2

## I then symbolically linked the provided raw paired-end FASTQ files into the 01_fastqc directory. Symbolic links allow the provided read files to be accessed without creating additional copies.

    cd /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/01_fastqc
    ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*.fastq.gz .
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Comments 

```
## Activated the snps environment
conda activate snps

## Ran FastQC on all raw reads.
fastqc *.fastq.gz

## Combined the eight FastQC reports into one MultiQC report.
multiqc .
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/01_fastqc/multiqc_report.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| **Sample** | **Total reads** | **Total bases** | **Quality issues?** |
| ---------- | --------------- | --------------- | ------------------- |
| A          | 1,609,300       | 241,395,000     | Problem free        |
| B          | 321,860         | 48,279,000      | Low coverage        |
| C          | 1,609,300       | 241,395,000     | Adapter and polyG issues |
| D          | 1,609,300       | 241,395,000     | Low quality         |

## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

### Commands

Comments 

```
## I symbolically linked the provided raw paired-end FASTQ files into the 02_fastp directory.

ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*.fastq.gz .

## I created fastq.sh based on the fastp loop used in the class lab. I added --trim_poly_g because the simulated reads require poly-G tail trimming.

for R1 in *R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename

    fastp   --in1 ${basename}_R1.fastq.gz \
        --out1 ${basename}_R1.trimmed.fastq.gz \
        --in2 ${basename}_R2.fastq.gz \
        --out2 ${basename}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html

done

## I ran the fastp script.

bash fastq.sh

## I created directories for the FastQC results from the trimmed reads and ran FastQC on all eight trimmed FASTQ files.

mkdir trimmed_fastqc
fastqc *.trimmed.fastq.gz -o trimmed_fastqc

## I ran MultiQC from the trimmed_fastqc directory so the report contained only the trimmed-read FastQC results and did not include the fastp JSON files.

cd trimmed_fastqc
multiqc .
cd ..

## I calculated the size of the reference genome from the FASTA index for use in calculating coverage.

awk '{sum += $2} END {print sum}' /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/02_fastp/trimmed_fastqc/multiqc_report.html`

For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.

| **Sample** | **Reads before** | **Reads after** | **Mean length before** | **Mean length after** | **Coverage** |
| ---------- | ---------------- | --------------- | ---------------------- | --------------------- | ------------ |
| A          | 1,609,300        | 1,609,300       | 150.0                  | 150.0                 | 20.0x        |
| B          | 321,860          | 321,860         | 150.0                  | 150.0                 | 4.0x         |
| C          | 1,609,300        | 1,577,258       | 150.0                  | 125.9                 | 16.4x        |
| D          | 1,609,300        | 1,609,300       | 150.0                  | 150.0                 | 20.0x        |

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands 

```
## I symbolically linked the trimmed paired-end FASTQ files from the fastp analysis into the 03_bwamem2 directory.

ln -s ../02_fastp/*.trimmed.fastq.gz .

## I symbolically linked the provided reference genome and its index files into the 03_bwamem2 directory.

ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa* .

## I aligned each pair of trimmed reads to the sacCer3 reference genome with bwa-mem2, sorted the alignments with samtools, and indexed each sorted BAM file.

for R1 in *_R1.trimmed.fastq.gz
do
    R2="${R1/_R1/_R2}"
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    bwa-mem2 mem sacCer3.fa -t 2 $R1 $R2 | samtools sort -@ 2 -o $SAMPLE.sorted.bam -
    samtools index "$SAMPLE.sorted.bam"
done

## I used samtools flagstat to examine the mapping statistics for each alignment.

for bam in *.sorted.bam
do
    echo "===== $bam ====="
    samtools flagstat $bam
done

## I calculated the mean depth across the reference genome for each sample.

for bam in *.sorted.bam
do
    echo -n "$bam: "
    samtools depth -a $bam | awk '{sum+=$3; n++} END {print sum/n}'
done

## I generated samtools flagstat and stats files for each alignment for use with MultiQC.

for bam in *.sorted.bam
do
    SAMPLE="${bam%.sorted.bam}"
    samtools flagstat $bam > ${SAMPLE}.flagstat.txt
    samtools stats $bam > ${SAMPLE}.stats.txt
done

## I combined the samtools results into a MultiQC report.

multiqc .
```


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/03_bwamem2/multiqc_report.html`

| **Sample** | **% mapped** | **% properly paired** | **Mean depth** |
| ---------- | ------------ | --------------------- | -------------- |
| A          | 100.00%      | 100.00%               | 20.00x         |
| B          | 100.00%      | 100.00%               | 4.00x          |
| C          | 100.00%      | 100.00%               | 16.44x         |
| D          | 100.00%      | 100.00%               | 19.13x         |


## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

```bash
## I symbolically linked the sorted BAM files and their indexes from the alignment step into the 04_bcftools directory.

ln -s ../03_bwamem2/*.sorted.bam .
ln -s ../03_bwamem2/*.sorted.bam.bai .

## I symbolically linked the reference genome and its FASTA index into the 04_bcftools directory.

ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa .
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai .

## I created a list of the four sorted BAM files to use for joint SNP calling.

printf '%s\n' Sample_A.sorted.bam Sample_B.sorted.bam Sample_C.sorted.bam Sample_D.sorted.bam > bam_list.txt

## I used bcftools mpileup and call to identify variants jointly across all four samples.

bcftools mpileup \
    -Ou \
    -q 5 \
    -b bam_list.txt \
    -f sacCer3.fa \
    -a AD,ADF,ADR,DP,SP | \
bcftools call -m -v -Oz -o test2_data.raw.vcf.gz

## I checked which samples were included in the joint VCF.

bcftools query -l test2_data.raw.vcf.gz

## I counted the total variant records in the joint VCF.

bcftools view -H test2_data.raw.vcf.gz | wc -l
```

### Results

Joint SNP calling output file: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/04_bcftools/test2_data.raw.vcf.gz`

The VCF contains all four samples:

- Sample_A.sorted.bam
- Sample_B.sorted.bam
- Sample_C.sorted.bam
- Sample_D.sorted.bam

Total variant records: **4,920**

These are variant records across all four samples, not individual sample SNP counts.

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try gentle filtering and more stringent filtering.

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site-level mapping quality of less than 40.

```bash
## I symbolically linked the joint VCF from Step 4 into the 05_filtering directory.

ln -s ../04_bcftools/test2_data.raw.vcf.gz .

## I extracted the VCF header.

bcftools view -h test2_data.raw.vcf.gz > test2_data.header.txt

## I corrected the MQ field declaration from Integer to Float to resolve a bcftools warning.

sed -i '/^##INFO=<ID=MQ,/s/Type=Integer/Type=Float/' test2_data.header.txt

## I applied the corrected header to the raw VCF.

bcftools reheader \
    -h test2_data.header.txt \
    -o test2_data.raw.corrected.vcf.gz \
    test2_data.raw.vcf.gz

## I applied gentle filtering to the jointly called variants.

bcftools filter \
    -e 'QUAL<20 || INFO/DP<5' \
    -Oz \
    -o test2_data.gentle.vcf.gz \
    test2_data.raw.corrected.vcf.gz

## I applied stringent filtering to the jointly called variants.

bcftools filter \
    -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
    -Oz \
    -o test2_data.stringent.vcf.gz \
    test2_data.raw.corrected.vcf.gz

## I generated bcftools stats reports for the raw, gently filtered, and stringently filtered variants.

for filter in raw.corrected gentle stringent
do
    bcftools stats test2_data.${filter}.vcf.gz > test2_data.${filter}.stats.txt
done

## I counted the total variant records for each filtering approach.

for filter in raw.corrected gentle stringent
do
    echo "$filter"
    bcftools view -H test2_data.${filter}.vcf.gz | wc -l
done
```

### Results

bcftools stats report paths:

Raw: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/test2_data.raw.corrected.stats.txt`

Gentle: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/test2_data.gentle.stats.txt`

Stringent: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/test2_data.stringent.stats.txt`

| **VCF** | **Total variant records** | **Records removed** |
|---|---:|---:|
| Raw | 4,920 | 0 |
| Gentle | 4,869 | 51 |
| Stringent | 4,774 | 146 |

The gentle filtering removed 51 variant records, while stringent filtering removed 146 variant records.

These counts represent variant records across the jointly called dataset. The filtering was applied using site-level values across the samples.


## Step 6: Evaluation Against the Truth Set

### Commands

```bash
## I symbolically linked the evaluation script and truth SNP set into the 06_evaluation directory.

ln -s /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py .
ln -s /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf .

## I checked the options available in the evaluation script.

python3 evaluate_snps_v4.py --help

## I symbolically linked the jointly called VCF files from Step 5.

ln -s ../05_filtering/test2_data.*.vcf.gz .

## I evaluated the raw joint SNP calls for all four samples.

python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf \
    --calls test2_data.raw.corrected.vcf.gz \
    --all-samples \
    --tag raw \
    --outdir joint_raw

## I evaluated the gently filtered joint SNP calls for all four samples.

python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf \
    --calls test2_data.gentle.vcf.gz \
    --all-samples \
    --tag gentle \
    --outdir joint_gentle

## I evaluated the stringently filtered joint SNP calls for all four samples.

python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf \
    --calls test2_data.stringent.vcf.gz \
    --all-samples \
    --tag stringent \
    --outdir joint_stringent
```

### Results

Each sample was evaluated against the 5,000 SNPs in the provided truth set.

#### SNP Detection

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|
| A | Raw | 4,875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | Gentle | 4,864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | Stringent | 4,772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | Raw | 4,422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | Gentle | 4,419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | Stringent | 4,347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | Raw | 4,871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | Gentle | 4,865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | Stringent | 4,772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | Raw | 4,859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | Gentle | 4,851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | Stringent | 4,761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

TP = true positives, FP = false positives, FN = false negatives.

#### Genotyping and Additional Metrics

| Sample | Filter | Recall Het | Recall Hom | Genotype Concordance | Ref Dropout | Allelic Dropout | Indels |
|---|---|---:|---:|---:|---:|---:|---:|
| A | Raw | 0.9739 | 0.9765 | 0.9990 | 5 | 77 | 0 |
| A | Gentle | 0.9712 | 0.9751 | 0.9998 | 1 | 85 | 0 |
| A | Stringent | 0.9516 | 0.9585 | 1.0000 | 0 | 143 | 0 |
| B | Raw | 0.8375 | 0.9521 | 0.9156 | 373 | 480 | 0 |
| B | Gentle | 0.8365 | 0.9521 | 0.9158 | 372 | 483 | 0 |
| B | Stringent | 0.8216 | 0.9384 | 0.9174 | 359 | 527 | 0 |
| C | Raw | 0.9729 | 0.9761 | 0.9984 | 8 | 80 | 0 |
| C | Gentle | 0.9716 | 0.9751 | 0.9986 | 7 | 84 | 0 |
| C | Stringent | 0.9516 | 0.9585 | 0.9998 | 1 | 143 | 0 |
| D | Raw | 0.9695 | 0.9751 | 0.9975 | 12 | 90 | 0 |
| D | Gentle | 0.9672 | 0.9746 | 0.9979 | 10 | 97 | 0 |
| D | Stringent | 0.9479 | 0.9585 | 0.9981 | 9 | 154 | 0 |

### Interpretation

Sample B had the lowest recall and F1 scores across all three filtering approaches. Its heterozygous SNP recall was also substantially lower than its homozygous SNP recall, and it had more reference and allelic dropout than the other samples.

Gentle filtering eliminated the false positives in Samples B and C and reduced those in Sample D from 15 to 1. Stringent filtering eliminated all false positives, but also increased the number of false negatives in every sample.

Raw SNP calls produced the highest F1 scores for Samples A and C. Gentle filtering produced the highest F1 scores for Samples B and D.

No indels were reported for any of the four samples under any filtering approach.

### Output Files

Raw evaluation: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/06_evaluation/joint_raw/`

Gentle evaluation: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/06_evaluation/joint_gentle/`

Stringent evaluation: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/06_evaluation/joint_stringent/`

Each directory contains a `summary_all_runs.tsv` file and individual false-positive, false-negative, and genotype-confusion tables for each sample.


## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```

.
├── 01_fastqc
│   ├── multiqc_data
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_report.html
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
│   ├── Sample_D_R2_fastqc.html
│   ├── Sample_D_R2_fastqc.zip
│   └── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
├── 02_fastp
│   ├── fastq.sh
│   ├── Sample_A.fastp.html
│   ├── Sample_A.fastp.json
│   ├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_B.fastp.html
│   ├── Sample_B.fastp.json
│   ├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_C.fastp.html
│   ├── Sample_C.fastp.json
│   ├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_D.fastp.html
│   ├── Sample_D.fastp.json
│   ├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
│   ├── Sample_D_R1.trimmed.fastq.gz
│   ├── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
│   ├── Sample_D_R2.trimmed.fastq.gz
│   └── trimmed_fastqc
│       ├── multiqc_data
│       │   ├── fastqc_adapter_content_plot.txt
│       │   ├── fastqc_per_base_n_content_plot.txt
│       │   ├── fastqc_per_base_sequence_quality_plot.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│       │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│       │   ├── fastqc_per_sequence_quality_scores_plot.txt
│       │   ├── fastqc_sequence_counts_plot.txt
│       │   ├── fastqc_sequence_duplication_levels_plot.txt
│       │   ├── fastqc_sequence_length_distribution_plot.txt
│       │   ├── fastqc-status-check-heatmap.txt
│       │   ├── llms-full.txt
│       │   ├── multiqc_citations.txt
│       │   ├── multiqc_data.json
│       │   ├── multiqc_fastqc.txt
│       │   ├── multiqc_general_stats.txt
│       │   ├── multiqc.log
│       │   ├── multiqc.parquet
│       │   ├── multiqc_software_versions.txt
│       │   └── multiqc_sources.txt
│       ├── multiqc_report.html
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
│       └── Sample_D_R2.trimmed_fastqc.zip
├── 03_bwamem2
│   ├── multiqc_data
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools_alignment_plot.txt
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools_insert_size.txt
│   │   └── samtools-stats-dp.txt
│   ├── multiqc_report.html
│   ├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
│   ├── sacCer3.fa.0123 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.0123
│   ├── sacCer3.fa.amb -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.amb
│   ├── sacCer3.fa.ann -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.ann
│   ├── sacCer3.fa.bwt.2bit.64 -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.bwt.2bit.64
│   ├── sacCer3.fa.fai -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai
│   ├── sacCer3.fa.pac -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.pac
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A_R1.trimmed.fastq.gz -> ../02_fastp/Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz -> ../02_fastp/Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B_R1.trimmed.fastq.gz -> ../02_fastp/Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz -> ../02_fastp/Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C_R1.trimmed.fastq.gz -> ../02_fastp/Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz -> ../02_fastp/Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D_R1.trimmed.fastq.gz -> ../02_fastp/Sample_D_R1.trimmed.fastq.gz
│   ├── Sample_D_R2.trimmed.fastq.gz -> ../02_fastp/Sample_D_R2.trimmed.fastq.gz
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   └── Sample_D.stats.txt
├── 04_bcftools
│   ├── bam_list.txt
│   ├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
│   ├── sacCer3.fa.fai -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai
│   ├── Sample_A.pileup.bcf
│   ├── Sample_A.raw.bcf
│   ├── Sample_A.raw.stats.txt
│   ├── Sample_A.sorted.bam -> ../03_bwamem2/Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai -> ../03_bwamem2/Sample_A.sorted.bam.bai
│   ├── Sample_B.pileup.bcf
│   ├── Sample_B.raw.bcf
│   ├── Sample_B.raw.stats.txt
│   ├── Sample_B.sorted.bam -> ../03_bwamem2/Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai -> ../03_bwamem2/Sample_B.sorted.bam.bai
│   ├── Sample_C.pileup.bcf
│   ├── Sample_C.raw.bcf
│   ├── Sample_C.raw.stats.txt
│   ├── Sample_C.sorted.bam -> ../03_bwamem2/Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai -> ../03_bwamem2/Sample_C.sorted.bam.bai
│   ├── Sample_D.pileup.bcf
│   ├── Sample_D.raw.bcf
│   ├── Sample_D.raw.stats.txt
│   ├── Sample_D.sorted.bam -> ../03_bwamem2/Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai -> ../03_bwamem2/Sample_D.sorted.bam.bai
│   └── test2_data.raw.vcf.gz
├── 05_filtering
│   ├── Sample_A.gentle.bcf
│   ├── Sample_A.gentle.stats.txt
│   ├── Sample_A.raw.bcf -> ../04_bcftools/Sample_A.raw.bcf
│   ├── Sample_A.stringent.bcf
│   ├── Sample_A.stringent.stats.txt
│   ├── Sample_B.gentle.bcf
│   ├── Sample_B.gentle.stats.txt
│   ├── Sample_B.raw.bcf -> ../04_bcftools/Sample_B.raw.bcf
│   ├── Sample_B.stringent.bcf
│   ├── Sample_B.stringent.stats.txt
│   ├── Sample_C.gentle.bcf
│   ├── Sample_C.gentle.stats.txt
│   ├── Sample_C.raw.bcf -> ../04_bcftools/Sample_C.raw.bcf
│   ├── Sample_C.stringent.bcf
│   ├── Sample_C.stringent.stats.txt
│   ├── Sample_D.gentle.bcf
│   ├── Sample_D.gentle.stats.txt
│   ├── Sample_D.raw.bcf -> ../04_bcftools/Sample_D.raw.bcf
│   ├── Sample_D.stringent.bcf
│   ├── Sample_D.stringent.stats.txt
│   ├── test2_data.gentle.stats.txt
│   ├── test2_data.gentle.vcf.gz
│   ├── test2_data.header.txt
│   ├── test2_data.raw.corrected.stats.txt
│   ├── test2_data.raw.corrected.vcf.gz
│   ├── test2_data.raw.vcf.gz -> ../04_bcftools/test2_data.raw.vcf.gz
│   ├── test2_data.stringent.stats.txt
│   └── test2_data.stringent.vcf.gz
└── 06_evaluation
    ├── evaluate_snps_v4.py -> /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py
    ├── joint_gentle
    │   ├── Sample_A_gentle_false_negatives.tsv
    │   ├── Sample_A_gentle_false_positives.tsv
    │   ├── Sample_A_gentle_genotype_confusion.tsv
    │   ├── Sample_B_gentle_false_negatives.tsv
    │   ├── Sample_B_gentle_false_positives.tsv
    │   ├── Sample_B_gentle_genotype_confusion.tsv
    │   ├── Sample_C_gentle_false_negatives.tsv
    │   ├── Sample_C_gentle_false_positives.tsv
    │   ├── Sample_C_gentle_genotype_confusion.tsv
    │   ├── Sample_D_gentle_false_negatives.tsv
    │   ├── Sample_D_gentle_false_positives.tsv
    │   ├── Sample_D_gentle_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── joint_raw
    │   ├── Sample_A_raw_false_negatives.tsv
    │   ├── Sample_A_raw_false_positives.tsv
    │   ├── Sample_A_raw_genotype_confusion.tsv
    │   ├── Sample_B_raw_false_negatives.tsv
    │   ├── Sample_B_raw_false_positives.tsv
    │   ├── Sample_B_raw_genotype_confusion.tsv
    │   ├── Sample_C_raw_false_negatives.tsv
    │   ├── Sample_C_raw_false_positives.tsv
    │   ├── Sample_C_raw_genotype_confusion.tsv
    │   ├── Sample_D_raw_false_negatives.tsv
    │   ├── Sample_D_raw_false_positives.tsv
    │   ├── Sample_D_raw_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── joint_stringent
    │   ├── Sample_A_stringent_false_negatives.tsv
    │   ├── Sample_A_stringent_false_positives.tsv
    │   ├── Sample_A_stringent_genotype_confusion.tsv
    │   ├── Sample_B_stringent_false_negatives.tsv
    │   ├── Sample_B_stringent_false_positives.tsv
    │   ├── Sample_B_stringent_genotype_confusion.tsv
    │   ├── Sample_C_stringent_false_negatives.tsv
    │   ├── Sample_C_stringent_false_positives.tsv
    │   ├── Sample_C_stringent_genotype_confusion.tsv
    │   ├── Sample_D_stringent_false_negatives.tsv
    │   ├── Sample_D_stringent_false_positives.tsv
    │   ├── Sample_D_stringent_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_A_gentle
    │   ├── Sample_A_gentle_false_negatives.tsv
    │   ├── Sample_A_gentle_false_positives.tsv
    │   ├── Sample_A_gentle_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_A.gentle.bcf -> ../05_filtering/Sample_A.gentle.bcf
    ├── Sample_A.gentle.vcf
    ├── Sample_A_raw
    │   ├── Sample_A_raw_false_negatives.tsv
    │   ├── Sample_A_raw_false_positives.tsv
    │   ├── Sample_A_raw_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_A.raw.bcf -> ../04_bcftools/Sample_A.raw.bcf
    ├── Sample_A.raw.vcf
    ├── Sample_A_stringent
    │   ├── Sample_A_stringent_false_negatives.tsv
    │   ├── Sample_A_stringent_false_positives.tsv
    │   ├── Sample_A_stringent_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_A.stringent.bcf -> ../05_filtering/Sample_A.stringent.bcf
    ├── Sample_A.stringent.vcf
    ├── Sample_B_gentle
    │   ├── Sample_B_gentle_false_negatives.tsv
    │   ├── Sample_B_gentle_false_positives.tsv
    │   ├── Sample_B_gentle_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_B.gentle.bcf -> ../05_filtering/Sample_B.gentle.bcf
    ├── Sample_B.gentle.vcf
    ├── Sample_B_raw
    │   ├── Sample_B_raw_false_negatives.tsv
    │   ├── Sample_B_raw_false_positives.tsv
    │   ├── Sample_B_raw_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_B.raw.bcf -> ../04_bcftools/Sample_B.raw.bcf
    ├── Sample_B.raw.vcf
    ├── Sample_B_stringent
    │   ├── Sample_B_stringent_false_negatives.tsv
    │   ├── Sample_B_stringent_false_positives.tsv
    │   ├── Sample_B_stringent_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_B.stringent.bcf -> ../05_filtering/Sample_B.stringent.bcf
    ├── Sample_B.stringent.vcf
    ├── Sample_C_gentle
    │   ├── Sample_C_gentle_false_negatives.tsv
    │   ├── Sample_C_gentle_false_positives.tsv
    │   ├── Sample_C_gentle_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_C.gentle.bcf -> ../05_filtering/Sample_C.gentle.bcf
    ├── Sample_C.gentle.vcf
    ├── Sample_C_raw
    │   ├── Sample_C_raw_false_negatives.tsv
    │   ├── Sample_C_raw_false_positives.tsv
    │   ├── Sample_C_raw_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_C.raw.bcf -> ../04_bcftools/Sample_C.raw.bcf
    ├── Sample_C.raw.vcf
    ├── Sample_C_stringent
    │   ├── Sample_C_stringent_false_negatives.tsv
    │   ├── Sample_C_stringent_false_positives.tsv
    │   ├── Sample_C_stringent_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_C.stringent.bcf -> ../05_filtering/Sample_C.stringent.bcf
    ├── Sample_C.stringent.vcf
    ├── Sample_D_gentle
    │   ├── Sample_D_gentle_false_negatives.tsv
    │   ├── Sample_D_gentle_false_positives.tsv
    │   ├── Sample_D_gentle_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_D.gentle.bcf -> ../05_filtering/Sample_D.gentle.bcf
    ├── Sample_D.gentle.vcf
    ├── Sample_D_raw
    │   ├── Sample_D_raw_false_negatives.tsv
    │   ├── Sample_D_raw_false_positives.tsv
    │   ├── Sample_D_raw_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_D.raw.bcf -> ../04_bcftools/Sample_D.raw.bcf
    ├── Sample_D.raw.vcf
    ├── Sample_D_stringent
    │   ├── Sample_D_stringent_false_negatives.tsv
    │   ├── Sample_D_stringent_false_positives.tsv
    │   ├── Sample_D_stringent_genotype_confusion.tsv
    │   └── summary_all_runs.tsv
    ├── Sample_D.stringent.bcf -> ../05_filtering/Sample_D.stringent.bcf
    ├── Sample_D.stringent.vcf
    ├── test2_data.gentle.vcf.gz -> ../05_filtering/test2_data.gentle.vcf.gz
    ├── test2_data.raw.corrected.vcf.gz -> ../05_filtering/test2_data.raw.corrected.vcf.gz
    ├── test2_data.raw.corrected.vcf.gz.tbi
    ├── test2_data.raw.vcf.gz -> ../05_filtering/test2_data.raw.vcf.gz
    ├── test2_data.stringent.vcf.gz -> ../05_filtering/test2_data.stringent.vcf.gz
    └── truth_snps.vcf -> /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf


```

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?


The four samples differed in both sequencing read count and read quality, which affected the accuracy of SNP calling. Samples A, C, and D each began with 1,609,300 reads, while Sample B contained only 321,860 reads. This resulted in lower sequencing coverage for Sample B compared to Sample A. Low coverage increases the likelihood of false negatives because there may be insufficient reads supporting an alternate allele for the variant caller to identify a true SNP. Although Samples A, C, and D had the same initial read count, their sequencing quality differed. Sample C contained adapter and poly-G contamination, which required trimming and reduced its effective coverage. Sample D contained low-quality base calls, increasing the chance that sequencing errors could be mistaken for genuine SNPs. Despite having relatively high coverage, Sample D produced 15 false-positive SNP calls, compared to zero in Sample A. These results demonstrate that read count determines the amount of evidence available for identifying variants, while read quality influences the reliability of that evidence.


> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.


Filtering can improve SNP-calling accuracy by removing low-confidence variants, but it can also eliminate real SNPs and increase the number of false negatives. The effectiveness of filtering varied between samples depending on their original sequencing quality issues. Sample A contained no false positives before filtering, so applying additional filters only increased the number of false negatives from 125 in the raw calls to 136 with gentle filtering and 228 with stringent filtering. Sample B had low sequencing coverage, making stringent filtering less effective. Gentle filtering eliminated all 23 false positives while increasing false negatives only slightly, from 578 to 581. Stringent filtering also eliminated all false positives but increased false negatives to 653, reducing the number of true positives to 4,347. Sample C contained adapter and poly-G contamination, and gentle filtering eliminated its two false positives while increasing false negatives from 129 to 135. Sample D contained low-quality sequencing reads, and gentle filtering reduced false positives from 15 to 1 while increasing false negatives from 141 to 149. Gentle filtering produced the highest F1 scores for Samples B and D, while the raw calls produced the highest F1 scores for Samples A and C. These results demonstrate that filtering is beneficial when removing unreliable SNP calls is more important than retaining every genuine variant. However, filtering can be bad when thresholds are too restrictive for the available sequencing data, particularly in samples with low coverage. The appropriate level of filtering depends on whether minimizing false positives or minimizing false negatives is more important for the analysis.




> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

### False Negative 1: Sample B

Sample: B (low coverage)  
Chromosome: NC_001133.9  
Position: 8027  
Reference allele: A  
Alternate allele: G  
True genotype: 0/1 (heterozygous)  
Variant calling result: No SNP called

Explanation:

This false negative occurred at position 8027 on chromosome NC_001133.9 in Sample B. Although the truth set identifies this position as a heterozygous A/G SNP, the variant caller failed to identify the variant. Examination of the aligned reads revealed that only three reads covered this position, all of which supported the reference allele A. No reads supported the alternate allele G. This suggests that low sequencing coverage resulted in allelic dropout, leaving the variant caller without evidence of the alternate allele. Consequently, the true SNP was not identified.

IGV screenshot:
<img width="1536" height="710" alt="Sample_B_FN_8027" src="https://github.com/user-attachments/assets/8483d8b5-bdef-4c63-8e6e-33fe3b88533e" />

Figure 1. IGV visualization of Sample B at NC_001133.9:8027. Three aligned reads support the reference allele A, while no reads support the alternate allele G.

### False Negative 2: Sample B

Sample: B (low coverage)  
Chromosome: NC_001133.9  
Position: 56113  
Reference allele: C  
Alternate allele: G  
True genotype: 0/1 (heterozygous)  
Variant calling result: No SNP called

Explanation:

This false negative occurred at position 56113 on chromosome NC_001133.9 in Sample B. Although the truth set identifies this position as a heterozygous C/G SNP, the variant caller failed to identify the variant. Examination of the aligned reads revealed that only two reads covered this position, both of which supported the reference allele C. No reads supported the alternate allele G. This suggests that low sequencing coverage resulted in allelic dropout, leaving the variant caller without evidence of the alternate allele. Consequently, the true SNP was not identified.

IGV screenshot:
<img width="1536" height="710" alt="Sample_B_FN_56113" src="https://github.com/user-attachments/assets/be846817-c97a-4f1b-a60e-76a27e386740" />


Figure 2. IGV visualization of Sample B at NC_001133.9:56113. Two aligned reads support the reference allele C, while no reads support the alternate allele G.

### False Positive 1: Sample B

Sample: B (low coverage)  
Chromosome: NC_001136.10  
Position: 1072495  
Reference allele: A  
Incorrectly called alternate allele: T  
Called genotype: 0/1 (A/T)  
Variant calling result: False positive

Explanation:

This false positive occurred at position 1072495 on chromosome NC_001136.10 in Sample B. The variant caller incorrectly identified an A/T SNP and assigned a heterozygous genotype (0/1). Examination of the aligned reads revealed that only one read covered this position, supporting the alternate allele T. The SNP was assigned a low quality score of 4.2. Because the variant was supported by only a single read, there was insufficient evidence to confidently distinguish a true SNP from a sequencing error. This demonstrates how extremely low sequencing coverage can contribute to false-positive SNP calls.

IGV screenshot:

<img width="1536" height="710" alt="Sample_B_FP_1072495" src="https://github.com/user-attachments/assets/967c5471-98a9-423b-9114-ba1a98017156" />


Figure 3. IGV visualization of Sample B at NC_001136.10:1072495. Only one aligned read covers the position, supporting the alternate allele T rather than the reference allele A.

### False Positive 2: Sample B

Sample: B (low coverage)  
Chromosome: NC_001136.10  
Position: 1471213  
Reference allele: C  
Incorrectly called alternate allele: G  
Called genotype: 0/1 (C/G)  
Variant calling result: False positive

Explanation:

This false positive occurred at position 1471213 on chromosome NC_001136.10 in Sample B. The variant caller incorrectly identified a C/G SNP and assigned a heterozygous genotype (0/1). Examination of the aligned reads revealed that only one read covered this position, supporting the alternate allele G. The SNP was assigned a low quality score of 4.1. Because the variant was supported by only a single read, there was insufficient evidence to confidently distinguish a true SNP from a sequencing error. This demonstrates how extremely low sequencing coverage can contribute to false-positive SNP calls.

IGV screenshot:

<img width="1536" height="710" alt="Sample_B_FP_1471213" src="https://github.com/user-attachments/assets/e6111cb6-6a4d-4e92-8c9e-1d07e2456880" />


Figure 4. IGV visualization of Sample B at NC_001136.10:1471213. Only one aligned read covers the position, supporting the alternate allele G rather than the reference allele C.


## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: ChatGPT Pro

Date generated: 9/14/2026

Exact prompt: "Write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF"

Minimum one paragraph each.

> Three things it got right.

The AI-generated pipeline correctly included several steps in the SNP-calling process. First, it used fastp to trim and quality-filter paired-end sequencing reads before alignment, which helps remove unreliable sequencing data. Second, it used BWA to align the trimmed reads to the reference genome and samtools to sort and index the resulting BAM files. Third, it used bcftools to identify variants and applied additional filtering to remove low-confidence SNP calls. Overall, the AI followed the general order of the SNP-calling pipeline we learned in class.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

Before using the AI-generated pipeline I would want to better understand how it selected the filtering thresholds, particularly the minimum read depth of 10. I would also want to learn more about joint variant calling and how it operates differently from calling variants separately for each sample. Finally, I would want a better understanding of the minor allele frequency threshold of 0.05 and how applying this filter affects the identification of rare SNPs.


> How specifically would you assess the results of this pipeline for accuracy?

I would assess the accuracy of the AI-generated pipeline by comparing its SNP calls against a known set, like we did in this assignment. I would identify the number of true positives, false positives, and false negatives, then use these values to calculate precision, recall, and F1 scores. I would also compare the results before and after filtering to determine whether the filters improved accuracy or removed real SNPs. Finally, I would use IGV to examine individual false-positive and false-negative calls to better understand why the pipeline produced incorrect results.

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

The labs gave me an understanding of each step of the SNP-calling pipeline rather than just running the commands without knowing. Working with FastQC, fastp, BWA, samtools, and bcftools helped me understand how read quality, alignment, variant calling, and filtering affect the final results. Additionally, I learned that stricter filtering does not always produce more accurate results. This assignment illustrated how filtering thresholds can remove genuine SNPs, especially when sequencing coverage is low. Having this knowledge allowed me to recognize potential problems with the filtering parameters selected by the AI-generated pipeline.

> What is the value of learning about a computational genomics task before using AI for it — or is there none?

I think learning about a computational genomics task before using AI is important because the code generated by AI is not always right for the data being analyzed. Having an understanding of the methods allows me to recognize potential problems, make decisions about the parameters being used, and determine whether the results are reliable. AI can be useful for writing code and helping organize a pipeline, but I still need to understand what the commands are doing and how they affect the results. AI also may not always take the most direct approach to a task, so understanding what it gives you and being able to redirect it to a different method can save time and streamline the data analysis process.&#x20;

