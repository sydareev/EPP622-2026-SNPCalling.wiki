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


```
## I symbolically linked the sorted BAM files and their indexes from the alignment step into the 04_bcftools directory.

ln -s ../03_bwamem2/*.sorted.bam .
ln -s ../03_bwamem2/*.sorted.bam.bai .

## I symbolically linked the reference genome and its FASTA index into the 04_bcftools directory.

ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa .
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa.fai .

## I used bcftools mpileup separately for each sample to generate pileup BCF files.

for bam in *.sorted.bam
do
    SAMPLE="${bam%.sorted.bam}"

    bcftools mpileup \
        -f sacCer3.fa \
        -a AD,ADF,ADR,DP,SP \
        -q 5 \
        -d 250 \
        -Ou \
        -o ${SAMPLE}.pileup.bcf \
        $bam
done

## I called variants independently for each sample using bcftools call.

for bcf in *.pileup.bcf
do
    SAMPLE="${bcf%.pileup.bcf}"

    bcftools call \
        -m \
        -v \
        -Ob \
        -o ${SAMPLE}.raw.bcf \
        $bcf
done

## I generated a bcftools stats report for the raw variant calls from each sample.

for bcf in *.raw.bcf
do
    SAMPLE="${bcf%.raw.bcf}"
    bcftools stats $bcf > ${SAMPLE}.raw.stats.txt
done
```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/04_bcftools/Sample_A.raw.stats.txt
/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/04_bcftools/Sample_B.raw.stats.txt
/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/04_bcftools/Sample_C.raw.stats.txt
/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/04_bcftools/Sample_D.raw.stats.txt`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
for bcf in *.raw.bcf
do
    SAMPLE="${bcf%.raw.bcf}"
    bcftools filter -e 'QUAL<20 || INFO/DP<5' -Ob -o ${SAMPLE}.gentle.bcf $bcf
done

for bcf in *.raw.bcf
do
    SAMPLE="${bcf%.raw.bcf}"
    bcftools filter -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' -Ob -o ${SAMPLE}.stringent.bcf $bcf
done
```

```bash
for bcf in *.gentle.bcf
do
    SAMPLE="${bcf%.gentle.bcf}"
    bcftools stats $bcf > ${SAMPLE}.gentle.stats.txt
done

for bcf in *.stringent.bcf
do
    SAMPLE="${bcf%.stringent.bcf}"
    bcftools stats $bcf > ${SAMPLE}.stringent.stats.txt
done
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_A.gentle.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_B.gentle.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_C.gentle.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_D.gentle.stats.txt`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_A.stringent.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_B.stringent.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_C.stringent.stats.txt, /lustre/isaac24/proj/UTK0505/sydareev/analyses/test2/05_filtering/Sample_D.stringent.stats.txt`

| **VCF**   | **Sample A** | **Sample B** | **Sample C** | **Sample D** |
| --------- | ------------ | ------------ | ------------ | ------------ |
| raw       | 4,853        | 3,944        | 4,840        | 4,757        |
| gentle    | 4,825        | 1,510        | 4,782        | 4,503        |
| stringent | 4,724        | 54           | 4,552        | 4,223        |

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

Example of how to run evaluate_snps_v4.py:

```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls <yourvcffile> \
    --all-samples --tag strict --outdir outdir
```

```
code
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | \- | \- | \- | \- | \- | \- |
| A | gentle | \- | \- | \- | \- | \- | \- |
| A | strict | \- | \- | \- | \- | \- | \- |
| B | raw | \- | \- | \- | \- | \- | \- |
| B | gentle | \- | \- | \- | \- | \- | \- |
| B | strict | \- | \- | \- | \- | \- | \- |
| C | raw | \- | \- | \- | \- | \- | \- |
| C | gentle | \- | \- | \- | \- | \- | \- |
| C | strict | \- | \- | \- | \- | \- | \- |
| D | raw | \- | \- | \- | \- | \- | \- |
| D | gentle | \- | \- | \- | \- | \- | \- |
| D | strict | \- | \- | \- | \- | \- | \- |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: ChatGPT Pro

Date generated: 9/14/2026

Exact prompt: "Write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF"

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?