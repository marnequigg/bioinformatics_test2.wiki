# Bioinformatics Test 2: A Journey in SNP Calling!
This wiki details the steps and results from bioinformatics exam 2.

Your Name: Marne Quigg

Server: Flora (no one was on there)

Repository: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2`

## Prep for Analysis

```
#create a screen with a log
screen -S exam2 -L -Logfile ./00.scripts_and_logs/exam2.log
#activate conda
conda activate snp_calling

#pull the data
cp -r /lustre/isaac24/proj/UTK0505/test2/ref ./
#renamed to 00.reference
cp -r /lustre/isaac24/proj/UTK0505/test2/reads ./
#renamed to 00.raw_reads
cp -r /lustre/isaac24/proj/UTK0505/test2/check ./
```

## Step 1) Quality Control
FastQC output: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/01.fastqc`

MultiQC output: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/02.multiqc`

### Run FastQC
```
for file in ./00.raw_reads/*.fastq.gz
do 
    fastqc -t 4 $file -o /lustre/isaac24/proj/UTK0505/mquigg/exam_2/01.fastqc/
done
```

### Run MultiQC

Path to HTML: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/02.multiqc/multiqc_report.html`
```
multiqc ./01.fastqc/

#organize files
mv ./multiqc_data ./02.multiqc
mv multiqc_report.html ./02.multiqc/
```
### Results
| Sample | R1/R2 | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- | --- |
| A | R1 | 804650 | 120697500 | beautiful, amazing, gorgeous |
| A | R2 | 804650 | 120697500 | beautiful, amazing, gorgeous |
| B | R1 | 160930 | 24139500 | fewer reads |
| B | R2 | 160930 | 24139500 | fewer reads |
| C | R1 | 804650 | 120697500 | illumina adapters, polyg tail |
| C | R2 | 804650 | 120697500 | illumina adapters, polyg tail |
| D | R1 | 804650 | 120697500 | Low phred scores |
| D | R2 | 804650 | 120697500 | Low phred scores |

<img height="300" alt="image" src="https://github.com/user-attachments/assets/9f7dcef8-4a70-4de4-9576-962492cf1cf6" />
<img height="300" alt="image" src="https://github.com/user-attachments/assets/b092f95c-8f7c-4c7e-887e-bed018946b11" />

## Step 2) Read Trimming and Filtering
Fastp output: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/03.fastp`

Multiqc output: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/04.multiqc`

### Run Fastp
```
#run fastp
for R1 in /lustre/isaac24/proj/UTK0505/mquigg/exam_2/00.raw_reads/*R1.fastq.gz
do 
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename

    echo "now running sample $R1..."

    fastp --in1 ${basename}_R1.fastq.gz \
        --out1 ${basename}_R1.trimmed.fastq.gz \
        --in2 ${basename}_R2.fastq.gz \
        --out2 ${basename}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html \
        --trim_poly_g
       
    echo "sample $R1 is done!"
done

#move the files
mv ./00.raw_reads/*trimmed* ./03.fastp/
mv ./00.raw_reads/*fastp* ./03.fastp/
```

### Run Multiqc
Path to HTML: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/04.multiqc/multiqc_report.html`
```
multiqc ./03.fastp/
mv ./multiqc_data ./04.multiqc
mv multiqc_report.html ./04.multiqc/
```

### Results
| Sample | R1/R2 | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- | --- |
| A | R1 | 804650 | 120685966 | beautiful |
| A | R2 | 804650 | 120685945 | beautiful |
| B | R1 | 160930 | 24138101 | few reads |
| B | R2 | 160930 | 24138092 | few reads |
| C | R1 | 788629 | 99262858 | adapters successfully trimmed |
| C | R2 | 788629 | 99240549 | adapters successfully trimmed |
| D | R1 | 804650 | 120667096 | low quality |
| D | R2 | 804650 | 120667024 | also low quality |

| Sample | Reads before* | Reads after* | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 1.6 | 1.6 | 150 | 150 |
| B | 0.4 | 0.3 | 150 | 150 |
| C | 1.6 | 1.6 | 150 | 150 |
| D | 1.6 | 1.6 | 150 | 150 |

*in millions

<img height="300" alt="image" src="https://github.com/user-attachments/assets/a1971654-39a4-4a81-9caf-eaf39e4bc08f" />

## Steps 3 and 4: Alignment and SNP Calling
I decided to challenge myself and write one script that combines alignment and SNP calling.

It took a lot of troubleshooting. I had an extra `\`... my bad.

```
#!/bin/bash

for R1 in /lustre/isaac24/proj/UTK0505/mquigg/exam_2/03.fastp/*_R1.trimmed.fastq.gz
do
    # Get R2 name by switching R1 with R2, retaining the full path
    R2="${R1/_R1/_R2}"

    # Find the short sample name - no path
    # first, extract the filename from a full file path.
    # The ## tells Bash to find the longest possible match from
    # the beginning of the string and delete it.
    # The */ matches any text ending with a forward slash.
    SAMPLE="${R1##*/}"
    # second, remove _R1.trimmed.fastq.gz from the file name
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    echo "$R1"
    echo "$R2"
    echo "$SAMPLE"

    #run BWA-MEM2
    echo "Starting pipeline! Yeehaw!"
    echo "starting alignment on $SAMPLE"
    bwa-mem2 mem \
        /lustre/isaac24/proj/UTK0505/mquigg/exam_2/00.reference/sacCer3.fa \
        -t 20 \
        $R1 \
        $R2 \
      | samtools sort \
        -@ 20 \
        -o /lustre/isaac24/proj/UTK0505/mquigg/exam_2/05.bwamem/$SAMPLE.sorted.bam \
        -
    
    #index the bams
    echo "indexing $SAMPLE"
    samtools index "/lustre/isaac24/proj/UTK0505/mquigg/exam_2/05.bwamem/$SAMPLE.sorted.bam"
done 

#create the bam list
ls /lustre/isaac24/proj/UTK0505/mquigg/exam_2/05.bwamem/*bam > /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/bam_list.txt

#run the SNP calling
    #call SNPs
    echo "calling SNPs on $BAM"
    bcftools mpileup \
        -Ou \
        -q 5 \
        -b /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/bam_list.txt \
        -f /lustre/isaac24/proj/UTK0505/mquigg/exam_2/00.reference/sacCer3.fa \
        -a AD,ADF,ADR,DP,SP | 
    bcftools call \
        -m \
        -v \
        -Oz \
        -o /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/exam2_v2.vcf.gz
    echo "All done!"
```

### Results
Check to make sure everything worked!
```
bcftools stats /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/exam2_v2.vcf.gz > exam2_v2_vcf_stats.txt

cd ../05.bwamem/
for file in /lustre/isaac24/proj/UTK0505/mquigg/exam_2/05.bwamem/*.bam
do 
    fastqc -t 20 $file -o ./
done
multiqc .
```

MultiQC report: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/05.bwamem/multiqc_report_1.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100 | 100 | 20x |
| B | 100 | 100 | 4x |
| C | 100 | 100 | 16.4x |
| D | 100 | 100 | 19.1 |

BCFtools Stats report: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/exam2_v2_vcf_stats.txt`

## Step 5: Variant Filtering

We only have biallelic SNPs, no indels, so we only need to filter for quality.

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.
```
bcftools filter -e 'QUAL<20 | INFO/DP<5' -o gentle_filtering.vcf.gz exam2_v2.vcf.gz
bcftools stats gentle_filtering.vcf.gz | grep "^SN" > gentle_filtering_stats.txt
```

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40
```
bcftools filter -e 'QUAL<30 | INFO/DP<10 | MQ<40' -o stringent_filtering.vcf.gz exam2_v2.vcf.gz
bcftools stats stringent_filtering.vcf.gz | grep "^SN" > stringent_filtering_stats.txt
```

### Results
Gentle: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/gentle_filtering_stats.txt`
Stringent: `/lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/stringent_filtering_stats.txt`

| VCF | number of SNPs |
| --- | --- |
| raw | 4920 |
| gentle | 4869 |
| stringent | 4774 |

## Step 6: Evaluate!
Meg provided a script `evaluate_snps_v4.py` that will evaluate the precision, recall, and F1 of the SNPs.

```
python3 /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/evaluate_snps_v4.py \
    --truth /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/exam2_v2.vcf.gz \
    --all-samples --tag strict --outdir /lustre/isaac24/proj/UTK0505/mquigg/exam_2/07.evaluate/01.raw

python3 /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/evaluate_snps_v4.py \
    --truth /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/gentle_filtering.vcf.gz \
    --all-samples --tag strict --outdir /lustre/isaac24/proj/UTK0505/mquigg/exam_2/07.evaluate/02.gentle

python3 /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/evaluate_snps_v4.py \
    --truth /lustre/isaac24/proj/UTK0505/mquigg/exam_2/check/truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/mquigg/exam_2/06.bcftools/stringent_filtering.vcf.gz \
    --all-samples --tag strict --outdir /lustre/isaac24/proj/UTK0505/mquigg/exam_2/07.evaluate/03.stringent
```

Subset the results to make it easier to input below: `awk '{print $1, $7, $8, $9, $10, $11, $12}' summary_all_runs.tsv`

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

## Assignment Analysis Questions!

**How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?**

Sample B has an alarmingly low number of reads compared to the other samples. Sample C has abysmally low quality scores. It is necessary to have both a lot of reads and good quality scores to ensure accurate SNP calls. High depth allows for redundancy in SNP calls. If there is an incorrect base call by the sequencer, then you have other reads to fall back on. Read quality is also very important to ensure that each base pair is called correctly. Sequencers can incorrectly call bases, and filtering for read quality will prevent sequencing errors from impacting results.  

**What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when is it a bad idea? Think specifically about false positives vs false negatives.**

Filtering gives you more confidence that the SNPs are real and not artifacts of sequencing. Filtering is always a good idea, but the degree to which you filter is determined by the goals and subsequent analyses. Stricter filtering can lead to a higher rate of false negatives because you are removing more SNPs, but it also reduces the likelihood of false positives. More lenient filtering can result in fewer false negatives, but more false positives. As evidenced by this analysis, even the gentle filtering removes the majority of false positives, with only one remaining in Sample D. The stringent filtering results in more false negatives. Since we did not prune for linkage, I am not particularly worried about removing false negatives since many of the SNPs will be linked.

**Pick *two false negatives* and *two false positives*, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.**

_False Positives:_

NC_001137.3:91,920 - At this site, there is a G->C call for Sample D in the unfiltered and gentle filtered VCF files, but not for the stringent filtered VCF. The allele depths for Sample D is 9:4, which is unlikely to occur since this is a diploid and the expected allele ratio for a heterozygous locus is 50:50.

<img height="300" alt="image" src="https://github.com/user-attachments/assets/d028eeef-a5d4-4e79-83e5-7fb0ac5e9079" />

NC_001136.10:139,214 - At this site, there is a false positive T->A call for Sample B in the unfiltered file. Once again, the allele depths are not the correct ratio for a heterozygous diploid locus. The allele depth is 4:2. The quality is quite low, so this site was filtered out.

<img height="300" alt="image" src="https://github.com/user-attachments/assets/d8aab881-d490-4076-9fb2-0dc64ee5ede9" />


_False Negatives:_

NC_001133.9:211,821 - At this site, there is a false negative call for Sample B in the stringent filtering. Here the mapping quality (39) does not quite meet the threshold of 40, so it was filtered out. Also, there are only two reads here, which is concerning.

<img height="300" alt="image" src="https://github.com/user-attachments/assets/c13cfc3f-ea53-4835-a23c-b27fb1f2f3a9" />
	
NC_001148.4:18,551 - At this site, there is a false negative call for Sample B in the stringent filtering VCF. This site has a lower mapping quality (38) than the threshold, so it was filtered out. There are only two reads here as well.

<img height="300" alt="image" src="https://github.com/user-attachments/assets/ed3cde55-607f-4323-960b-b5d7c9411802" />


## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: Claude Sonnet 5

Date generated: 9/10/2026

Exact prompt: Write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF.

<details>
<summary>Pipeline</summary>

```bash
#!/usr/bin/env bash
#
# Haploid Fungal Genome SNP Calling Pipeline
# Paired-end short reads (Illumina) -> filtered VCF
#
# Pipeline: fastp -> bwa-mem -> samtools (sort/dedup) -> bcftools (call, ploidy=1) -> filter -> stats
#
# Requirements (install via conda/mamba):
#   fastp, bwa (or bwa-mem2), samtools (>=1.15), bcftools (>=1.15), tabix
#
# Usage:
#   ./haploid_snp_pipeline.sh -r ref.fasta -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -s sample_name -o output_dir -t 8
#
set -euo pipefail

# ---------------------------- Defaults ----------------------------
THREADS=8
OUTDIR="results"
SAMPLE=""
REF=""
R1=""
R2=""
PLOIDY=1                # haploid fungal genome
MIN_QUAL=30             # min VCF QUAL
MIN_DP=10               # min read depth per site
MAX_DP=200              # max depth (guards against repeat/collapsed regions)
MIN_MQ=30               # min mapping quality (RMS)

usage() {
  cat <<EOF
Usage: $0 -r <reference.fasta> -1 <R1.fastq.gz> -2 <R2.fastq.gz> -s <sample_name> [-o outdir] [-t threads]
  -r  Reference genome FASTA (will be indexed if needed)
  -1  Forward reads (FASTQ, gz ok)
  -2  Reverse reads (FASTQ, gz ok)
  -s  Sample name (used for @RG and output prefix)
  -o  Output directory (default: results)
  -t  Threads (default: 8)
EOF
  exit 1
}

while getopts "r:1:2:s:o:t:h" opt; do
  case $opt in
    r) REF="$OPTARG" ;;
    1) R1="$OPTARG" ;;
    2) R2="$OPTARG" ;;
    s) SAMPLE="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    h) usage ;;
    *) usage ;;
  esac
done

[[ -z "$REF" || -z "$R1" || -z "$R2" || -z "$SAMPLE" ]] && usage

mkdir -p "$OUTDIR"/{qc,bam,vcf,logs}
LOG="$OUTDIR/logs/${SAMPLE}.pipeline.log"
exec > >(tee -a "$LOG") 2>&1

echo "===== Pipeline started: $(date) ====="
echo "Sample: $SAMPLE | Ref: $REF | Threads: $THREADS | Ploidy: $PLOIDY"

# ---------------------------- 1. QC & Trimming ----------------------------
echo "### Step 1: Read QC/trimming with fastp"
TRIM_R1="$OUTDIR/qc/${SAMPLE}_R1.trim.fastq.gz"
TRIM_R2="$OUTDIR/qc/${SAMPLE}_R2.trim.fastq.gz"

fastp \
  -i "$R1" -I "$R2" \
  -o "$TRIM_R1" -O "$TRIM_R2" \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --length_required 50 \
  --thread "$THREADS" \
  --json "$OUTDIR/qc/${SAMPLE}_fastp.json" \
  --html "$OUTDIR/qc/${SAMPLE}_fastp.html"

# ---------------------------- 2. Reference indexing ----------------------------
echo "### Step 2: Indexing reference (if needed)"
if [[ ! -f "${REF}.bwt" ]]; then
  bwa index "$REF"
fi
if [[ ! -f "${REF}.fai" ]]; then
  samtools faidx "$REF"
fi
REF_DICT="${REF%.*}.dict"
if [[ ! -f "$REF_DICT" ]]; then
  samtools dict "$REF" -o "$REF_DICT"
fi

# ---------------------------- 3. Alignment ----------------------------
echo "### Step 3: Alignment with BWA-MEM"
RG="@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}_lib1"

bwa mem -t "$THREADS" -R "$RG" "$REF" "$TRIM_R1" "$TRIM_R2" \
  | samtools sort -@ "$THREADS" -o "$OUTDIR/bam/${SAMPLE}.sorted.bam" -
samtools index "$OUTDIR/bam/${SAMPLE}.sorted.bam"

# ---------------------------- 4. Mark duplicates ----------------------------
echo "### Step 4: Marking duplicates"
samtools markdup -@ "$THREADS" -r \
  "$OUTDIR/bam/${SAMPLE}.sorted.bam" \
  "$OUTDIR/bam/${SAMPLE}.dedup.bam"
samtools index "$OUTDIR/bam/${SAMPLE}.dedup.bam"

# ---------------------------- 5. Alignment QC ----------------------------
echo "### Step 5: Alignment stats"
samtools flagstat "$OUTDIR/bam/${SAMPLE}.dedup.bam" > "$OUTDIR/qc/${SAMPLE}.flagstat.txt"
samtools depth -a "$OUTDIR/bam/${SAMPLE}.dedup.bam" \
  | awk '{sum+=$3; n++} END {print "Mean depth: " sum/n}' \
  > "$OUTDIR/qc/${SAMPLE}.depth_summary.txt"

# ---------------------------- 6. Variant calling (haploid) ----------------------------
echo "### Step 6: Variant calling with bcftools (ploidy=$PLOIDY)"
BAM="$OUTDIR/bam/${SAMPLE}.dedup.bam"
RAW_VCF="$OUTDIR/vcf/${SAMPLE}.raw.vcf.gz"

bcftools mpileup -f "$REF" -a AD,DP,SP -Ou -q "$MIN_MQ" --threads "$THREADS" "$BAM" \
  | bcftools call --ploidy "$PLOIDY" -mv -Oz -o "$RAW_VCF" --threads "$THREADS"
tabix -p vcf "$RAW_VCF"

# ---------------------------- 7. Hard filtering ----------------------------
echo "### Step 7: Filtering VCF"
FILT_VCF="$OUTDIR/vcf/${SAMPLE}.filtered.vcf.gz"

bcftools filter \
  -e "QUAL<${MIN_QUAL} || INFO/DP<${MIN_DP} || INFO/DP>${MAX_DP} || INFO/MQ<${MIN_MQ}" \
  -s LOWQUAL \
  "$RAW_VCF" -Oz -o "$OUTDIR/vcf/${SAMPLE}.softfiltered.vcf.gz"
tabix -p vcf "$OUTDIR/vcf/${SAMPLE}.softfiltered.vcf.gz"

# Keep only PASS, biallelic SNPs (typical for clean haploid SNP set)
bcftools view -f PASS -m2 -M2 -v snps \
  "$OUTDIR/vcf/${SAMPLE}.softfiltered.vcf.gz" \
  -Oz -o "$FILT_VCF"
tabix -p vcf "$FILT_VCF"

# ---------------------------- 8. Summary stats ----------------------------
echo "### Step 8: Final VCF stats"
bcftools stats "$FILT_VCF" > "$OUTDIR/vcf/${SAMPLE}.filtered.stats.txt"

echo "===== Pipeline finished: $(date) ====="
echo "Final filtered SNP VCF: $FILT_VCF"
```
</details>

Minimum one paragraph each.

**Three things it got right.**

1) It used the same programs that I would have normally used with vary_cool. 2) It has the steps in the correct order. 3) It included all of the ploidy flags appropriate for something other than the standard diploid. 

**Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.**

1) I don’t understand why it needed to have so much extra coding at the very top in the initialization steps. All it needs are a few echo commands to make a log file, not all of that. 2) The quality filtering. Why did it choose a phred of 20 when 30 is the standard? 3) Why didn’t it filter for MAF or missingness? 

**How specifically would you assess the results of this pipeline for accuracy?**

I would compare the steps and filtering to other well-documented pipelines to ensure that it is doing what we want it to do. I would also run the other pipelines on the data and compare the results to the results of the AI-generated pipeline.

**What did the labs teach you that turned out to matter for evaluating the AI-generated code?**

I learned how to actually run loops (which I should have already learned) and realized that writing a script is actually a lot easier than I originally thought. I relied heavily on AI to write all of my pipeline scripts for my MS, and now I feel more comfortable doing that myself. I now feel more comfortable assessing the AI’s ability to write a whole pipeline, and I have learned that it adds unnecessary complexity in the script.

**What is the value of learning about a computational genomics task before using AI for it — or is there none?**

Arguably, the most important part of learning a computational genomics task before using AI is to ensure that the AI actually did what it was supposed to. In my experience, Claude is fairly accurate, although it will bury the actual commands in a sea of superfluous code. On the other hand, Copilot has given me some wacky pipelines that fail halfway through for no discernible reason, or the pipeline will have certain steps in the wrong order. Yes, having an AI write a pipeline script could save me several days of headache, so it can be worth it as long as I am very specific and rigorously check the code before running. It can also be very helpful at troubleshooting errors. Some of the pipelines I have been running will bury the errors in the multitudes of files it generates, so AI can help me decipher the errors and fix them. It is still important to understand WHY we need each step so if there are weird results, you can track down the causes.
