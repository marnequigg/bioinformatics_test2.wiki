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

<img height="300" alt="image" src="https://github.com/user-attachments/assets/a1971654-39a4-4a81-9caf-eaf39e4bc08f" />

## Steps 3 and 4: Alignment and SNP Calling
I decided to challenge myself and write one script that combines alignment and SNP calling. 