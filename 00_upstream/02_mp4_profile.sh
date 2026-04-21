#!/bin/sh
#$ -S /bin/sh
#$ -cwd
#$ -V
#$ -l s_vmem=10G
#$ -l mem_req=10G
#$ -l h_rss=10G
#$ -pe smp 8
#$ -o ./log/
#$ -e ./log/
#$ -r no

# Taxonomic profiling with MetaPhlAn4 (CHOCOPHLAN database, Oct 2023)
THREAD=8

start_time=`date +%s`


echo "ID=" "$SGE_TASK_ID"
i=`tail -n+"$SGE_TASK_ID" "$1"|head -n1`
indir=/data2/project/gut_cancer/runs/processed/"$i"/QC/
outdir=/data2/shared/felix/gut_cancer_reads_processing/processed/"$i"/mpa4
dbdir=/data2/shared/felix/db/mpa4_20231003
mkdir -p "$outdir"


metaphlan --index mpa_vOct22_CHOCOPhlAnSGB_202212 \
    --input_type fasta \
    --bowtie2db "$dbdir" \
    --samout "$outdir"/"$i".sam.bz2 \
    --bowtie2out "$outdir"/"$i".bowtie2.bz2 \
    --nproc "$THREAD" \
    -t rel_ab_w_read_stats \
    -o "$outdir"/"$i"_profile.txt \
    "$indir"/"$i".hiseq.final.fasta


end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
