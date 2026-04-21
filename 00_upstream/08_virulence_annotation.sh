#!/bin/sh
#$ -S /bin/sh
#$ -V
#$ -cwd
#$ -pe smp 4
#$ -o ./log/
#$ -e ./log/
#$ -r no

start_time=`date +%s`

# STEP 1: Align QC reads to IGC (Integrated Gene Catalog) reference using BWA-MEM2
step1(){
    echo "align_IGC"
    bwa-mem2 mem -a -t 4 "$igc_fasta" \
        "$read_dir"/"$i"_R1.pairend.fastq.gz \
        "$read_dir"/"$i"_R2.pairend.fastq.gz |\
        samtools sort -O bam -@ 4 -m 5G > "$align_dir"/IGC_aligned.bam
}

# STEP 2: Estimate gene abundance from alignment (length ≥80 bp, ≥95% identity, ≥80% coverage)
# Proportional assignment for multi-mapping reads; output relative abundance
step2(){
    echo "estimate_gene_abundance"
    msamtools filter -S -bu -l 80 -p 95 -z 80 --besthit "$align_dir"/IGC_aligned.bam |\
        msamtools profile --multi=proportional --label="$ID" --unit=rel -o "$align_dir"/"$i".profile.txt.gz -
}

# STEP 3: Extract CRC-associated virulence genes (Wirbel et al 2018)
step3(){
    zgrep -F -f "$vir_list" "$gene_profile" > "$vir_profile"
}


echo "ID=" "$SGE_TASK_ID"
i=`tail -n +"$SGE_TASK_ID" "$1"|head -n1`
igc_fasta=/data2/shared/felix/db/IGC_2014/IGC.fa
read_dir=/data2/project/gut_cancer/runs/processed/"$i"/QC
align_dir=/data2/project/gut_cancer/runs/processed/"$i"/bwa2
gene_profile="$align_dir"/"$i".profile.txt.gz
vir_profile="$align_dir"/"$i".wirbel_virulence.txt
vir_list=/data2/shared/felix/gut_cancer_reads_processing/wirbel_virulence_igc_id.txt


end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
