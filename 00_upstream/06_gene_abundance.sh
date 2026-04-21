#!/bin/sh
#$ -S /bin/sh
#$ -V
#$ -cwd
#$ -pe smp 4
#$ -l s_vmem=20G
#$ -l mem_req=20G
#$ -l h_rss=20G
#$ -o ./log/
#$ -e ./log/
#$ -r no

start_time=`date +%s`

# STEP 1: Build Bowtie2 index for gene scaffold
step1(){
echo "Prepare FASTA index"
/tools/bowtie2-2.2.9/bowtie2-build \
	-f "$scaffold" "$scaffold_bt2"
}

# STEP 2: Align QC-filtered reads to gene scaffold (Bowtie2, v2.2.9)
step2(){
/tools/bowtie2-2.2.9/bowtie2 --no-hd --no-sq --fast-local \
	-x "$scaffold_bt2" \
	-1 "$qcdir"/"$fname"_R1.pairend.fastq.gz \
	-2 "$qcdir"/"$fname"_R2.pairend.fastq.gz \
	-S "$datadir"/"$fname".bowtie2.sam
}

# STEP 3: Estimate gene abundance from alignment overlap with ORF coordinates
step3(){
python "$script_dir"/utils/gene_abundance.py \
    "$datadir"/"$fname".bowtie2.sam \
    "$datadir"/"$fname".gff
}

# STEP 4: Map gene abundance to KEGG orthologs (KOs) using filtered DIAMOND annotations
step4(){
python "$script_dir"/utils/join_abundance_annotation.py \
	"$keggdir"/"$fname".diamond.aln.id40.sc70.cov80.parsed \
	"$datadir"/"$fname".bowtie2.sam.gene_abundance \
	/data2/db/KEGG/20230331/genes/ko/ko_genes.list
}


echo "ID=" "$SGE_TASK_ID"
fname=`tail -n +"$SGE_TASK_ID" "$1"|head -n1`
project_dir=/data2/shared/felix/test_pipeline/
read_dir="$project_dir"/processed/"$i"/QC
scaffold=...
scaffold_bt2=...
datadir=/data2/project/gut_cancer/runs/processed/"$i"/gene/MetaGeneMark
keggdir=/data2/project/gut_cancer/runs/processed/"$i"/gene/KEGG

time step1
time step2
time step3
time step4

end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
