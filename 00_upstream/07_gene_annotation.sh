#!/bin/sh
#$ -S /bin/sh
#$ -cwd
#$ -l s_vmem=15G
#$ -l mem_req=15G
#$ -l h_rss=15G
#$ -t 1-72
#$ -o ./log/
#$ -e ./log/
#$ -r no

start_time=`date +%s`

# STEP 1: Annotate predicted proteins against KEGG prokaryote database (DIAMOND blastp)
step1(){
echo "gene_annotation"
/tools/diamond blastp -q "$datadir"/"$f_name".metagenemark.prot50.fa \
	-p 1 -d /data/db/genomes/diamond_0.9.10/KEGG_20170518/prokaryotes.diamond.pep.dmnd \
	-o "$keggdir"/"$f_name".diamond.aln
}

# STEP 2: Filter alignments by identity (≥40%), bit-score (≥70), and coverage (≥80%)
# Then resolve multi-hit genes to top-hit only (broken ties by bit-score, then identity)
step2(){
echo "Gene Filtering"
python "$script_dir"/utils/filter_dmnd.py \
    "$keggdir"/"$f_name".diamond.aln \
    "$datadir"/"$f_name".metagenemark.prot50.fa \
    "$keggdir"/"$f_name".diamond.aln.id40.sc70.cov80

echo "Filtering Tophit"
python "$script_dir"/utils/filter_tophit.py \
    "$keggdir"/"$f_name".diamond.aln.id40.sc70.cov80 \
    "$keggdir"/"$f_name".diamond.aln.id40.sc70.cov80.parsed
}


echo "ID=" "$SGE_TASK_ID"
i=`tail -n +"$SGE_TASK_ID" "$1"|head -n1`

datadir=/data2/project/gut_cancer/runs/processed/"$i"/gene/MetaGeneMark
keggdir=/data2/project/gut_cancer/runs/processed/"$i"/gene/KEGG

mkdir -p "$keggdir"

time step1 "$i"
time step2

end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
