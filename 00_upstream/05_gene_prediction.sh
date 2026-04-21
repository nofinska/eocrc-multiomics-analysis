#!/bin/sh
#$ -S /bin/sh
#$ -cwd
#$ -l s_vmem=10G
#$ -l mem_req=10G
#$ -l h_rss=10G
#$ -t 1-72
#$ -o ./log/
#$ -e ./log/
#$ -r no

start_time=`date +%s`

# STEP 1: Call open reading frames (ORFs) from assembled scaffolds (MetaGeneMark v1)
# Genetic code 11 (Archaeal) used; outputs GFF coordinates and protein/nucleotide sequences
step1(){
echo "gene prediction"
/tools/MetaGeneMark/mgm/gmhmmp -a -d -g 11 -f G \
	-m /tools/MetaGeneMark/mgm/MetaGeneMark_v1.mod \
	-o "$genedir"/"$f_name".gff \
	-A "$genedir"/"$f_name".metagenemark.prot.fa \
	-D "$genedir"/"$f_name".metagenemark.nucleotide.fa \
	"$assemblydir"/scaffold.fa
}


# STEP 2: Filter ORFs by minimum length (≥50 aa, ≥150 bp)
step2(){
echo "Gene_Length_Filtering(50 amino acids,150 bp)"
seqkit seq -m 50 -j 4 -o "$genedir"/"$i".metagenemark.prot50.fa \
	"$genedir"/"$i".metagenemark.prot.fa
seqkit seq -m 150 -j 4 -o "$genedir"/"$i".metagenemark.nucleotide150.fa \
	"$genedir"/"$i".metagenemark.nucleotide.fa
}

echo "ID=" "$SGE_TASK_ID"
i=`tail -n+"$SGE_TASK_ID" "$1"|head -n1`
datadir=/data2/project/gut_cancer/runs/processed/"$i"
assemblydir="$datadir"/assemble/idba_ud
genedir="$datadir"/gene/MetaGeneMark

mkdir -p "$genedir"

time step1 "$i"
time step2

end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
