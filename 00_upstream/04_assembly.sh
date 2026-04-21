#!/bin/sh
#$ -S /bin/sh
#$ -cwd
#$ -pe smp 4
#$ -l s_vmem=30G
#$ -l mem_req=30G
#$ -l h_rss=30G
#$ -o ./log/
#$ -e ./log/
#$ -r no

start_time=`date +%s`

# STEP 1: Assemble interleaved FASTA reads with IDBA-UD
# Parameters: k-mer range 20–120, step 10; suited for mixed bacterial/archaeal composition
step1(){
/tools/idba/bin/idba_ud --num_threads 4 --mink 20 --maxk 120 --step 10 \
	-r "$assembledir"/"$fname".hiseq.final.fasta \
	-o "$assembledir"/"$fname".hiseq.final.fasta.idba.contig
}

echo "ID=" "$SGE_TASK_ID"
fname=`tail -n +"$SGE_TASK_ID" "$1"|head -n1`
assembledir=...

time step1

end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
