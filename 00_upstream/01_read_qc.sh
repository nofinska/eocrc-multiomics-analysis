#!/bin/sh
#$ -S /bin/sh
#$ -cwd
#$ -pe smp 4
#$ -l s_vmem=10G
#$ -l mem_req=10G
#$ -l h_rss=10G
#$ -o ./log/
#$ -e ./log/
#$ -r no


start_time=`date +%s`

# Bowtie2 indices (v2.2.9)
phix_bt2=/data/db/genomes/bowtie_2.2.9/phix174/phiX174.fasta.index
human_bt2=...


# STEP 1: Filter out reads containing ambiguous bases (N)
step1(){
echo "N filtering"
seqkit grep -j 4 -vsip N \
	-o "$datadir"/"$i"_R1.N.filter.fastq.gz \
	"$datadir"/"$i"_R1.fastq.gz
seqkit grep -j 4 -vsip N \
	-o "$datadir"/"$i"_R2.N.filter.fastq.gz \
	"$datadir"/"$i"_R2.fastq.gz
}

# STEP 2: Remove reads matching phiX spike-in control using Bowtie2
step2(){
echo "PhiX_filter_out"
bowtie2 --no-hd --no-sq --fast-local \
    -x "$phix_bt2" -U "$datadir"/"$i"_R1.N.filter.fastq.gz \
    -S "$datadir"/"$i"_R1.phix.sam \
    --un "$datadir"/"$i"_R1.phixelim.fastq
bowtie2 --no-hd --no-sq --fast-local \
    -x "$phix_bt2" -U "$read_dir"/"$i"_R2.N.filter.fastq.gz \
    -S "$datadir"/"$i"_R2.phix.sam \
    --un "$datadir"/"$i"_R2.phixelim.fastq
}

# STEP 3: Trim adapters and low-quality bases at 3' ends
step3(){
echo "cutadapt_for_Adapter_and_3'_end_low_quality_reads_trimming"
/bin/cutadapt -a CTGTCTCTTATACACATCTCCGAGCCCACGAGAC -O 33 \
	-o "$datadir"/"$i"_R1.trim.fastq -q 17 -f fastq \
    "$datadir"/"$i"_R1.phixelim.fastq
/bin/cutadapt -a CTGTCTCTTATACACATCTGACGCTGCCGACGA -O 32 \
	-o "$datadir"/"$i"_R2.trim.fastq -q 17 -f fastq \
    "$datadir"/"$i"_R2.phixelim.fastq
}


# STEP 4: Filter reads by length (≥50 bp) and average quality (≥Q25)
step4(){
echo "filtering_length_sequence"
python "$script_dir"/utils/filter_fastq.py "$datadir"/"$i"_R1.trim.fastq "$datadir"/"$i"_R1.qual.filter.fastq
python "$script_dir"/utils/filter_fastq.py "$datadir"/"$i"_R2.trim.fastq "$datadir"/"$i"_R2.qual.filter.fastq
}


# STEP 5: Remove human genome reads using Bowtie2
step5(){
echo "human_genome_elimination"
bowtie2 --no-hd --no-sq --fast-local \
    -x "$human_bt2" -U "$datadir"/"$i"_R1.qual.filter.fastq.gz \
    -S "$datadir"/"$i"_R1.human.sam \
    --un "$datadir"/"$i"_R1.humgenElim.fastq
bowtie2 --no-hd --no-sq --fast-local \
    -x "$human_bt2" -U "$datadir"/"$i"_R2.qual.filter.fastq.gz \
    -S "$datadir"/"$i"_R2.human.sam \
    --un "$datadir"/"$i"_R2.humgenElim.fastq
}

# STEP 6: Interleave paired reads for assembly (IDBA-UD)
# repair.sh (BBtools) fixes mate pair ordering; seqtk mergepe creates interleaved FASTQ
step6(){
echo "combining_the_paired_end_reads"
repair.sh -Xmx10g in1="$datadir"/"$i"_R1.humgenElim.fastq.gz \
	in2="$datadir"/"$i"_R2.humgenElim.fastq.gz \
	out1="$datadir"/"$i"_R1.pairend.fastq.gz \
	out2="$datadir"/"$i"_R2.pairend.fastq.gz
seqtk mergepe "$datadir"/"$i"_R1.pairend.fastq.gz \
	"$datadir"/"$i"_R2.pairend.fastq.gz > "$datadir"/"$i".pairend.fastq
/tools/pigz-2.3.4/pigz --processes 4 -- "$datadir"/"$i".pairend.fastq
seqkit fq2fa -t dna -w 0 -j 4 \
	-o "$datadir"/"$i".hiseq.final.fasta \
	"$datadir"/"$i".pairend.fastq.gz
}


# Parse accessions with SGE_TASK_ID
echo "ID=" "$SGE_TASK_ID"
i=`tail -n+"$SGE_TASK_ID" "$1"|head -n1`


# Specify directories
datadir

time step1
time step2
time step3
time step4
time step5
time step6

end_time=`date +%s`
time=$((end_time - start_time))
echo "time:$time"
