#!/usr/bin/env python3
# Filter DIAMOND alignments by percent identity (>40%), bit-score (>70), query coverage (>80%)
# Usage: filter_dmnd.py <diamond_aln> <mgm_prot_fasta> <output_filtered>

import sys
import gzip


# Parse CLI
dmnd_output = sys.argv[1]
mgm_output = sys.argv[2]
filtered_dmnd = sys.argv[3]


# Load MetaGeneMark protein sequence lengths
fasta_dict={}
with open(mgm_output, "r") as fasta_file:
    for line in fasta_file:
        if line.startswith(">"):
            name = line.split(">")[1].rstrip()
            fasta_dict[name] = 0
        else:
            fasta_dict[name] += len(line.rstrip())


# Filter DIAMOND alignments by coverage and similarity thresholds
def load_file(fpath):
    if ('.gz' in fpath) == True:
        gzip.open(fpath, "rt")
    else:
        open(fpath, "r")

ID=0
score=0
result=""

with load_file(dmnd_output) as res_file:
    for line in res_file:
        name = line.split("\t")[0]
        ID = float(line.split("\t")[2])
        score = float(line.split("\t")[11])
        hit_length = int(line.split("\t")[7]) - int(line.split("\t")[6]) + 1
        all_length = fasta_dict[name]
        gene_cov = float(hit_length) / float(all_length)
        line = line.rstrip() + "\t{}\n".format(gene_cov)
        if gene_cov > 0.8 and ID > 40 and score > 70:
            result += line

# Dump results
with open(filtered_dmnd, "w") as o:
    o.write(result)
