#!/usr/bin/env python
# Estimate gene abundance from read alignments and ORF coordinates
# Coverage = overlapping bases / gene length; accounts for partial overlaps
# Usage: gene_abundance.py <bowtie2.sam> <genes.gff>

import sys
import re
import gzip

bowtie_sam_file = open(sys.argv[1],"r")
if ('.gz' in sys.argv[2])==True:
    gff_file = gzip.open(sys.argv[2],"rt")
else:
    gff_file = open(sys.argv[2],"r")

output_genehits_file = open(sys.argv[1] + ".gene_hits","w")
output_gene_file = open(sys.argv[1] + ".gene_abundance","w")

prev_scaID = ""
result = ""
scagene_dict = {}
merge_dict = {}
genestart_dict = {}
genestop_dict = {}
scagene_count_dict = {}
genehits_dict = {}


# Parse GFF: extract ORF coordinates per scaffold
for line in gff_file:
    if line.startswith('#') != True and len(line) != 1:
        scaID = line.split("\t")[0]
        genestart = line.split("\t")[3]
        genestop = line.split("\t")[4]
        geneID = line.split("\t")[8].split(",")[0].replace('=', '_')
        merge = scaID + "\t" + geneID
        if prev_scaID == scaID:
            scagene_dict[scaID][gene_count] = geneID
            merge_dict[scaID][gene_count] = merge
            genestart_dict[merge] = int(genestart)
            genestop_dict[merge] = int(genestop)
            scagene_count_dict[scaID] += 1
            gene_count += 1
        else:
            gene_count = 0
            scagene_dict[scaID]={}
            merge_dict[scaID]={}
            scagene_dict[scaID][gene_count] = geneID
            merge_dict[scaID][gene_count] = merge
            genestart_dict[merge] = int(genestart)
            genestop_dict[merge] = int(genestop)
            scagene_count_dict[scaID] = 1
            gene_count = 1
            prev_scaID = scaID


# Parse SAM: compute overlap between each read alignment and ORFs
for line in bowtie_sam_file:
    scaID = line.split("\t")[2]
    mapstart = int(line.split("\t")[3])
    tmp = line.split("\t")[5]
    tmp2 = tmp.split("M")
    maplength = 0
    for contents in tmp2:
        if contents.isdigit() == True:
            maplength += int(contents)
        elif len(contents) != 0 and contents!='*':
            num = re.findall(r'[0-9]+',contents)
            maplength += int(num[len(num)-1])
    mapstop = mapstart + maplength
    if (scaID in scagene_count_dict) == True:
        count = scagene_count_dict[scaID]
        for i in range(count):
           if genestart_dict[merge_dict[scaID][i]] > mapstop:
               continue
           elif genestart_dict[merge_dict[scaID][i]] <= mapstop:
               if genestop_dict[merge_dict[scaID][i]] < mapstart:
                   continue
               else:
                   if genestart_dict[merge_dict[scaID][i]] > mapstart:
                       if genestop_dict[merge_dict[scaID][i]] <= mapstop:
                           overlap = genestop_dict[merge_dict[scaID][i]] - genestart_dict[merge_dict[scaID][i]] + 1
                       else:
                           overlap = mapstop - genestart_dict[merge_dict[scaID][i]] + 1
                   else:
                       if genestop_dict[merge_dict[scaID][i]] <= mapstop:
                           overlap = genestop_dict[merge_dict[scaID][i]] - mapstart + 1
                       else:
                           overlap = mapstop - mapstart + 1
           if (merge_dict[scaID][i] in genehits_dict) == False:
               genehits_dict[merge_dict[scaID][i]] = overlap
           else:
               genehits_dict[merge_dict[scaID][i]] += overlap


# Compute gene coverage (normalized overlapping bases / gene length)
for key in sorted(genehits_dict.keys()):
    genelen = genestop_dict[key] - genestart_dict[key] + 1
    cov = genehits_dict[key] * 1.0 / genelen
    genehits_result = key + "\t" + str(genelen) + "\t" + str(cov) + "\n"
    gene_result = key + "\t" + str(cov) + "\n"
    output_gene_file.write(gene_result)
    output_genehits_file.write(genehits_result)
