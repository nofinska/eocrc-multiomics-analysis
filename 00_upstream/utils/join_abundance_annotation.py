#!/usr/bin/env python3
# Aggregate gene abundance by KEGG ortholog (KO) and output normalized KO abundance
# Accounts for multi-mapping genes (weighted by reciprocal hit count) and unmapped genes
# Usage: join_abundance_annotation.py <genes_ko_parsed> <gene_abundance> <ko_genes.list>

import sys

kegg_gene_ko_dict = {}
hits_dict = {}
gene_ratio_dict = {}
ko_hits_dict = {}
ko_kegg_gene_hits_dict = {}

file_diamond_result = open(sys.argv[1],"r")
file_genehits = open(sys.argv[2],"r")
file_ko = open(sys.argv[3],"r")
output_ko = open(sys.argv[1] + ".ko","w")
output_ko_cov = open(sys.argv[1] + ".ko_cov","w")
output_kegg_gene_ko = open(sys.argv[1] + ".kegg_gene_ko","w")
output_kegg_gene_ko_cov = open(sys.argv[1] + ".kegg_gene_ko_cov","w")


# Load KEGG gene-to-KO mapping
for line in file_ko:
    ko = line.split("\t")[0]
    kegg_gene = line.split("\t")[1].rstrip()
    if (kegg_gene in kegg_gene_ko_dict)!=True:
        kegg_gene_ko_dict[kegg_gene]=[]
    kegg_gene_ko_dict[kegg_gene].append(ko)

# Load gene abundance (coverage per ORF)
for line in file_genehits:
    sca_ID = line.split("\t")[0]
    gene_num = line.split("\t")[1].split("_")[-1].zfill(8)
    gene_ID = sca_ID + "_" + gene_num
    cov = float(line.split("\t")[-1].rstrip())
    hits_dict[gene_ID] = cov

# Load DIAMOND annotations and weight by reciprocal hit count (hits_ratio)
for line in file_diamond_result:
    gene_ID = "scaffold" + line.split("\t")[0].split("_scaffold")[-1]
    hit_kegg_gene = line.split("\t")[1]
    hits_ratio = line.split("\t")[-1].rstrip()
    if (gene_ID in hits_dict) == True:
        if (hit_kegg_gene in gene_ratio_dict) == False:
            gene_ratio_dict[hit_kegg_gene] = float(hits_ratio) * hits_dict[gene_ID]
        else:
            gene_ratio_dict[hit_kegg_gene] += float(hits_ratio) * hits_dict[gene_ID]

# Aggregate gene abundance to KO-level abundance
for kegg_gene in gene_ratio_dict.keys():
    if (kegg_gene in kegg_gene_ko_dict) == True:
        for ko in kegg_gene_ko_dict[kegg_gene]:
            ko_kegg_gene = ko + "_"+ kegg_gene
            if (ko in ko_hits_dict) != True:
                ko_hits_dict[ko] = gene_ratio_dict[kegg_gene]
            else:
                ko_hits_dict[ko] += gene_ratio_dict[kegg_gene]
            if (ko_kegg_gene in ko_kegg_gene_hits_dict)!=True:
                ko_kegg_gene_hits_dict[ko_kegg_gene] = gene_ratio_dict[kegg_gene]
            else:
                ko_kegg_gene_hits_dict[ko_kegg_gene] += gene_ratio_dict[kegg_gene]
    else:
        ko_kegg_gene = "None" + "_" + kegg_gene
        if ("None" in ko_hits_dict)!=True:
            ko_hits_dict["None"] = 0
        ko_hits_dict["None"] += gene_ratio_dict[kegg_gene]
        if (ko_kegg_gene in ko_kegg_gene_hits_dict)!=True:
            ko_kegg_gene_hits_dict[ko_kegg_gene] = gene_ratio_dict[kegg_gene]
        else:
            ko_kegg_gene_hits_dict[ko_kegg_gene] += gene_ratio_dict[kegg_gene]

sum = 0
for ko,gene_ratio in ko_hits_dict.items():
    result = ko + "\t" + str(gene_ratio) + "\n"
    sum += gene_ratio
    output_ko_cov.write(result)

for ko,gene_ratio in ko_hits_dict.items():
    result = ko + "\t" + str(float(gene_ratio/sum)) + "\n"
    output_ko.write(result)

for ko_kegg_gene,gene_ratio in ko_kegg_gene_hits_dict.items():
    result = ko_kegg_gene + "\t" + str(gene_ratio) + "\n"
    output_kegg_gene_ko_cov.write(result)

for ko_kegg_gene,gene_ratio in ko_kegg_gene_hits_dict.items():
    result = ko_kegg_gene + "\t" + str(gene_ratio/sum) + "\n"
    output_kegg_gene_ko.write(result)
