#!/usr/bin/env python3
# Select top DIAMOND hit per ORF; break ties by bit-score, then percent identity
# Output includes reciprocal hit weight (1 / num_tied_hits) for abundance normalization
# Usage: filter_tophit.py <filtered.diamond.aln> <output.parsed>

import sys

ghost_dict = {}
result = ""
tmp = ""
Score = 0.0
Identity = 0.0
Gene_name = ""

d = {}

# First pass: identify best hit (highest bit-score, then identity) for each ORF
with open(sys.argv[1], "r") as f:
    for line in f:
        Identity = float(line.split("\t")[2])
        Score = float(line.split("\t")[11].rstrip())
        Gene_name = line.split("\t")[0]
        if (Gene_name in ghost_dict) == True:
            if float(ghost_dict[Gene_name][1]) <= Score:
                if (float(ghost_dict[Gene_name][1]) == Score) & (float(ghost_dict[Gene_name][0]) <= Identity):
                    ghost_dict[Gene_name] = [Identity,Score]
                else:
                    ghost_dict[Gene_name] = [Identity,Score]

# Second pass: count tied top-hits and output with weight adjustment for multi-mapping
with open(sys.argv[1], "r") as f:
    for line in f:
        Identity = float(line.split("\t")[2])
        Score = float(line.split("\t")[11].rstrip())
        Gene_name = line.split("\t")[0]
        if (ghost_dict[Gene_name][0] == Identity) & (ghost_dict[Gene_name][1] == Score):
            tmp += line
            if (Gene_name in d) == True:
                d[Gene_name] += 1
            else:
                d[Gene_name]=1


tmp = tmp[:-1]
for line in tmp.split("\n"):
    result += line.rstrip() + "\t" + str(float(1)/d[line.split("\t")[0]]) + "\n"

with open(sys.argv[2], "w") as o:
    o.write(result)
