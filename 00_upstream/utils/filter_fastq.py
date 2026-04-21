#!/usr/bin/env python
# Filter reads by length (≥50 bp) and mean quality (≥Q25)
# Usage: filter_fastq.py <input.fastq> <output.fastq>

import sys
import pysam

def average_qual(fq_qual):
    qsum = 0
    seqlen = len(fq_qual)
    for Q in fq_qual:
        qsum += ord(Q) - 33
    meanq = float(qsum / seqlen)

    return meanq


input_file=sys.argv[1]
output_file=sys.argv[2]

del_qual = 0
del_len = 0


with pysam.FastxFile(input_file) as fin, open(output_file, mode='w') as fout:
    for entry in fin:
        if len(entry.sequence) >= 50:
            if average_qual(entry.quality) >= 25.00:
               fout.write(str(entry) + '\n')
            else:
               del_qual += 1
        else:
            del_len += 1
                

print (str(del_len) + " short reads deleted")
print (str(del_qual) + " LQ reads deleted")
