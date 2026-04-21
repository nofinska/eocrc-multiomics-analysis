# Upstream Metagenome Processing

Raw Illumina paired-end reads were processed through QC, taxonomic profiling, gene catalogue construction, and functional annotation. Scripts are numbered in execution order.

---

## Tool versions

| Tool | Version |
|------|---------|
| cutadapt | 1.9.1 |
| fastp | — |
| bowtie2 | 2.2.9 |
| seqkit | 2.8.1 |
| IDBA-UD | 1.1.1 |
| MetaGeneMark | 3.26 |
| MetaPhlAn | 4.0.6 (DB: Oct 2022) |
| DIAMOND | 2.1.2 |
| bwa-mem2 | 2.2.1 |

---

## Pipeline steps

### 01 — Read QC (`01_read_qc.sh`)

1. Remove reads with ambiguous bases (seqkit)
2. Remove PhiX spike-in (bowtie2, fast-local)
3. Adapter trimming and quality/length filtering (cutadapt + fastp)
4. Human genome decontamination (bowtie2, fast-local; GRCh38)
5. Re-pair reads and prepare interleaved FASTA (bbmap repair.sh + seqtk mergepe)

QC steps follow the preprocessing approach of Shiroma et al. (http://kiku.bio.titech.ac.jp/data_repository/gut.git).

### 02 — Taxonomic profiling (`02_mp4_profile.sh`, `03_mp4_fix_and_merge.sh`)

Relative abundance profiles are estimated with MetaPhlAn4 (mpa_vOct22 database). Per-sample outputs are corrected and merge.

### 04–06 — Gene catalogue construction

1. Assembly of QC-filtered reads per sample (IDBA-UD; `04_assembly.sh`)
2. De-novo gene prediction on assembled contigs (MetaGeneMark; `05_gene_prediction.sh`)
3. Alignment of QC reads back to predicted genes; per-sample gene abundance estimated from coverage (bwa-mem2 + custom scripts; `06_gene_abundance.sh`)

### 07 — KEGG functional annotation (`07_gene_annotation.sh`)

Predicted amino acid sequences are aligned against the KEGG database (DIAMOND, 2023 retrieval). Gene-level abundances are then aggregated to KO-level profiles by summing abundance across genes assigned to the same ortholog.

### 08 — Virulence gene annotation (`08_virulence_annotation.sh`)

Reads are aligned to the Integrated Gene Catalogue (bwa-mem2). Virulence-associated genes are identified using HMM hits from Wirbel et al. (2019), and per-gene abundances are aggregated by gene name.

---

## Helper scripts (`utils/`)

| Script | Purpose |
|--------|---------|
| `filter_fastq.py` | Removes reads with ambiguous bases |
| `filter_dmnd.py` | Filters DIAMOND alignment output by identity and coverage thresholds |
| `filter_tophit.py` | Retains the best alignment hit per query sequence |
| `gene_abundance.py` | Computes per-gene read counts from sorted BAM files |
| `join_abundance_annotation.py` | Merges gene abundance table with KEGG/virulence annotation |
