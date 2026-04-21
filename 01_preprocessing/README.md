# MetaPhlAn4 relab cleaning & split by rank

This script cleans a MetaPhlAn4 relative abundance table (TSV) and exports one CSV per taxonomic rank.

## Script
- `scripts/03_metagenome/01_clean_metag_relab_by_rank.R`

## Input (default)
- `data/raw/metaphlan4_fixed_relab_<cohort>.tsv`
  - `<cohort>` is `japan` or `china`
  - The file may start with a version line like `#mpa_v...` (ignored automatically)
  - Must contain a column `clade_name`
  - Sample columns are expected to already be in the desired ID space (e.g., `sample_id`)

## Output
Written to:
- `data/processed/<Japan|China>/metag_relab_<rank>_clean.csv`

Where `<rank>` is one of:
- `kingdom, phylum, class, order, family, genus, species, strain`

Each output CSV is shaped as:
- rows = samples
- columns = features (taxa)
- first column = `sample` (sample identifier)

## QC
- `data/processed/<Japan|China>/metag_relab_by_rank_qc.txt`
  - reports input sample count (number of columns in TSV)
  - reports output per rank (n samples, n features)

## Usage

Rscript scripts/03_metagenome/01_clean_metag_relab_by_rank.R japan
Rscript scripts/03_metagenome/01_clean_metag_relab_by_rank.R china