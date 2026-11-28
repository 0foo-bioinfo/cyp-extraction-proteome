# Proteome and CYPs via hmmsearch

Built 2026-11-15. Files only, no database.

## Inputs

- GFFs: `/bioinformatics/annotations/gffs/` (301)
- Genomes: copied from the T7 drive (`/mnt/t7/genome/genomes`) to `/bioinformatics/genomes/`,
  750 files, 66 GB. Used `2_unmasked_datasets/` (all uppercase, no Ns).
- Model: `/bioinformatics/famdb/PF00067.hmm` (Pfam PF00067.28, Cytochrome P450)

## 1. Match each GFF to its assembly

Matched by species name in the file names. All 301 matched. Three genomes had
two assemblies (NCBI and nanopore): busckii, gunungcola, willistoni. Their GFFs
use the NCBI ones. Every mRNA's sequence name was checked to exist in its
assembly. Result: `/bioinformatics/proteome/assembly_map.tsv`.

## 2. Build the proteome

`proteome-build/build_proteome.py` — gffread 0.12.7 (docker image
`quay.io/biocontainers/gffread:0.12.7--hdcf5f25_4`), `-y -S`. One protein per
mRNA, all isoforms, nothing filtered. 14 min.

Output `/bioinformatics/proteome/<STEM>.faa`, header:
`>mRNA-ID gene=<Parent> stem=<STEM> line_no=<line in the GFF>`

- 6,420,648 proteins from 6,420,678 mRNAs with CDS (6,653,979 mRNAs in total)
- 30 missing: CDS shorter than one codon (e.g. a 2 bp CDS)
- flagged, kept: 43,448 with an internal stop, 58,726 without a start M
- per-genome counts: `/bioinformatics/proteome/summary.tsv`

## 3. Search for CYPs

`proteome-build/hmmsearch_cyp.py` — HMMER 3.4, `hmmsearch --cut_ga` (Pfam's
gathering threshold, 22.8 bits). 2.3 min.

2026-11-28: a hit must also have one domain >= 22.8 on its own. Rerun; dropped 12
genes (12 proteins) in 11 species, all fragments (97-247 aa) or weak non-P450s.
Their GFFs were rebuilt; the other 290 species are unchanged.

Output `/bioinformatics/cypome/via-proteome/`:

- `genes/<STEM>.tsv` — one row per CYP gene (its best isoform)
- `proteins/<STEM>.tsv`, `.faa` — every protein that hit
- `hmmer/` — raw HMMER tables
- `summary.tsv`, `all_genes.tsv`, `all_proteins.tsv`

## Result

- 31,125 proteins hit, from 27,718 genes: 92.1 per genome (67–171)
- 25,672 genes cover at least 80% of the model; 1,047 cover less than half
- For comparison: annotation + pure-HOG route 27,086 genes (90.0 per genome);
  earlier proteome catalogue 27,631

## Rerun

```bash
cd proteome-build
python3 build_proteome.py --jobs 8
python3 hmmsearch_cyp.py --jobs 6 --cpu 2
```
