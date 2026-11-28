# cyp-extraction-proteome

Finds the cytochrome P450 (CYP) genes, the "cypome", in 301 annotated drosophilid
genomes. It translates every annotated mRNA into a protein, then searches all of
them with Pfam's P450 model (PF00067).

Why sequence and not annotation text: in most of these GFFs the gene names are
missing. A text search for "Cyp" / "P450" misses about a quarter of the genes.
Melanogaster's `spok` is a real P450 whose product text is just "spookier". It
scores 265.5 bits against PF00067.

## Requirements

- Python 3 (standard library only)
- Docker, for gffread 0.12.7: `quay.io/biocontainers/gffread:0.12.7--hdcf5f25_4`
- HMMER 3.4 (`hmmsearch`, and `phmmer` for the optional clan step)
- About 45 GB free disk for `/fly-data`, plus temp space

## The data: `/fly-data`

The scripts read and write `/fly-data` on mother's internal SSD, one folder per genome.
It was copied from the T7 drive (`/mnt/t7/bioinformatics`, the reference copy, backed up to Box).
The repo holds the scripts and the intermediate artifacts, every table and log (`intermediate_artifacts/`); the data is only in `/fly-data`.

```
/fly-data/
├── shared/
│   ├── assembly_map.tsv          which assembly goes with which GFF (stem, gff, assembly)
│   ├── PF00067.hmm               Pfam P450 model, 462 positions
│   └── unannotated-genomes/      18 assemblies with no GFF
└── <STEM>/                       e.g. DROSOPHILA_MELANOGASTER, 301 of them
    ├── genome/    <assembly>.fna.gz, <STEM>_final.gff
    ├── proteome/  <STEM>.faa                                      step 1
    └── cypome/    <STEM>.faa (the CYP proteins)                   step 2
                   <STEM>.gff                                      step 3
```

No script makes `assembly_map.tsv`. It was built once (2026-11-15) by matching species names
in the file names; all 301 GFFs matched. The genomes are the T7's `2_unmasked_datasets/` (all
uppercase, no Ns). Three species have two assemblies (NCBI and nanopore): busckii, gunungcola and
willistoni; their GFFs use the NCBI ones. Every mRNA's sequence name was checked to exist in its assembly.

## Try it on one genome first

Every step takes `--only`:

```bash
python3 build_proteome.py --only DROSOPHILA_MELANOGASTER
python3 hmmsearch_cyp.py  --only DROSOPHILA_MELANOGASTER
python3 make_cyp_gff.py   --only DROSOPHILA_MELANOGASTER
```

With `--only`, only that genome's rows in the `intermediate_artifacts/` tables are replaced.

## Steps

**1. Build the proteome**: one protein per mRNA, every isoform.

```bash
python3 build_proteome.py --jobs 8
```

- Reads: `shared/assembly_map.tsv`, and each genome's `genome/` folder (the assembly is unzipped to a temp folder inside `proteome/`).
- Runs: `gffread -y -S` in Docker. Nothing is filtered. Broken models are kept and counted.
- Writes: `<STEM>/proteome/<STEM>.faa`, header `>mRNA-ID gene=<Parent> stem=<STEM> line_no=<GFF line>`, and `intermediate_artifacts/proteome-summary.tsv`.
- Time: 14 min with 8 jobs.
- You can skip this step: the 2026-11-15 result is already in `/fly-data/<STEM>/proteome/`.

**2. Search for CYPs**

```bash
python3 hmmsearch_cyp.py --jobs 6 --cpu 2
```

- Runs: `hmmsearch --cut_ga` (Pfam's gathering threshold, 22.8 bits). A protein is a hit if its whole-sequence score passes
  and at least one domain passes on its own (domain score >= 22.8; added 2026-11-28, dropped 12 genes, all fragments or weak non-P450s).
- Writes `<STEM>/cypome/<STEM>.faa`: every protein that hit.
- and in `intermediate_artifacts/` (this repo):
  - `hmmer/<STEM>.tbl`, `.domtbl`: the raw HMMER tables
  - `cypome-all_proteins.tsv.zst`: one row per protein that hit, every genome
  - `cypome-all_genes.tsv.zst`: one row per CYP gene (its best-scoring isoform), every genome
  - `cypome-summary.tsv`: per genome counts
- Time: 2.3 min.

**3. One GFF of CYP genes per genome**

```bash
python3 make_cyp_gff.py
```

- Reads `intermediate_artifacts/cypome-all_genes.tsv.zst` and `genome/<STEM>_final.gff`.
- Writes `cypome/<STEM>.gff`: each CYP gene line and every feature below it, copied verbatim.
- Time: about 40 min for all 301. It reads each GFF twice.

That is the cypome. Nothing is loaded into a database.

The HOG-code route is in the `cyp-extraction-hog-codes` repo. The via-annotation route, the clans and
the load into the hetzner server database are in the `cyp-extraction` repo (`cypome-gff/`).

## Outputs (proteome 2026-11-15, CYP search 2026-11-28)

- 6,653,979 mRNAs, 6,420,678 with a CDS: 6,420,648 proteins. 30 are missing: their CDS is shorter than one codon.
  Flagged but kept: 43,448 with an internal stop, 58,726 without a start M.
- 31,125 proteins hit, from 27,718 genes: 92.1 per genome (range 67 to 171).
- 25,672 genes cover at least 80% of the model. 1,047 cover less than half (fragments).
- The domain rule (2026-11-28) dropped 12 genes (12 proteins) in 11 species, all fragments (97-247 aa)
  or weak non-P450s. Only those 11 GFFs were rebuilt; the other 290 are unchanged.
- For comparison: the annotation + pure-HOG route found 27,086 genes (90.0 per genome); an earlier
  proteome catalogue had 27,631.

## Validation

Score any CYP GFF for melanogaster against FlyBase's 87 P450s (gene group FBgg0001222).
The script is in the `cyp-extraction` repo:

```bash
python3 ../cyp-extraction/validation/validate_dmel.py /fly-data/DROSOPHILA_MELANOGASTER/cypome/DROSOPHILA_MELANOGASTER.gff
```

It reports recall, precision, F1, split and merged genes, missed CYPs, false positives, and
recall per clan. It writes `<name>.dmel_validation.tsv` and `<name>.dmel_validation_summary.tsv`
next to the input GFF. It reads the reference GFF from `/bioinformatics/annotations/gffs/`.
To use the `/fly-data` copy, set `DMEL_GFF=/fly-data/DROSOPHILA_MELANOGASTER/genome/DROSOPHILA_MELANOGASTER_final.gff`.

## Where things live

| | |
|---|---|
| `build_proteome.py`, `hmmsearch_cyp.py`, `make_cyp_gff.py` | steps 1 to 3 |
| `/fly-data/` | all the data: genome, proteome, cypome per species, and `shared/` (inputs) |
| `intermediate_artifacts/` | intermediate artifacts of the run: all-genome tables, raw HMMER tables, logs |
