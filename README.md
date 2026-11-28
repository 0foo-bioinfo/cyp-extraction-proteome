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
The repo holds only scripts and docs.

```
/fly-data/
├── shared/
│   ├── assembly_map.tsv          which assembly goes with which GFF (stem, gff, assembly)
│   ├── PF00067.hmm               Pfam P450 model, 462 positions
│   ├── proteome-summary.tsv      step 1, per genome
│   ├── cypome-summary.tsv        step 2, per genome; cypome-all_*.tsv.zst every genome together
│   └── unannotated-genomes/      18 assemblies with no GFF
└── <STEM>/                       e.g. DROSOPHILA_MELANOGASTER, 301 of them
    ├── genome/    <assembly>.fna.gz, <STEM>_final.gff
    ├── proteome/  <STEM>.faa                                      step 1
    └── cypome/    genes.tsv, proteins.tsv, <STEM>.faa, hmmer/     step 2
                   <STEM>.gff                                      step 3
```

No script makes `assembly_map.tsv`. It was built once by matching species names
in the file names (see `docs/proteome-cypome.md`).

## Try it on one genome first

Every step takes `--only`:

```bash
python3 proteome-build/build_proteome.py --only DROSOPHILA_MELANOGASTER
python3 proteome-build/hmmsearch_cyp.py  --only DROSOPHILA_MELANOGASTER
python3 proteome-build/make_cyp_gff.py   --only DROSOPHILA_MELANOGASTER
```

With `--only`, the summaries in `shared/` are written as `*.only.tsv`, so the full-run files are left alone.

## Steps

**1. Build the proteome**: one protein per mRNA, every isoform.

```bash
cd proteome-build
python3 build_proteome.py --jobs 8
```

- Reads: `shared/assembly_map.tsv`, and each genome's `genome/` folder (the assembly is unzipped to a temp folder inside `proteome/`).
- Runs: `gffread -y -S` in Docker. Nothing is filtered. Broken models are kept and counted.
- Writes: `<STEM>/proteome/<STEM>.faa`, header `>mRNA-ID gene=<Parent> stem=<STEM> line_no=<GFF line>`, and `shared/proteome-summary.tsv`.
- Time: 14 min with 8 jobs.
- You can skip this step: the 2026-11-15 result is already in `/fly-data/<STEM>/proteome/`.

**2. Search for CYPs**

```bash
python3 hmmsearch_cyp.py --jobs 6 --cpu 2
```

- Runs: `hmmsearch --cut_ga` (Pfam's gathering threshold, 22.8 bits). A protein is a hit if it passes.
- Writes, in `<STEM>/cypome/`:
  - `hmmer/<STEM>.tbl`, `.domtbl`: the raw HMMER tables
  - `proteins.tsv`, `<STEM>.faa`: every protein that hit
  - `genes.tsv`: one row per CYP gene, its best-scoring isoform
- and in `shared/`: `cypome-summary.tsv`, `cypome-all_proteins.tsv`, `cypome-all_genes.tsv`
- Time: 2.3 min.

**3. One GFF of CYP genes per genome**

```bash
python3 make_cyp_gff.py
```

- Reads `cypome/genes.tsv` and `genome/<STEM>_final.gff`.
- Writes `cypome/<STEM>.gff`: each CYP gene line and every feature below it, copied verbatim.
- Time: about 40 min for all 301. It reads each GFF twice.

That is the cypome. Steps 4 to 6 are optional.

**4. (Optional) Load into Postgres**: `python3 load_proteome.py [--cyp-only]`. It needs the local
`cyp-postgres` container (password in `/opt/stacks/cyp-postgres/.env`) with the
`gff_file`, `feature` and `attribute` tables already loaded. This repo does not make them.

The other routes (via-annotation, via-hog, via-true-hog), the clans and the load into the
hetzner server database are in the `cyp-extraction` repo (`cypome-gff/`).

## Outputs (2026-11-15 run)

- 6,420,648 proteins from 6,420,678 mRNAs with CDS. 30 are missing: their CDS is shorter than one codon.
- 31,137 proteins hit, from 27,730 genes: 92.1 per genome (range 67 to 171).
- 25,672 genes cover at least 80% of the model. 1,059 cover less than half (fragments).
- Full record: `docs/proteome-cypome.md`.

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
| `proteome-build/` | steps 1 to 4 |
| `/fly-data/` | all the data: genome, proteome, cypome per species, and `shared/` |
| `cypome/<STEM>/` | a committed copy of each species' `/fly-data/<STEM>/cypome/` (the 2026-11-15 run) |
| `docs/proteome-cypome.md` | the record of the 2026-11-15 run |
