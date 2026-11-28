# cyp-extraction-proteome

Finds the cytochrome P450 (CYP) genes, the "cypome", in annotated genomes. It
translates every annotated mRNA into a protein, then searches all of them with
Pfam's P450 model (PF00067). It was built for 301 drosophilid genomes.

Why sequence and not annotation text: many GFFs have no gene names, or product
text that doesn't say P450 (D. melanogaster's `spok` is just "spookier"). A
text search for "Cyp" / "P450" misses those genes; the protein search does not.

## Requirements

- Python 3 (standard library only)
- Docker, for gffread 0.12.7: `quay.io/biocontainers/gffread:0.12.7--hdcf5f25_4`
- HMMER 3.4 (`hmmsearch`)
- zstd (the all-genome tables are stored as `.tsv.zst`)
- Disk: for 301 genomes the assemblies, GFFs and proteomes took about 38 GB, plus temp space

## The data folder

The scripts read and write one data folder, set as `FLY` at the top of each script
(default `/fly-data`); change it there to use another location. One folder per genome,
named by a stem (e.g. `DROSOPHILA_MELANOGASTER`):

```
<data>/
├── shared/
│   ├── assembly_map.tsv          which assembly goes with which GFF (columns: stem, gff, assembly)
│   └── PF00067.hmm               Pfam P450 model (PF00067.28, 462 positions)
└── <STEM>/
    ├── genome/    <assembly>.fna.gz, <annotation>.gff     you provide these
    ├── proteome/  <STEM>.faa                              step 1
    └── cypome/    <STEM>.faa (the CYP proteins)           step 2
                   <STEM>.gff                              step 3
```

You provide `genome/` and `shared/`. No script makes `assembly_map.tsv`: write one row
per genome, giving the GFF and assembly file names inside `<STEM>/genome/`. The
assemblies must not be hard-masked (no Ns over repeats). Every mRNA's sequence name
must exist in its assembly.

Everything the scripts write besides the data (tables, raw HMMER output, logs) goes
to `intermediate_artifacts/` in this repo.

## Try it on one genome first

Every step takes `--only STEM ...`:

```bash
python3 build_proteome.py --only DROSOPHILA_MELANOGASTER
python3 hmmsearch_cyp.py  --only DROSOPHILA_MELANOGASTER
python3 make_cyp_gff.py   --only DROSOPHILA_MELANOGASTER
```

With `--only`, `build_proteome.py` writes its summary as `proteome-summary.only.tsv`,
and `hmmsearch_cyp.py` replaces only those genomes' rows in its tables.

## Steps

**1. Build the proteome**: one protein per mRNA, every isoform.

```bash
python3 build_proteome.py --jobs 8
```

- Reads: `shared/assembly_map.tsv`, and each genome's `genome/` folder (the assembly is unzipped to a temp folder inside `proteome/`).
- Runs: `gffread -y -S` in Docker. Nothing is filtered. Broken models are kept and counted.
- Writes: `<STEM>/proteome/<STEM>.faa`, header `>mRNA-ID gene=<Parent> stem=<STEM> line_no=<GFF line>`, and `intermediate_artifacts/proteome-summary.tsv`.
- Time: 14 min for 301 genomes with 8 jobs.

**2. Search for CYPs**

```bash
python3 hmmsearch_cyp.py --jobs 6 --cpu 2
```

- Runs: `hmmsearch --cut_ga` (Pfam's gathering threshold, 22.8 bits). A protein is a hit if its
  whole-sequence score passes and at least one domain passes on its own (domain score >= 22.8).
  The domain rule drops proteins that pass only by adding up weak partial matches.
- Writes `<STEM>/cypome/<STEM>.faa`: every protein that hit.
- and in `intermediate_artifacts/`:
  - `hmmer/<STEM>.tbl`, `.domtbl`: the raw HMMER tables
  - `cypome-all_proteins.tsv.zst`: one row per protein that hit, every genome
  - `cypome-all_genes.tsv.zst`: one row per CYP gene (its best-scoring isoform), every genome
  - `cypome-summary.tsv`: per genome counts
- Time: about 3 min for 301 genomes.

**3. One GFF of CYP genes per genome**

```bash
python3 make_cyp_gff.py
```

- Reads `intermediate_artifacts/cypome-all_genes.tsv.zst`, and each genome's GFF (named in `assembly_map.tsv`).
- Writes `cypome/<STEM>.gff`: each CYP gene line and every feature below it, copied verbatim.
- Time: about 40 min for 301 genomes. It reads each GFF twice.

That is the cypome: `cypome/<STEM>.gff` and `cypome/<STEM>.faa` per genome.

## Results for the 301 drosophilid genomes (proteome 2026-11-15, CYP search 2026-11-28)

- 6,653,979 mRNAs, 6,420,678 with a CDS: 6,420,648 proteins. 30 are missing: their CDS is shorter than one codon.
  Flagged but kept: 43,448 with an internal stop, 58,726 without a start M.
- 31,125 proteins hit, from 27,718 genes: 92.1 per genome (range 67 to 171).
- 25,672 genes cover at least 80% of the model. 1,047 cover less than half (fragments).
- The domain rule dropped 12 genes in 11 genomes, all fragments (97-247 aa) or weak non-P450s.

## Where things live

| | |
|---|---|
| `build_proteome.py`, `hmmsearch_cyp.py`, `make_cyp_gff.py` | steps 1 to 3 |
| the data folder | the inputs and the data made: genome, proteome, cypome per genome, and `shared/` |
| `intermediate_artifacts/` | intermediate artifacts of the run: all-genome tables, raw HMMER tables, logs |
