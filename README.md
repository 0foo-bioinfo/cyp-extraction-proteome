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
- About 70 GB free disk (36 GB inputs, 4.5 GB proteome, plus temp space)

## Inputs

A git-ignored copy is in `data/inputs/` (36 GB). The originals are on the T7 drive
at `/bioinformatics/{genomes,annotations,famdb}`.

| what | where |
|---|---|
| 319 unmasked assemblies | `data/inputs/genomes/2_unmasked_datasets/*.fna.gz` |
| 301 annotations | `data/inputs/annotations/gffs/<STEM>_final.gff` |
| Pfam P450 model, 462 positions | `data/inputs/famdb/PF00067.hmm` |
| GFF to assembly match | `data/proteome/assembly_map.tsv` (stem, gff, assembly) |

No script makes `assembly_map.tsv`. It was built once by matching species names
in the file names (see `docs/proteome-cypome.md`). It is committed.

## Paths: change these first

The scripts do not point at `data/`. Their constants point at `/bioinformatics/...`.
To run from this repo, edit the constants at the top of each script:

| script | constant | set to |
|---|---|---|
| `proteome-build/build_proteome.py` | `GFF_DIR` | `data/inputs/annotations/gffs` |
| | `ASM_DIR` | `data/inputs/genomes/2_unmasked_datasets` |
| | `OUT_DIR` | your proteome folder (it must contain `assembly_map.tsv`) |
| `proteome-build/hmmsearch_cyp.py` | `HMM` | `data/inputs/famdb/PF00067.hmm` |
| | `PROT_DIR` | the same proteome folder |
| | `OUT` | your output folder |
| `proteome-build/make_cyp_gff.py` | `BASE`, `GFF_DIR` | as above |
| | `assembly_map.tsv` path | written inline in `main()`, not as a constant |

Use absolute paths, because gffread runs in Docker with `GFF_DIR` mounted. If you
use `data/proteome` as `OUT_DIR`, step 1 overwrites the committed `.faa` files.

## Try it on one genome first

Steps 1 and 2 take `--only`:

```bash
python3 proteome-build/build_proteome.py --only DROSOPHILA_MELANOGASTER
python3 proteome-build/hmmsearch_cyp.py  --only DROSOPHILA_MELANOGASTER
```

With `--only`, the summaries are written as `summary.only.tsv` (and
`all_*.only.tsv`), so the full-run files are left alone.

## Steps

**1. Build the proteome**: one protein per mRNA, every isoform.

```bash
cd proteome-build
python3 build_proteome.py --jobs 8
```

- Reads: `assembly_map.tsv`, the GFFs, the assemblies (unzipped to a temp folder inside `OUT_DIR`).
- Runs: `gffread -y -S` in Docker. Nothing is filtered. Broken models are kept and counted.
- Writes: `<STEM>.faa` per genome, header `>mRNA-ID gene=<Parent> stem=<STEM> line_no=<GFF line>`, and `summary.tsv`.
- Time: 14 min with 8 jobs.
- You can skip this step: the result is already committed in `data/proteome/` (git-LFS, `git lfs pull`).

**2. Search for CYPs**

```bash
python3 hmmsearch_cyp.py --jobs 6 --cpu 2
```

- Runs: `hmmsearch --cut_ga` (Pfam's gathering threshold, 22.8 bits). A protein is a hit if it passes.
- Writes, under `OUT`:
  - `hmmer/<STEM>.tbl`, `.domtbl`: the raw HMMER tables
  - `proteins/<STEM>.tsv`, `.faa`: every protein that hit
  - `genes/<STEM>.tsv`: one row per CYP gene, its best-scoring isoform
  - `summary.tsv`, `all_proteins.tsv`, `all_genes.tsv`
- Time: 2.3 min.

**3. One GFF of CYP genes per genome**

```bash
python3 make_cyp_gff.py
```

- Reads `genes/<STEM>.tsv` and the original GFFs.
- Writes `<BASE>/gff/<STEM>.gff`: each CYP gene line and every feature below it, copied verbatim.
- Time: not recorded. It reads each of the 301 GFFs twice.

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
python3 ../cyp-extraction/validation/validate_dmel.py <OUT_BASE>/gff/DROSOPHILA_MELANOGASTER.gff
```

It reports recall, precision, F1, split and merged genes, missed CYPs, false positives, and
recall per clan. It writes `<name>.dmel_validation.tsv` and `<name>.dmel_validation_summary.tsv`
next to the input GFF. It reads the reference GFF from `/bioinformatics/annotations/gffs/`.
To use the repo copy, set `DMEL_GFF=data/inputs/annotations/gffs/DROSOPHILA_MELANOGASTER_final.gff`.

## Where things live

| | |
|---|---|
| `proteome-build/` | steps 1 to 4 |
| `data/inputs/` | input copy (git-ignored) |
| `data/proteome/` | committed proteome: `.faa` (LFS), `assembly_map.tsv`, `summary.tsv`, logs |
| `data/cypome/via-proteome/` | the last run's outputs: `hmmer-output/`, `gff/` (copy of `/bioinformatics/cypome/via-proteome/`) |
| `docs/proteome-cypome.md` | the record of the 2026-11-15 run |
