# cyp-extraction-proteome

Finds the cytochrome P450 (CYP) genes, the "cypome", in annotated genomes. It
translates every annotated mRNA into a protein, then searches all of them with
Pfam's P450 model (PF00067). It was built for 301 drosophilid genomes.

Why sequence and not annotation text: many GFFs have no gene names, or product
text that doesn't say P450 (D. melanogaster's `spok` is just "spookier"). A
text search for "Cyp" / "P450" misses those genes; the protein search does not.

## Requirements

- Python 3.11 or later (standard library only)
- Docker, for gffread 0.12.7. The image is defined in `intermediate_artifacts/docker/gffread/Dockerfile`;
  `docker run` pulls it.
- HMMER 3.4 (`hmmsearch`)
- zstd (the all-genome tables are stored as `.tsv.zst`)
- Disk: for 301 genomes the assemblies, GFFs and proteomes took about 38 GB, plus temp space

## Run it

1. Put each genome's assembly (`.fna.gz`) and GFF in one folder per genome, and list them in
   `intermediate_artifacts/assembly_map.tsv` (columns: stem, gff, assembly).
2. Set the locations in `config.toml`: where the genomes are (`genome_dir`), where to write
   the proteome and cypome (`species_dir`), and the tools if they are not on the PATH.
3. Run:

```bash
python3 run_all.py --check                           # checks every dependency, runs nothing
python3 run_all.py --only DROSOPHILA_MELANOGASTER    # one genome first
python3 run_all.py                                   # all genomes: steps 1 to 3
```

`run_all.py` checks the tools, the docker daemon, the map, the model, the Dockerfile and
every genome's files before it starts, and stops at the first failed step.

## config.toml

| key | what | default |
|---|---|---|
| `inputs.assembly_map` | genome list | `intermediate_artifacts/assembly_map.tsv` |
| `inputs.genome_dir` | each genome's assembly and GFF; `{stem}` is replaced by the genome's stem | `/fly-data/{stem}/genome` |
| `inputs.hmm` | Pfam P450 model | `intermediate_artifacts/PF00067.hmm` |
| `inputs.gffread_dockerfile` | the gffread image (its `FROM` line) | `intermediate_artifacts/docker/gffread/Dockerfile` |
| `outputs.species_dir` | per genome, `proteome/` and `cypome/` are written here | `/fly-data/{stem}` |
| `outputs.intermediate_artifacts` | tables, raw HMMER output, logs | `intermediate_artifacts` |
| `tools.docker`, `tools.hmmsearch`, `tools.zstd` | commands or full paths | on the PATH |
| `run.*` | parallel jobs and threads | 8 / 6 / 2 |

Relative paths are relative to the repo. Per genome, the scripts read and write:

```
<genome_dir>/     <assembly>.fna.gz, <annotation>.gff      you provide these
<species_dir>/
├── proteome/     <STEM>.faa                               step 1
└── cypome/       <STEM>.faa (the CYP proteins)            step 2
                  <STEM>.gff                               step 3
```

The input assemblies and GFFs are the only things not in this repo. The assemblies must
not be hard-masked (no Ns over repeats), and every mRNA's sequence name must exist in its assembly.

## Intermediate artifacts

Everything else needed to rebuild, and everything the scripts write besides the data,
is in `intermediate_artifacts/`:

| file | what | made by |
|---|---|---|
| `assembly_map.tsv` | which assembly goes with which GFF (file names inside `genome_dir`) | by hand, once; for new genomes add a row each |
| `PF00067.hmm` | Pfam P450 model (PF00067.28, 462 positions, gathering threshold 22.8) | downloaded from Pfam |
| `docker/gffread/Dockerfile` | the gffread image | — |
| `proteome-summary.tsv`, `proteome-build.log` | per genome: mRNAs, proteins, flags | step 1 |
| `hmmer/<STEM>.tbl`, `.domtbl` | raw HMMER tables | step 2 |
| `cypome-all_proteins.tsv.zst`, `cypome-all_genes.tsv.zst`, `cypome-summary.tsv`, `cypome-hmmsearch.log` | every hit protein and CYP gene, all genomes | step 2 |

With `--only`, `build_proteome.py` writes its summary as `proteome-summary.only.tsv`,
and `hmmsearch_cyp.py` replaces only those genomes' rows in its tables.

## Steps

`run_all.py` runs these in order; each can also be run on its own, with the same `--only`.

**1. Build the proteome**: one protein per mRNA, every isoform.

```bash
python3 build_proteome.py
```

- Reads: `intermediate_artifacts/assembly_map.tsv`, and each genome's assembly and GFF (the assembly is unzipped to a temp folder inside `proteome/`).
- Runs: `gffread -y -S` in Docker. Nothing is filtered. Broken models are kept and counted.
- Writes: `<species_dir>/proteome/<STEM>.faa`, header `>mRNA-ID gene=<Parent> stem=<STEM> line_no=<GFF line>`, and `intermediate_artifacts/proteome-summary.tsv`.
- Time: 14 min for 301 genomes with 8 jobs.

**2. Search for CYPs**

```bash
python3 hmmsearch_cyp.py
```

- Runs: `hmmsearch --cut_ga` with `intermediate_artifacts/PF00067.hmm` (Pfam's gathering threshold, 22.8 bits). A protein is a hit if its
  whole-sequence score passes and at least one domain passes on its own (domain score >= 22.8).
  The domain rule drops proteins that pass only by adding up weak partial matches.
- Writes `<species_dir>/cypome/<STEM>.faa`: every protein that hit.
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
- Writes `<species_dir>/cypome/<STEM>.gff`: each CYP gene line and every feature below it, copied verbatim.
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
| `config.toml` | locations of the inputs, outputs and tools |
| `run_all.py` | checks the dependencies, then runs steps 1 to 3 |
| `build_proteome.py`, `hmmsearch_cyp.py`, `make_cyp_gff.py` | steps 1 to 3 (`config.py` reads `config.toml` for them) |
| `genome_dir`, `species_dir` | the input genomes and GFFs, and the data made: proteome and cypome per genome |
| `intermediate_artifacts/` | everything else needed to rebuild (map, model, Dockerfile) and every table and log the run wrote |
