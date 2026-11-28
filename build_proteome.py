#!/usr/bin/env python3
"""Build the proteome: one protein per mRNA (all isoforms), one FASTA per genome.

Files only -- no database:
  GFFs        <genome_dir>/<gff>     (genome_dir in config.toml, names from the assembly map)
  assemblies  <genome_dir>/<assembly>.fna.gz   (not hard-masked)
  map         intermediate_artifacts/assembly_map.tsv (this repo; stem -> gff, assembly; every mRNA
              seqid of each GFF was checked to exist in its assembly)
Output:
  <species_dir>/proteome/<STEM>.faa
      >rna-XM_034632315.1 gene=gene-LOC117... stem=AMIOTA_COMMUNIS line_no=345
      first word = the mRNA's ID; gene = its Parent; line_no = its line in the GFF
  intermediate_artifacts/proteome-summary.tsv (this repo)   per genome: mRNAs, with CDS, proteins written, flags

Translation by gffread 0.12.7 (biocontainers image), `-y -S`: each mRNA's CDS
pieces joined in order, reverse-complemented on the minus strand, translated
with the standard code; stop codons as '*'. Nothing is filtered -- broken
models are translated and counted in the summary:
  internal_stop  a '*' before the last residue
  no_start_m     does not begin with M
  has_x          contains X (ambiguous codon)

Usage:  python3 build_proteome.py [--jobs N] [--only STEM ...]
"""
import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import time
from multiprocessing import Pool

import config               # config.toml: where the inputs, outputs and tools are

INTERMEDIATES = config.INTERMEDIATES
IMAGE = config.gffread_image()   # the FROM line of the gffread Dockerfile; docker run pulls it
WRAP = 60


def attrs(col9):
    d = {}
    for part in col9.rstrip("\n").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d.setdefault(k, v)
    return d


def scan_gff(path):
    """mRNA ID -> (gene, line_no), and the set of mRNA IDs that have CDS lines."""
    mrna, with_cds = {}, set()
    with open(path) as f:
        for n, line in enumerate(f, 1):
            cols = line.split("\t")
            if len(cols) != 9:
                continue
            if cols[2] == "mRNA":
                a = attrs(cols[8])
                mrna[a.get("ID")] = (a.get("Parent"), n)
            elif cols[2] == "CDS":
                for p in attrs(cols[8]).get("Parent", "").split(","):
                    with_cds.add(p)
    return mrna, with_cds & set(mrna)


def read_fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def build(job):
    stem, gff, asm = job
    t0 = time.time()
    gdir, pdir = config.genome_dir(stem), f"{config.species_dir(stem)}/proteome"
    os.makedirs(pdir, exist_ok=True)
    out_path = f"{pdir}/{stem}.faa"
    tmp = tempfile.mkdtemp(prefix=f"prot_{stem}_", dir=pdir)
    try:
        genome = f"{tmp}/genome.fa"
        with gzip.open(f"{gdir}/{asm}", "rb") as src, open(genome, "wb") as dst:
            shutil.copyfileobj(src, dst, 16 << 20)
        raw = f"{tmp}/raw.faa"
        r = subprocess.run(
            [config.DOCKER, "run", "--rm", "-v", f"{tmp}:/w", "-v", f"{gdir}:/gff:ro", IMAGE,
             "gffread", "-y", "/w/raw.faa", "-S", "-g", "/w/genome.fa", f"/gff/{gff}"],
            capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f"gffread rc={r.returncode}: {r.stderr[-2000:]}")
        mrna, with_cds = scan_gff(f"{gdir}/{gff}")
        n = {"proteins": 0, "internal_stop": 0, "no_start_m": 0, "has_x": 0,
             "not_an_mrna": 0, "aa": 0}
        seen = set()
        part = out_path + ".part"
        with open(part, "w") as out:
            for pid, seq in read_fasta(raw):
                if pid not in mrna:          # gffread also emits other CDS-bearing transcripts
                    n["not_an_mrna"] += 1
                    continue
                gene, line_no = mrna[pid]
                seen.add(pid)
                body = seq[:-1] if seq.endswith("*") else seq
                n["proteins"] += 1
                n["aa"] += len(body)
                n["internal_stop"] += "*" in body
                n["no_start_m"] += not seq.startswith("M")
                n["has_x"] += "X" in seq
                out.write(f">{pid} gene={gene} stem={stem} line_no={line_no}\n")
                for i in range(0, len(seq), WRAP):
                    out.write(seq[i:i + WRAP] + "\n")
        os.replace(part, out_path)
        return {"stem": stem, "assembly": asm, "n_mrna": len(mrna), "n_mrna_with_cds": len(with_cds),
                **n, "missing": len(with_cds - seen), "seconds": round(time.time() - t0)}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=config.RUN["proteome_jobs"])
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    jobs = config.assembly_map()
    if a.only:
        jobs = [j for j in jobs if j[0] in a.only]
    # biggest assemblies first, so the pool does not end on one long job
    jobs.sort(key=lambda j: -os.path.getsize(f"{config.genome_dir(j[0])}/{j[2]}"))
    results, t0 = [], time.time()
    with Pool(a.jobs) as pool:
        for i, res in enumerate(pool.imap_unordered(build, jobs), 1):
            results.append(res)
            print(f"{i:3d}/{len(jobs)} {res['stem']:40s} {res['proteins']:>7,} proteins "
                  f"of {res['n_mrna_with_cds']:>7,} CDS mRNAs  missing {res['missing']}  "
                  f"istop {res['internal_stop']}  {res['seconds']}s", flush=True)
    cols = ["stem", "assembly", "n_mrna", "n_mrna_with_cds", "proteins", "missing",
            "internal_stop", "no_start_m", "has_x", "not_an_mrna", "aa", "seconds"]
    summary = f"{INTERMEDIATES}/proteome-summary.tsv" if not a.only else f"{INTERMEDIATES}/proteome-summary.only.tsv"
    with open(summary, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in sorted(results, key=lambda r: r["stem"]):
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    tot = {c: sum(r[c] for r in results) for c in cols[2:]}
    print(f"done: {len(results)} genomes, {tot['proteins']:,} proteins of {tot['n_mrna_with_cds']:,} "
          f"mRNAs with CDS ({tot['n_mrna']:,} mRNAs); missing {tot['missing']:,}; "
          f"internal stop {tot['internal_stop']:,}; no start M {tot['no_start_m']:,}; "
          f"{tot['aa']:,} aa; {(time.time() - t0) / 60:.1f} min -> {summary}")


if __name__ == "__main__":
    main()
