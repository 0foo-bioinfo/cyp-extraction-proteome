#!/usr/bin/env python3
"""One GFF per genome of the CYP genes found by hmmsearch (the proteome route).

Files only -- no database:
  genes   intermediate_artifacts/cypome-all_genes.tsv.zst (this repo; one row per CYP gene, from hmmsearch_cyp.py)
  GFFs    <genome_dir>/<gff>  (genome_dir in config.toml, gff from the assembly map)
Output:
  <species_dir>/cypome/<STEM>.gff  (species_dir in config.toml)

For each CYP gene: its gene line and every feature below it (all its mRNAs,
exons, CDS, UTRs ...), copied verbatim, in the source file's order.

Usage:  python3 make_cyp_gff.py [--only STEM ...]
"""
import argparse
import csv
import os
import subprocess

import config               # config.toml: where the inputs, outputs and tools are

INTERMEDIATES = config.INTERMEDIATES
GENES = f"{INTERMEDIATES}/cypome-all_genes.tsv.zst"


def attrs(col9):
    d = {}
    for part in col9.rstrip("\n").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d.setdefault(k, v)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    a_only = ap.parse_args().only
    gffs = {s: gff for s, gff, _ in config.assembly_map()}
    genes = {}
    text = subprocess.run([config.ZSTD, "-dc", GENES], capture_output=True, text=True, check=True).stdout
    for r in csv.DictReader(text.splitlines(), delimiter="\t"):
        genes.setdefault(r["stem"], set()).add(r["gene_id"])
    tot_genes = tot_lines = n_gffs = 0
    problems = []
    for stem in sorted(s for s in genes if not a_only or s in a_only):
        cdir = f"{config.species_dir(stem)}/cypome"
        want = genes[stem]
        path = f"{config.genome_dir(stem)}/{gffs[stem]}"
        # pass 1: every feature ID's parents, so descendants are found whatever the line order
        kids = {}
        with open(path) as f:
            for line in f:
                cols = line.split("\t")
                if len(cols) == 9:
                    a = attrs(cols[8])
                    if a.get("ID"):
                        for p in a.get("Parent", "").split(","):
                            kids.setdefault(p, set()).add(a["ID"])
        keep, todo = set(), list(want)
        while todo:
            x = todo.pop()
            if x not in keep:
                keep.add(x)
                todo.extend(kids.get(x, ()))
        # pass 2: copy the lines
        found, out = set(), []
        with open(path) as f:
            for line in f:
                cols = line.split("\t")
                if len(cols) != 9:
                    continue
                a = attrs(cols[8])
                fid = a.get("ID")
                if fid in want and cols[2] == "gene":
                    found.add(fid)
                elif not (fid in keep and fid not in want) and \
                        not any(p in keep for p in a.get("Parent", "").split(",")):
                    continue
                out.append(line)
        with open(f"{cdir}/{stem}.gff", "w") as f:
            f.write("##gff-version 3\n")
            f.writelines(out)
        if want - found:
            problems.append(f"{stem}: {len(want - found)} genes without a gene line")
        tot_genes += len(found)
        tot_lines += len(out)
        n_gffs += 1
    print(f"{n_gffs} GFFs, {tot_genes:,} genes, {tot_lines:,} lines -> {config.species_dir("<STEM>")}/cypome/")
    print("\n".join(problems) or "every CYP gene found as a gene line")


if __name__ == "__main__":
    main()
