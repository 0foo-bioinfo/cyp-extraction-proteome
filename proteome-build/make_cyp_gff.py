#!/usr/bin/env python3
"""One GFF per genome of the CYP genes found by hmmsearch (the proteome route).

Files only -- no database:
  genes   /bioinformatics/cypome/via-proteome/hmmer-output/genes/<STEM>.tsv  (one row per CYP gene)
  GFFs    /bioinformatics/annotations/gffs/<STEM>_final.gff  (name from /bioinformatics/proteome/assembly_map.tsv)
Output:
  /bioinformatics/cypome/via-proteome/gff/<STEM>.gff

For each CYP gene: its gene line and every feature below it (all its mRNAs,
exons, CDS, UTRs ...), copied verbatim, in the source file's order.

Usage:  python3 make_cyp_gff.py
"""
import csv
import os

BASE = "/bioinformatics/cypome/via-proteome"
GENES = f"{BASE}/hmmer-output/genes"
GFF_DIR = "/bioinformatics/annotations/gffs"
OUT = f"{BASE}/gff"


def attrs(col9):
    d = {}
    for part in col9.rstrip("\n").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d.setdefault(k, v)
    return d


def main():
    os.makedirs(OUT, exist_ok=True)
    gffs = {r["stem"]: r["gff"] for r in csv.DictReader(open("/bioinformatics/proteome/assembly_map.tsv"), delimiter="\t")}
    tot_genes = tot_lines = 0
    problems = []
    for stem in sorted(f[:-4] for f in os.listdir(GENES) if f.endswith(".tsv")):
        want = {r["gene_id"] for r in csv.DictReader(open(f"{GENES}/{stem}.tsv"), delimiter="\t")}
        path = f"{GFF_DIR}/{gffs[stem]}"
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
        with open(f"{OUT}/{stem}.gff", "w") as f:
            f.write("##gff-version 3\n")
            f.writelines(out)
        if want - found:
            problems.append(f"{stem}: {len(want - found)} genes without a gene line")
        tot_genes += len(found)
        tot_lines += len(out)
    print(f"{len(os.listdir(OUT))} GFFs, {tot_genes:,} genes, {tot_lines:,} lines -> {OUT}")
    print("\n".join(problems) or "every CYP gene found as a gene line")


if __name__ == "__main__":
    main()
