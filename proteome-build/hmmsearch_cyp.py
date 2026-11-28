#!/usr/bin/env python3
"""CYPs from the proteome: hmmsearch PF00067 (Cytochrome P450) over every genome.

Files only -- no database:
  model      /fly-data/shared/PF00067.hmm   (Pfam PF00067.28, 462 positions)
  proteome   /fly-data/<STEM>/proteome/<STEM>.faa  (one protein per mRNA, all isoforms;
             header: >mRNA-ID gene=... stem=... line_no=...)
Output, per genome in /fly-data/<STEM>/cypome/:
  hmmer/<STEM>.domtbl, <STEM>.tbl   raw HMMER tables (--domtblout, --tblout)
  proteins.tsv                      one row per protein (mRNA) that passed
  <STEM>.faa                        those proteins' sequences
  genes.tsv                         one row per gene: its best-scoring isoform
and for all genomes in /fly-data/shared/:
  cypome-summary.tsv                per genome: proteins searched, hits, CYP genes
  cypome-all_proteins.tsv, cypome-all_genes.tsv   every genome together

Threshold: --cut_ga, Pfam's curated gathering threshold (22.8 bits, sequence
and domain). A protein is a hit if it passes; nothing else is filtered.

Per protein:
  score, evalue        full-sequence bit score and E-value (tblout)
  n_domains            domains reported (domtblout rows)
  best_domain_score    the best domain's bit score
  hmm_coverage         fraction of the 462 model positions covered, over all
                       domains (union) -- low = fragment
  protein_length

Usage:  python3 hmmsearch_cyp.py [--jobs N] [--cpu N] [--only STEM ...]
"""
import argparse
import csv
import os
import subprocess
import time
from multiprocessing import Pool

FLY = "/fly-data"            # one folder per genome: /fly-data/<STEM>/{genome,proteome,cypome}/
SHARED = f"{FLY}/shared"     # assembly_map.tsv, PF00067.hmm, all-genome summaries
HMM = f"{SHARED}/PF00067.hmm"
HMM_LEN = 462

PROT_COLS = ["stem", "mrna_id", "gene_id", "line_no", "protein_length", "score", "evalue",
             "n_domains", "best_domain_score", "hmm_coverage", "hmm_from", "hmm_to"]
GENE_COLS = ["stem", "gene_id", "best_mrna_id", "line_no", "n_isoforms_hit", "protein_length",
             "score", "evalue", "best_domain_score", "hmm_coverage"]


def parse_desc(desc):
    d = {}
    for tok in desc.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
    return d


def read_fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, line_hdr, "".join(seq)
                line_hdr = line[1:].rstrip("\n")
                name, seq = line_hdr.split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, line_hdr, "".join(seq)


def search(job):
    stem, cpu = job
    t0 = time.time()
    cdir = f"{FLY}/{stem}/cypome"
    os.makedirs(f"{cdir}/hmmer", exist_ok=True)
    faa = f"{FLY}/{stem}/proteome/{stem}.faa"
    dom, tbl = f"{cdir}/hmmer/{stem}.domtbl", f"{cdir}/hmmer/{stem}.tbl"
    r = subprocess.run(["hmmsearch", "--cut_ga", "--cpu", str(cpu), "--noali",
                        "--domtblout", dom, "--tblout", tbl, "-o", os.devnull, HMM, faa],
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{stem}: hmmsearch rc={r.returncode} {r.stderr[-1000:]}")

    hits = {}
    for line in open(tbl):
        if line.startswith("#"):
            continue
        f = line.split(None, 18)
        hits[f[0]] = {"score": float(f[5]), "evalue": float(f[4]), "desc": f[18].strip() if len(f) > 18 else ""}
    doms = {}
    for line in open(dom):
        if line.startswith("#"):
            continue
        f = line.split(None, 22)
        doms.setdefault(f[0], []).append(
            {"tlen": int(f[2]), "dscore": float(f[13]), "hfrom": int(f[15]), "hto": int(f[16])})

    prot_rows = []
    for pid, h in hits.items():
        d = doms.get(pid, [])
        cov = set()
        for x in d:
            cov.update(range(x["hfrom"], x["hto"] + 1))
        meta = parse_desc(h["desc"])
        prot_rows.append({
            "stem": stem, "mrna_id": pid, "gene_id": meta.get("gene"), "line_no": meta.get("line_no"),
            "protein_length": d[0]["tlen"] if d else None, "score": h["score"], "evalue": h["evalue"],
            "n_domains": len(d), "best_domain_score": max((x["dscore"] for x in d), default=None),
            "hmm_coverage": round(len(cov) / HMM_LEN, 3),
            "hmm_from": min((x["hfrom"] for x in d), default=None),
            "hmm_to": max((x["hto"] for x in d), default=None)})
    prot_rows.sort(key=lambda r: int(r["line_no"] or 0))

    with open(f"{cdir}/proteins.tsv", "w") as f:
        w = csv.DictWriter(f, PROT_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(prot_rows)
    with open(f"{cdir}/{stem}.faa", "w") as f:
        for name, hdr, seq in read_fasta(faa):
            if name in hits:
                f.write(f">{hdr}\n")
                for i in range(0, len(seq), 60):
                    f.write(seq[i:i + 60] + "\n")

    genes = {}
    for r in prot_rows:
        g = genes.setdefault(r["gene_id"], [])
        g.append(r)
    gene_rows = []
    for gid, rs in genes.items():
        best = max(rs, key=lambda r: (r["score"], r["protein_length"] or 0))
        gene_rows.append({"stem": stem, "gene_id": gid, "best_mrna_id": best["mrna_id"],
                          "line_no": best["line_no"], "n_isoforms_hit": len(rs),
                          "protein_length": best["protein_length"], "score": best["score"],
                          "evalue": best["evalue"], "best_domain_score": best["best_domain_score"],
                          "hmm_coverage": best["hmm_coverage"]})
    gene_rows.sort(key=lambda r: int(r["line_no"] or 0))
    with open(f"{cdir}/genes.tsv", "w") as f:
        w = csv.DictWriter(f, GENE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(gene_rows)

    n_searched = sum(1 for line in open(faa) if line.startswith(">"))
    return {"stem": stem, "proteins_searched": n_searched, "protein_hits": len(prot_rows),
            "cyp_genes": len(gene_rows),
            "genes_cov_ge_0.8": sum(1 for r in gene_rows if r["hmm_coverage"] >= 0.8),
            "seconds": round(time.time() - t0)}, prot_rows, gene_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    stems = sorted(s for s in os.listdir(FLY) if os.path.isfile(f"{FLY}/{s}/proteome/{s}.faa"))
    if a.only:
        stems = [s for s in stems if s in a.only]
    stems.sort(key=lambda s: -os.path.getsize(f"{FLY}/{s}/proteome/{s}.faa"))
    summ, allp, allg, t0 = [], [], [], time.time()
    with Pool(a.jobs) as pool:
        for i, (s, p, g) in enumerate(pool.imap_unordered(search, [(s, a.cpu) for s in stems]), 1):
            summ.append(s); allp += p; allg += g
            print(f"{i:3d}/{len(stems)} {s['stem']:40s} {s['protein_hits']:>4} proteins  "
                  f"{s['cyp_genes']:>4} genes  {s['seconds']}s", flush=True)
    suffix = "" if not a.only else ".only"
    cols = ["stem", "proteins_searched", "protein_hits", "cyp_genes", "genes_cov_ge_0.8", "seconds"]
    with open(f"{SHARED}/cypome-summary{suffix}.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in sorted(summ, key=lambda s: s["stem"]):
            f.write("\t".join(str(s[c]) for c in cols) + "\n")
    for name, rows, cols_ in (("all_proteins", allp, PROT_COLS), ("all_genes", allg, GENE_COLS)):
        with open(f"{SHARED}/cypome-{name}{suffix}.tsv", "w") as f:
            w = csv.DictWriter(f, cols_, delimiter="\t")
            w.writeheader()
            w.writerows(sorted(rows, key=lambda r: (r["stem"], int(r["line_no"] or 0))))
    ng = sum(s["cyp_genes"] for s in summ)
    print(f"done: {len(summ)} genomes, {sum(s['proteins_searched'] for s in summ):,} proteins searched, "
          f"{len(allp):,} protein hits, {ng:,} CYP genes = {ng / max(len(summ), 1):.1f} per genome; "
          f"{(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
