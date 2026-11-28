#!/usr/bin/env python3
"""CYPs from the proteome: hmmsearch PF00067 (Cytochrome P450) over every genome.

Files only -- no database:
  model      intermediate_artifacts/PF00067.hmm (this repo)   (Pfam PF00067.28, 462 positions)
  proteome   <species_dir>/proteome/<STEM>.faa  (one protein per mRNA, all isoforms;
             header: >mRNA-ID gene=... stem=... line_no=...)
Output, per genome in <species_dir>/cypome/ (species_dir in config.toml):
  <STEM>.faa                        the sequences of the proteins that passed
and in intermediate_artifacts/ (this repo):
  hmmer/<STEM>.domtbl, <STEM>.tbl   raw HMMER tables (--domtblout, --tblout)
  cypome-summary.tsv                per genome: proteins searched, hits, CYP genes
  cypome-all_proteins.tsv.zst       one row per protein (mRNA) that passed, every genome
  cypome-all_genes.tsv.zst          one row per gene: its best-scoring isoform, every genome
                                    (make_cyp_gff.py reads this)
With --only, those genomes' rows in the tables are replaced; the rest are kept.

Threshold: --cut_ga, Pfam's curated gathering threshold (22.8 bits, sequence
and domain). A protein is a hit if its whole-sequence score passes AND at least
one domain passes on its own (DOM_GA). The second rule (2026-11-28) drops
proteins that pass only by adding up weak partial matches: 12 genes of 27,730,
all fragments of 97-247 aa or weak full-length non-P450s. Nothing else is filtered.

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

import config               # config.toml: where the inputs, outputs and tools are

INTERMEDIATES = config.INTERMEDIATES
HMM = config.HMM
HMM_LEN = 462
DOM_GA = 22.8                # PF00067's domain gathering threshold (GA line of the .hmm)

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


def read_table(path):
    """Rows of a results table (.tsv or .tsv.zst); none if it does not exist yet."""
    if not os.path.exists(path):
        return []
    text = subprocess.run([config.ZSTD, "-dc", path], capture_output=True, text=True, check=True).stdout \
        if path.endswith(".zst") else open(path).read()
    return list(csv.DictReader(text.splitlines(), delimiter="\t"))


def search(job):
    stem, cpu = job
    t0 = time.time()
    cdir = f"{config.species_dir(stem)}/cypome"
    os.makedirs(cdir, exist_ok=True)
    os.makedirs(f"{INTERMEDIATES}/hmmer", exist_ok=True)
    faa = f"{config.species_dir(stem)}/proteome/{stem}.faa"
    dom, tbl = f"{INTERMEDIATES}/hmmer/{stem}.domtbl", f"{INTERMEDIATES}/hmmer/{stem}.tbl"
    r = subprocess.run([config.HMMSEARCH, "--cut_ga", "--cpu", str(cpu), "--noali",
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

    # a hit needs at least one domain at or above the domain threshold
    hits = {pid: h for pid, h in hits.items()
            if any(x["dscore"] >= DOM_GA for x in doms.get(pid, []))}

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

    n_searched = sum(1 for line in open(faa) if line.startswith(">"))
    return {"stem": stem, "proteins_searched": n_searched, "protein_hits": len(prot_rows),
            "cyp_genes": len(gene_rows),
            "genes_cov_ge_0.8": sum(1 for r in gene_rows if r["hmm_coverage"] >= 0.8),
            "seconds": round(time.time() - t0)}, prot_rows, gene_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=config.RUN["hmmsearch_jobs"])
    ap.add_argument("--cpu", type=int, default=config.RUN["hmmsearch_cpu"])
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    stems = sorted(s for s, _, _ in config.assembly_map()
                   if os.path.isfile(f"{config.species_dir(s)}/proteome/{s}.faa"))
    if a.only:
        stems = [s for s in stems if s in a.only]
    stems.sort(key=lambda s: -os.path.getsize(f"{config.species_dir(s)}/proteome/{s}.faa"))
    summ, allp, allg, t0 = [], [], [], time.time()
    with Pool(a.jobs) as pool:
        for i, (s, p, g) in enumerate(pool.imap_unordered(search, [(s, a.cpu) for s in stems]), 1):
            summ.append(s); allp += p; allg += g
            print(f"{i:3d}/{len(stems)} {s['stem']:40s} {s['protein_hits']:>4} proteins  "
                  f"{s['cyp_genes']:>4} genes  {s['seconds']}s", flush=True)
    # the tables; with --only, keep the other genomes' rows from the existing tables
    done = {s["stem"] for s in summ}
    n_run, np_run = sum(s["proteins_searched"] for s in summ), len(allp)
    ng = sum(s["cyp_genes"] for s in summ)
    cols = ["stem", "proteins_searched", "protein_hits", "cyp_genes", "genes_cov_ge_0.8", "seconds"]
    summ += [r for r in read_table(f"{INTERMEDIATES}/cypome-summary.tsv") if r["stem"] not in done]
    with open(f"{INTERMEDIATES}/cypome-summary.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for s in sorted(summ, key=lambda s: s["stem"]):
            f.write("\t".join(str(s[c]) for c in cols) + "\n")
    for name, rows, cols_ in (("all_proteins", allp, PROT_COLS), ("all_genes", allg, GENE_COLS)):
        path = f"{INTERMEDIATES}/cypome-{name}.tsv.zst"
        rows += [r for r in read_table(path) if r["stem"] not in done]
        with open(path[:-4], "w") as f:
            w = csv.DictWriter(f, cols_, delimiter="\t")
            w.writeheader()
            w.writerows(sorted(rows, key=lambda r: (r["stem"], int(r["line_no"] or 0))))
        subprocess.run([config.ZSTD, "-q", "-f", "--rm", "-19", path[:-4]], check=True)
    print(f"done: {len(done)} genomes, {n_run:,} proteins searched, "
          f"{np_run:,} protein hits, {ng:,} CYP genes = {ng / max(len(done), 1):.1f} per genome; "
          f"{(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
