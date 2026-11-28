"""Reads config.toml (next to this file) for the scripts. Relative paths are relative to the repo."""
import os
import tomllib

ROOT = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(ROOT, "config.toml"), "rb") as f:
    C = tomllib.load(f)


def path(p):
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


ASSEMBLY_MAP = path(C["inputs"]["assembly_map"])
HMM = path(C["inputs"]["hmm"])
DOCKERFILE = path(C["inputs"]["gffread_dockerfile"])
INTERMEDIATES = path(C["outputs"]["intermediate_artifacts"])
DOCKER, HMMSEARCH, ZSTD = C["tools"]["docker"], C["tools"]["hmmsearch"], C["tools"]["zstd"]
RUN = C["run"]


def genome_dir(stem):
    """Folder with the genome's assembly and GFF."""
    return path(C["inputs"]["genome_dir"].format(stem=stem))


def species_dir(stem):
    """Folder the genome's proteome/ and cypome/ are written to."""
    return path(C["outputs"]["species_dir"].format(stem=stem))


def gffread_image():
    return next(l.split()[1] for l in open(DOCKERFILE) if l.startswith("FROM "))


def assembly_map():
    """[(stem, gff, assembly)] from the assembly map."""
    import csv
    return [(r["stem"], r["gff"], r["assembly"]) for r in csv.DictReader(open(ASSEMBLY_MAP), delimiter="\t")]
