#!/usr/bin/env python3
"""Run the whole pipeline, front to back, with the settings in config.toml.

First checks that everything is there: the tools (docker, hmmsearch, zstd), the
docker daemon, the assembly map, the model, the gffread Dockerfile, and every
genome's assembly and GFF. Then runs:
  1. build_proteome.py   one protein per mRNA, every isoform
  2. hmmsearch_cyp.py    PF00067 search -> the CYP proteins and genes
  3. make_cyp_gff.py     one GFF of CYP genes per genome

Usage:  python3 run_all.py [--only STEM ...] [--check]     (--check: checks only, runs nothing)
"""
import argparse
import os
import shutil
import subprocess
import sys

import config

STEPS = ["build_proteome.py", "hmmsearch_cyp.py", "make_cyp_gff.py"]


def check(only):
    problems = []
    for name in ("docker", "hmmsearch", "zstd"):
        if not shutil.which(config.C["tools"][name]):
            problems.append(f"tool not found: {config.C['tools'][name]} (set [tools] {name} in config.toml)")
    if shutil.which(config.DOCKER) and subprocess.run([config.DOCKER, "info"], capture_output=True).returncode:
        problems.append("docker is installed but its daemon is not reachable (docker info failed)")
    for label, p in (("assembly_map", config.ASSEMBLY_MAP), ("hmm", config.HMM),
                     ("gffread_dockerfile", config.DOCKERFILE)):
        if not os.path.isfile(p):
            problems.append(f"missing {label}: {p}")
    if os.path.isfile(config.ASSEMBLY_MAP):
        genomes = [g for g in config.assembly_map() if not only or g[0] in only]
        if only and len(genomes) < len(only):
            problems.append(f"not in the assembly map: {sorted(set(only) - {g[0] for g in genomes})}")
        for stem, gff, asm in genomes:
            for f in (gff, asm):
                if not os.path.isfile(f"{config.genome_dir(stem)}/{f}"):
                    problems.append(f"{stem}: missing {config.genome_dir(stem)}/{f}")
        print(f"{len(genomes)} genomes in the assembly map")
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--check", action="store_true", help="check the dependencies, run nothing")
    a = ap.parse_args()
    problems = check(a.only)
    if problems:
        print("Not ready:\n  " + "\n  ".join(problems[:50]) +
              (f"\n  ... and {len(problems) - 50} more" if len(problems) > 50 else ""))
        return 1
    print("all dependencies found")
    if a.check:
        return 0
    os.makedirs(config.INTERMEDIATES, exist_ok=True)
    for step in STEPS:
        print(f"\n=== {step}", flush=True)
        cmd = [sys.executable, os.path.join(config.ROOT, step)] + (["--only", *a.only] if a.only else [])
        if subprocess.run(cmd).returncode:
            print(f"{step} failed; stopping")
            return 1
    print("\ndone: the cypome is in", config.species_dir("<STEM>") + "/cypome/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
