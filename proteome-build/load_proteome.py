#!/usr/bin/env python3
"""Load the proteome and the PF00067 hits into Postgres.

  proteome           one row per protein (mRNA), from /fly-data/<STEM>/proteome/<STEM>.faa
  proteome_cyp       one row per protein that passed hmmsearch PF00067 --cut_ga,
                     from /fly-data/shared/cypome-all_proteins.tsv
  proteome_cyp_gene  view: one row per gene, its best-scoring isoform

References, as in hog_cyp: (file_id, mrna_line_no) and (file_id, gene_line_no)
are lines of `feature`. Tables, not materialized views: the data comes from
files (gffread, hmmsearch), not from a query. Rerun to replace them.

Usage:  python3 load_proteome.py              (both tables)
        python3 load_proteome.py --cyp-only   (proteome_cyp only)
"""
import csv
import glob
import os
import subprocess
import sys

ENV = "/opt/stacks/cyp-postgres/.env"
FLY = "/fly-data"            # one folder per genome: /fly-data/<STEM>/{genome,proteome,cypome}/
SHARED = f"{FLY}/shared"     # assembly_map.tsv, PF00067.hmm, all-genome summaries
HITS = f"{SHARED}/cypome-all_proteins.tsv"


def env():
    e = {}
    for line in open(ENV):
        if "=" in line and not line.startswith("#"):
            k, v = line.rstrip("\n").split("=", 1)
            e[k] = v
    return e


PW = env()["POSTGRES_PASSWORD"]
os.environ["PGPASSWORD"] = PW   # docker exec -e PGPASSWORD passes it on; never in argv


def psql(*args, stdin=None, capture=False):
    cmd = ["docker", "exec", "-i", "-e", "PGPASSWORD", "cyp-postgres",
           "psql", "-U", "postgres", "-d", "cyp", "-X", "-v", "ON_ERROR_STOP=1", *args]
    return subprocess.run(cmd, input=stdin, capture_output=capture, text=True, check=True)


def esc(s):          # COPY text format
    return s.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n")


def proteins():
    for path in sorted(glob.glob(f"{FLY}/*/proteome/*.faa")):
        name, hdr, seq = None, None, []
        with open(path) as f:
            for line in f:
                if line.startswith(">"):
                    if name:
                        yield name, hdr, "".join(seq)
                    hdr = line[1:].rstrip("\n")
                    name, seq = hdr.split()[0], []
                else:
                    seq.append(line.strip())
        if name:
            yield name, hdr, "".join(seq)


SCHEMA = """
DROP VIEW IF EXISTS proteome_cyp_gene;
DROP TABLE IF EXISTS proteome_cyp, proteome;
CREATE TABLE proteome (
    stem           text    NOT NULL,
    mrna_id        text    NOT NULL,
    gene_id        text,
    file_id        integer NOT NULL,   -- (file_id, line_no) -> feature: the mRNA line
    line_no        integer NOT NULL,
    length         integer NOT NULL,   -- residues, not counting a final stop '*'
    internal_stop  boolean NOT NULL,   -- a '*' before the end
    starts_m       boolean NOT NULL,
    has_x          boolean NOT NULL,
    sequence       text    COMPRESSION lz4 NOT NULL
);
"""

INDEXES = """
ALTER TABLE proteome ADD PRIMARY KEY (file_id, line_no);
CREATE INDEX proteome_gene ON proteome (stem, gene_id);
CREATE INDEX proteome_mrna ON proteome (stem, mrna_id);
ANALYZE proteome;
"""

CYP = r"""
CREATE TEMP TABLE hit_raw (
    stem text, mrna_id text, gene_id text, line_no integer, protein_length integer,
    score real, evalue double precision, n_domains integer, best_domain_score real,
    hmm_coverage real, hmm_from integer, hmm_to integer);
\copy hit_raw FROM '/tmp/all_proteins.tsv' WITH (FORMAT csv, DELIMITER E'\t', HEADER true)

ANALYZE hit_raw;
CREATE TABLE proteome_cyp AS
SELECT h.stem, h.mrna_id, h.gene_id,
       p.file_id,
       g.line_no      AS gene_line_no,    -- -> feature (file_id, gene_line_no), the gene line
       h.line_no      AS mrna_line_no,    -- -> feature (file_id, mrna_line_no), the mRNA line
       h.protein_length, h.score, h.evalue, h.n_domains, h.best_domain_score,
       h.hmm_coverage, h.hmm_from, h.hmm_to
FROM hit_raw h
JOIN gff_file s ON s.stem = h.stem
-- each lookup by its index; OFFSET 0 keeps the planner from scanning instead
CROSS JOIN LATERAL (SELECT x.file_id FROM proteome x
                    WHERE x.file_id = s.file_id AND x.line_no = h.line_no AND x.mrna_id = h.mrna_id
                    OFFSET 0) p
LEFT JOIN LATERAL (SELECT f.line_no FROM attribute gi
                   JOIN feature f ON f.file_id = gi.file_id AND f.line_no = gi.line_no AND f.type = 'gene'
                   WHERE gi.file_id = s.file_id AND gi.key = 'ID' AND gi.value = h.gene_id
                   OFFSET 0) g ON true;

ALTER TABLE proteome_cyp ADD PRIMARY KEY (file_id, mrna_line_no);
CREATE INDEX proteome_cyp_gene_idx ON proteome_cyp (stem, gene_id);

-- one row per gene: its best-scoring isoform (ties: longer protein, then file order)
CREATE VIEW proteome_cyp_gene AS
SELECT DISTINCT ON (stem, gene_id) *,
       count(*) OVER (PARTITION BY stem, gene_id) AS n_isoforms_hit
FROM proteome_cyp
ORDER BY stem, gene_id, score DESC, protein_length DESC, mrna_line_no;

GRANT SELECT ON proteome, proteome_cyp, proteome_cyp_gene TO reader;
"""


def main():
    if '--cyp-only' in sys.argv:
        subprocess.run(['docker', 'cp', HITS, 'cyp-postgres:/tmp/all_proteins.tsv'], check=True)
        psql('-q', stdin='DROP VIEW IF EXISTS proteome_cyp_gene; DROP TABLE IF EXISTS proteome_cyp;' + CYP)
        return report()
    stem_fid = dict(line.split("\t") for line in psql(
        "-At", "-F", "\t", "-c", "SELECT stem, file_id FROM gff_file", capture=True).stdout.split("\n") if line)
    psql("-q", stdin=SCHEMA)
    cmd = ["docker", "exec", "-i", "-e", "PGPASSWORD", "cyp-postgres", "psql", "-U", "postgres",
           "-d", "cyp", "-X", "-v", "ON_ERROR_STOP=1", "-c", "\\copy proteome FROM STDIN"]
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, text=True)
    n = 0
    for name, hdr, seq in proteins():
        meta = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t)
        body = seq[:-1] if seq.endswith("*") else seq
        p.stdin.write("\t".join([
            esc(meta["stem"]), esc(name), esc(meta.get("gene", "")) or "\\N",
            stem_fid[meta["stem"]].strip(), meta["line_no"], str(len(body)),
            "t" if "*" in body else "f", "t" if seq.startswith("M") else "f",
            "t" if "X" in seq else "f", esc(seq)]) + "\n")
        n += 1
        if n % 500000 == 0:
            print(f"  {n:,} proteins", flush=True)
    p.stdin.close()
    if p.wait():
        sys.exit("COPY proteome failed")
    print(f"proteome: {n:,} rows copied; indexing", flush=True)
    psql("-q", stdin=INDEXES)
    subprocess.run(["docker", "cp", HITS, "cyp-postgres:/tmp/all_proteins.tsv"], check=True)
    psql("-q", stdin=CYP)
    report()


def report():
    print(psql("-c", """
        SELECT (SELECT count(*) FROM proteome) AS proteome,
               (SELECT count(*) FROM proteome_cyp) AS proteome_cyp,
               (SELECT count(*) FROM proteome_cyp_gene) AS proteome_cyp_genes,
               (SELECT count(*) FROM proteome_cyp WHERE gene_line_no IS NULL) AS cyp_without_gene_line,
               (SELECT count(*) FROM proteome p JOIN feature f USING (file_id, line_no) WHERE f.type <> 'mRNA') AS proteome_ref_not_mrna,
               (SELECT pg_size_pretty(pg_total_relation_size('proteome'))) AS proteome_size
        """, capture=True).stdout)


if __name__ == "__main__":
    main()
