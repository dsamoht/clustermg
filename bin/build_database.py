#!/usr/bin/env python3
"""Load every result of the run into one DuckDB database.

Tables hold the facts, once each; anything that can be derived is a view, so nothing is stored
twice. Foreign keys between tables are enforced as rows are loaded. The links inside a table
(MAG -> representative, gene -> representative) cannot be: DuckDB checks a foreign key against
the rows already in the table, and a final MAG is its own representative. They are checked
after loading instead, with the counts of every table, in database_checks.tsv, and the run
stops on any row that points nowhere.

    clustermg.duckdb    the database
    parquet/            every table as Parquet, with schema.sql and load.sql to rebuild it
    database_checks.tsv rows per table, and broken links (all 0)

Without read libraries, the count tables are created empty.
"""

import argparse
import csv
import os
import sys

import duckdb

SCHEMA = """
CREATE TABLE assembly (
    assembly_id VARCHAR PRIMARY KEY, kind VARCHAR, source VARCHAR);
CREATE TABLE sample (
    sample_id VARCHAR PRIMARY KEY);
CREATE TABLE assembly_sample (
    assembly_id VARCHAR REFERENCES assembly (assembly_id), sample_id VARCHAR REFERENCES sample (sample_id),
    PRIMARY KEY (assembly_id, sample_id));
CREATE TABLE library (
    library_id VARCHAR PRIMARY KEY, sample_id VARCHAR REFERENCES sample (sample_id), molecule VARCHAR,
    platform VARCHAR, layout VARCHAR, strandedness VARCHAR, input_reads BIGINT, rrna_reads BIGINT,
    library_bases BIGINT, mapped_mags BIGINT, mapped_genes BIGINT, assigned_mags DOUBLE, assigned_genes DOUBLE);
CREATE TABLE mag (
    mag_id VARCHAR PRIMARY KEY, assembly_id VARCHAR REFERENCES assembly (assembly_id), original_bin VARCHAR,
    n_contigs INTEGER, genome_size BIGINT, n50 BIGINT, completeness DOUBLE, contamination DOUBLE,
    status VARCHAR, secondary_cluster VARCHAR, representative VARCHAR, drep_score DOUBLE,
    fine_cluster VARCHAR, fine_representative VARCHAR);
CREATE TABLE contig (
    contig_id VARCHAR PRIMARY KEY, assembly_id VARCHAR REFERENCES assembly (assembly_id),
    original_contig VARCHAR, length BIGINT, mag_id VARCHAR REFERENCES mag (mag_id));
CREATE TABLE gene (
    gene_id VARCHAR PRIMARY KEY, contig_id VARCHAR REFERENCES contig (contig_id), start BIGINT, stop BIGINT,
    strand VARCHAR, partial VARCHAR, representative VARCHAR, step VARCHAR);
CREATE TABLE catalog_sequence (
    gene_id VARCHAR PRIMARY KEY REFERENCES gene (gene_id), protein VARCHAR, nucleotide VARCHAR);
CREATE TABLE mag_dna_profile (
    mag_id VARCHAR REFERENCES mag (mag_id), library_id VARCHAR REFERENCES library (library_id),
    covered_fraction DOUBLE, mean DOUBLE, trimmed_mean DOUBLE, PRIMARY KEY (mag_id, library_id));
CREATE TABLE mag_gene_rna_counts (
    gene_id VARCHAR REFERENCES gene (gene_id), library_id VARCHAR REFERENCES library (library_id),
    reads DOUBLE, PRIMARY KEY (gene_id, library_id));
CREATE TABLE gene_dna_profile (
    gene_id VARCHAR REFERENCES gene (gene_id), library_id VARCHAR REFERENCES library (library_id),
    mean DOUBLE, trimmed_mean DOUBLE, PRIMARY KEY (gene_id, library_id));
CREATE TABLE gene_rna_counts (
    gene_id VARCHAR REFERENCES gene (gene_id), library_id VARCHAR REFERENCES library (library_id),
    reads DOUBLE, PRIMARY KEY (gene_id, library_id));
"""

VIEWS = """
-- The dereplicated MAGs, and the genes of the catalog
CREATE VIEW final_mag AS SELECT * FROM mag WHERE status = 'final';
CREATE VIEW catalog_gene AS
    SELECT g.*, s.protein, s.nucleotide FROM gene g JOIN catalog_sequence s USING (gene_id);

-- Where every gene sits: contig, assembly, MAG, finer group and final MAG
CREATE VIEW gene_context AS
    SELECT g.gene_id, g.representative, g.step, g.contig_id, c.assembly_id, a.kind AS assembly_kind,
           c.mag_id, m.status AS mag_status, m.fine_representative AS fine_group, m.representative AS final_mag
    FROM gene g JOIN contig c USING (contig_id) JOIN assembly a USING (assembly_id)
    LEFT JOIN mag m ON m.mag_id = c.mag_id;

-- Who carries a catalog gene. final_mag is NULL for its copies outside the MAGs.
CREATE VIEW gene_carrier AS
    SELECT representative AS gene_id, final_mag, count(*) AS copies
    FROM gene_context GROUP BY representative, final_mag;

-- DNA: the depth of every final MAG and of every catalog gene, and the same per gigabase of library
CREATE VIEW mag_dna_abundance AS
    SELECT p.*, p.mean / l.library_bases * 1e9 AS mean_per_gbp, p.trimmed_mean / l.library_bases * 1e9 AS trimmed_mean_per_gbp
    FROM mag_dna_profile p JOIN library l USING (library_id);
CREATE VIEW gene_dna_abundance AS
    SELECT p.*, p.mean / l.library_bases * 1e9 AS mean_per_gbp, p.trimmed_mean / l.library_bases * 1e9 AS trimmed_mean_per_gbp
    FROM gene_dna_profile p JOIN library l USING (library_id);
CREATE VIEW gene_dna_depth AS SELECT gene_id, library_id, mean AS depth FROM gene_dna_profile;

-- RNA of every catalog gene, TPM among them all
CREATE VIEW gene_expression AS
    SELECT gene_id, library_id, reads, rpk / SUM(rpk) OVER (PARTITION BY library_id) * 1e6 AS tpm
    FROM (SELECT c.*, c.reads / (g.stop - g.start + 1) AS rpk FROM gene_rna_counts c JOIN gene g USING (gene_id));

-- RNA of every gene of the final MAGs, TPM among the genes of its MAG: it tells the MAG that turns a
-- gene up or down, whatever the abundance of the MAG
CREATE VIEW mag_gene_expression AS
    SELECT mag_id, gene_id, representative, library_id, reads,
           rpk / SUM(rpk) OVER (PARTITION BY mag_id, library_id) * 1e6 AS tpm
    FROM (SELECT c.*, t.mag_id, g.representative, c.reads / (g.stop - g.start + 1) AS rpk
          FROM mag_gene_rna_counts c JOIN gene g USING (gene_id) JOIN contig t USING (contig_id));

-- Expression over gene copy number, for an RNA and a DNA library of the same sample
CREATE VIEW expression_ratio AS
    SELECT e.gene_id, r.sample_id, e.library_id AS rna_library, d.library_id AS dna_library,
           e.tpm, d.depth AS dna_depth, e.tpm / NULLIF(d.depth, 0) AS ratio
    FROM gene_expression e JOIN library r ON r.library_id = e.library_id
    JOIN library l ON l.sample_id = r.sample_id AND l.molecule = 'dna'
    JOIN gene_dna_depth d ON d.gene_id = e.gene_id AND d.library_id = l.library_id;
"""

CHECKS = [
    ("mag.representative", "SELECT count(*) FROM mag m WHERE m.representative IS NOT NULL "
                           "AND m.representative NOT IN (SELECT mag_id FROM mag)"),
    ("mag.fine_representative", "SELECT count(*) FROM mag m WHERE m.fine_representative IS NOT NULL "
                                "AND m.fine_representative NOT IN (SELECT mag_id FROM mag)"),
    ("gene.representative", "SELECT count(*) FROM gene g WHERE g.representative NOT IN (SELECT gene_id FROM gene)"),
    ("catalog_sequence.gene_id",
     "SELECT count(*) FROM (SELECT DISTINCT representative FROM gene) r "
     "WHERE r.representative NOT IN (SELECT gene_id FROM catalog_sequence)"),
]


def parse_args():
    parser = argparse.ArgumentParser(description="load every result of the run into one DuckDB database.")
    parser.add_argument("--assemblies", required=True, help="assemblies.tsv: assembly, kind, samples, source.")
    parser.add_argument("--contig-names", nargs="+", required=True, help="<name>.contig_names.tsv of every assembly.")
    parser.add_argument("--contig2mag", nargs="+", required=True, help="<name>.contig2mag.tsv of every assembly.")
    parser.add_argument("--mags-summary", required=True, help="mags_summary.tsv.")
    parser.add_argument("--gff", nargs="+", required=True, help="predicted genes of every assembly, <name>.gff.")
    parser.add_argument("--gene-clusters", required=True, help="gene_clusters.tsv.")
    parser.add_argument("--catalog-faa", required=True, help="gene_catalog.faa.")
    parser.add_argument("--catalog-fna", required=True, help="gene_catalog.fna.")
    parser.add_argument("--counts", help="directory of the tables written by aggregate_counts.py.")
    return parser.parse_args()


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, header, rows):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join("" if v is None else str(v) for v in row) + "\n")


def fasta(path):
    """yield (id, sequence)"""
    name, seq = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def stage_tables(args, tmp):
    """write the tables that need more than a column mapping as TSVs; return their paths"""
    mag_of = {}
    for path in args.contig2mag:
        for row in read_tsv(path):
            mag_of[row["contig"]] = row["mag_id"]
    contig_rows = []
    for path in sorted(args.contig_names):
        assembly = os.path.basename(path).removesuffix(".contig_names.tsv")
        for row in read_tsv(path):
            contig_rows.append((row["contig"], assembly, row["original_contig"], row["length"], mag_of.get(row["contig"])))
    write_tsv(f"{tmp}/contig.tsv", ["contig_id", "assembly_id", "original_contig", "length", "mag_id"], contig_rows)

    clusters = {row["member"]: (row["representative"], row["step"]) for row in read_tsv(args.gene_clusters)}
    gene_rows = []
    for path in sorted(args.gff):
        with open(path) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                attributes = dict(a.split("=", 1) for a in fields[8].strip(";").split(";") if "=" in a)
                gene = attributes["ID"]
                if gene not in clusters:
                    sys.exit(f"error: gene '{gene}' is in no cluster of gene_clusters.tsv")
                representative, step = clusters[gene]
                gene_rows.append((gene, fields[0], fields[3], fields[4], fields[6], attributes.get("partial"),
                                  representative, step))
    write_tsv(f"{tmp}/gene.tsv", ["gene_id", "contig_id", "start", "stop", "strand", "partial", "representative", "step"],
              gene_rows)

    nucleotide = dict(fasta(args.catalog_fna))
    write_tsv(f"{tmp}/catalog_sequence.tsv", ["gene_id", "protein", "nucleotide"],
              ((gene, protein, nucleotide[gene]) for gene, protein in fasta(args.catalog_faa)))

    assemblies = read_tsv(args.assemblies)
    links = [(row["assembly"], s) for row in assemblies for s in row["samples"].split(";") if s]
    library_samples = []
    if args.counts and os.path.exists(f"{args.counts}/libraries.tsv"):
        library_samples = [row["sample"] for row in read_tsv(f"{args.counts}/libraries.tsv")]
    samples = sorted({s for _, s in links} | set(library_samples))
    write_tsv(f"{tmp}/sample.tsv", ["sample_id"], ((s,) for s in samples))
    write_tsv(f"{tmp}/assembly_sample.tsv", ["assembly_id", "sample_id"], sorted(set(links)))


def load(con, table, path, select):
    """insert the rows of a TSV, every column read as text and cast by `select`"""
    con.execute(f"INSERT INTO {table} SELECT {select} FROM read_csv(?, delim='\\t', header=true, all_varchar=true, "
                f"quote='', escape='')", [path])


def main():
    args = parse_args()
    tmp = "staged"
    os.makedirs(tmp, exist_ok=True)
    stage_tables(args, tmp)

    con = duckdb.connect("clustermg.duckdb")
    con.execute(SCHEMA)
    load(con, "assembly", args.assemblies, "assembly, NULLIF(kind, ''), source")
    load(con, "sample", f"{tmp}/sample.tsv", "sample_id")
    load(con, "assembly_sample", f"{tmp}/assembly_sample.tsv", "assembly_id, sample_id")
    counts = args.counts
    if counts and os.path.exists(f"{counts}/libraries.tsv"):
        load(con, "library", f"{counts}/libraries.tsv",
             "library, sample, molecule, platform, layout, NULLIF(strandedness, ''), input_reads::BIGINT, "
             "NULLIF(rrna_reads, '')::BIGINT, library_bases::BIGINT, NULLIF(mapped_mags, '')::BIGINT, "
             "mapped_genes::BIGINT, NULLIF(assigned_mags, '')::DOUBLE, NULLIF(assigned_genes, '')::DOUBLE")
    load(con, "mag", args.mags_summary,
         "mag_id, assembly, original_bin, n_contigs::INTEGER, genome_size::BIGINT, n50::BIGINT, "
         "completeness::DOUBLE, contamination::DOUBLE, status, NULLIF(secondary_cluster, ''), "
         "NULLIF(representative, ''), NULLIF(drep_score, '')::DOUBLE, NULLIF(fine_cluster, ''), "
         "NULLIF(fine_representative, '')")
    load(con, "contig", f"{tmp}/contig.tsv",
         "contig_id, assembly_id, original_contig, length::BIGINT, NULLIF(mag_id, '')")
    load(con, "gene", f"{tmp}/gene.tsv",
         "gene_id, contig_id, start::BIGINT, stop::BIGINT, strand, NULLIF(partial, ''), representative, step")
    load(con, "catalog_sequence", f"{tmp}/catalog_sequence.tsv", "gene_id, protein, nucleotide")
    if counts and os.path.exists(f"{counts}/libraries.tsv"):
        load(con, "mag_dna_profile", f"{counts}/mag_dna_abundance.tsv",
             "mag_id, library, covered_fraction::DOUBLE, mean::DOUBLE, trimmed_mean::DOUBLE")
        load(con, "mag_gene_rna_counts", f"{counts}/mag_gene_expression.tsv", "gene, library, reads::DOUBLE")
        load(con, "gene_dna_profile", f"{counts}/gene_dna_abundance.tsv",
             "representative, library, mean::DOUBLE, trimmed_mean::DOUBLE")
        load(con, "gene_rna_counts", f"{counts}/gene_expression.tsv", "representative, library, reads::DOUBLE")
    con.execute(VIEWS)

    tables = [row[0] for row in con.execute(
        "SELECT table_name FROM duckdb_tables() ORDER BY table_name").fetchall()]
    broken = [(name, con.execute(query).fetchone()[0]) for name, query in CHECKS]
    with open("database_checks.tsv", "w") as out:
        out.write("check\tvalue\n")
        for table in tables:
            out.write(f"rows:{table}\t{con.execute(f'SELECT count(*) FROM {table}').fetchone()[0]}\n")
        for name, value in broken:
            out.write(f"broken:{name}\t{value}\n")
    if any(value for _, value in broken):
        sys.exit(f"error: links that point nowhere: {', '.join(f'{n} ({v})' for n, v in broken if v)}")

    con.execute("EXPORT DATABASE 'parquet' (FORMAT PARQUET)")
    con.close()


if __name__ == "__main__":
    main()
