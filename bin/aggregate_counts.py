#!/usr/bin/env python3
"""Gather the counts of every read library, mapped onto each of the two catalogs on its own.

The same reads are counted on both: the MAG tables and the gene tables are two views of them, never
to be added up.

    mag_dna_abundance.tsv    final MAG x DNA library: CoverM mean, trimmed mean and covered fraction
    mag_gene_expression.tsv  final-MAG gene x RNA library: fragments, and TPM among the genes of its
                             MAG: a change of the gene, not of the abundance of the MAG
    gene_dna_abundance.tsv   catalog gene x DNA library: CoverM mean and trimmed mean
    gene_expression.tsv      catalog gene x RNA library: fragments, and TPM
    libraries.tsv            every library: its reads, those SortMeRNA removed as rRNA (RNA), its bases,
                             the reads mapped on each catalog and, for RNA, the fragments on a gene

Depths are also divided by the gigabases of the library (`_per_gbp`), to compare libraries. Genes
with nothing in a library have no row for it.
"""

import argparse
import csv
import os
import sys


def parse_args():
    parser = argparse.ArgumentParser(description="gather the counts of every read library.")
    parser.add_argument("--libraries", required=True, help="library, sample, molecule, platform, layout, strandedness.")
    parser.add_argument("--gene-clusters", required=True, help="gene_clusters.tsv written by build_catalog.py.")
    parser.add_argument("--sortmerna-log", nargs="*", default=[], help="SortMeRNA logs of the RNA libraries, <library>.sortmerna.log.")
    for catalog in ("mag", "gene"):
        parser.add_argument(f"--{catalog}-stats", nargs="*", default=[], help=f"samtools stats on the {catalog} catalog, <library>.stats.txt.")
        parser.add_argument(f"--{catalog}-coverm", help=f"CoverM table of the DNA libraries on the {catalog} catalog.")
        parser.add_argument(f"--{catalog}-featurecounts", nargs="*", default=[],
                            help=f"featureCounts tables of the RNA libraries on the {catalog} catalog, <library>.featureCounts.tsv.")
    return parser.parse_args()


def by_library(paths, suffix):
    return {os.path.basename(p).removesuffix(suffix): p for p in paths}


def read_tsv(path):
    with open(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def read_stats(path):
    """the reads that reached the mapper, those it mapped, and their bases, each read counted once"""
    with open(path) as handle:
        summary = dict(line.split("\t")[1:3] for line in handle if line.startswith("SN\t"))
    return [int(summary[key]) for key in ("raw total sequences:", "reads mapped:", "total length:")]


def read_sortmerna_total(path):
    """the reads SortMeRNA was given, mates counted apart"""
    with open(path) as handle:
        for line in handle:
            if line.strip().startswith("Total reads ="):
                return int(line.split("=")[1])
    sys.exit(f"error: {path} has no 'Total reads' line")


def read_coverm(path):
    """(MAG or gene, library, {CoverM method: value}), from columns named `<library> <method>`"""
    with open(path) as handle:
        rows = csv.reader(handle, delimiter="\t")
        columns = [column.split(" ", 1) for column in next(rows)[1:]]
        for row in rows:
            values = {}
            for (library, method), value in zip(columns, row[1:]):
                values.setdefault(library, {})[method] = value
            for library, depth in values.items():
                yield row[0], library, depth


def read_featurecounts(path):
    """(gene, length, fragments) of every gene with at least one"""
    with open(path) as handle:
        rows = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t")
        next(rows)
        return [(row[0], int(row[5]), float(row[6])) for row in rows if float(row[6])]


def tpm(counts):
    total = sum(fragments / length for _gene, length, fragments in counts)
    return [fragments / length / total * 1e6 for _gene, length, fragments in counts]


def assigned(path):
    """the fragments featureCounts assigned to a gene"""
    with open(path + ".summary") as handle:
        return next(line.split("\t")[1].strip() for line in handle if line.startswith("Assigned\t"))


def decimal(value):
    return f"{value:.4f}".rstrip("0").rstrip(".")


def per_gbp(depth, bases):
    """six significant digits: over the gigabases of a library, a depth can be far below 1"""
    return f"{float(depth) / bases * 1e9 if float(depth) else 0:.6g}"


def main():
    args = parse_args()

    libraries = {row["library"]: row for row in read_tsv(args.libraries)}
    stats = {catalog: {library: read_stats(path) for library, path in by_library(paths, ".stats.txt").items()}
             for catalog, paths in (("mag", args.mag_stats), ("gene", args.gene_stats))}
    featurecounts = {"mag": by_library(args.mag_featurecounts, ".featureCounts.tsv"),
                     "gene": by_library(args.gene_featurecounts, ".featureCounts.tsv")}
    sortmerna = by_library(args.sortmerna_log, ".sortmerna.log")

    with open("libraries.tsv", "w") as out:
        out.write("library\tsample\tmolecule\tplatform\tlayout\tstrandedness\tinput_reads\trrna_reads\tlibrary_bases\t"
                  "mapped_mags\tmapped_genes\tassigned_mags\tassigned_genes\n")
        for library, row in sorted(libraries.items()):
            # every read that reached the mapper is in the BAM of the gene catalog, mapped or not: what
            # SortMeRNA was given and did not pass on is rRNA
            reads, mapped_genes, bases = stats["gene"][library]
            total = read_sortmerna_total(sortmerna[library]) if library in sortmerna else reads
            out.write("\t".join(map(str, [
                library, row["sample"], row["molecule"], row["platform"], row["layout"], row["strandedness"],
                total, total - reads if library in sortmerna else "", bases,
                stats["mag"][library][1] if library in stats["mag"] else "", mapped_genes,
                *(assigned(featurecounts[c][library]) if library in featurecounts[c] else "" for c in ("mag", "gene")),
            ])) + "\n")

    # DNA: the depth of every MAG and of every catalog gene
    def depths(depth, library):
        bases = stats["gene"][library][2]
        return [depth["Mean"], depth["Trimmed Mean"], per_gbp(depth["Mean"], bases), per_gbp(depth["Trimmed Mean"], bases)]

    with open("mag_dna_abundance.tsv", "w") as out:
        out.write("mag_id\tlibrary\tcovered_fraction\tmean\ttrimmed_mean\tmean_per_gbp\ttrimmed_mean_per_gbp\n")
        for mag, library, depth in read_coverm(args.mag_coverm) if args.mag_coverm else ():
            out.write("\t".join([mag, library, depth["Covered Fraction"], *depths(depth, library)]) + "\n")
    with open("gene_dna_abundance.tsv", "w") as out:
        out.write("representative\tlibrary\tmean\ttrimmed_mean\tmean_per_gbp\ttrimmed_mean_per_gbp\n")
        for gene, library, depth in read_coverm(args.gene_coverm) if args.gene_coverm else ():
            if float(depth["Mean"]):
                out.write("\t".join([gene, library, *depths(depth, library)]) + "\n")

    # RNA: the fragments on every catalog gene, and on every gene of the final MAGs
    with open("gene_expression.tsv", "w") as out:
        out.write("representative\tlibrary\treads\ttpm\n")
        for library in sorted(featurecounts["gene"]):
            counts = read_featurecounts(featurecounts["gene"][library])
            for (gene, _length, fragments), value in zip(counts, tpm(counts)):
                out.write(f"{gene}\t{library}\t{decimal(fragments)}\t{decimal(value)}\n")

    mag_gene = {}  # gene of a final MAG -> (MAG, catalog gene that represents it)
    if featurecounts["mag"]:
        mag_gene = {row["member"]: (row["member_mag"], row["representative"]) for row in read_tsv(args.gene_clusters)
                    if row["member_mag_status"] == "final"}
    with open("mag_gene_expression.tsv", "w") as out:
        out.write("mag_id\tgene\trepresentative\tlibrary\treads\ttpm\n")
        for library in sorted(featurecounts["mag"]):
            of_mag = {}
            for count in read_featurecounts(featurecounts["mag"][library]):
                of_mag.setdefault(mag_gene[count[0]][0], []).append(count)
            for mag, counts in sorted(of_mag.items()):
                for (gene, _length, fragments), value in zip(counts, tpm(counts)):
                    out.write("\t".join([mag, gene, mag_gene[gene][1], library, decimal(fragments), decimal(value)]) + "\n")


if __name__ == "__main__":
    main()
