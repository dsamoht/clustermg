"""Tests of the helper scripts in bin/, run the way the modules call them.

    pip install pytest
    pytest tests/bin
"""

import csv
import gzip
import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"


def run(script, *args, cwd):
    return subprocess.run(
        [sys.executable, str(BIN / script), *map(str, args)],
        cwd=cwd, capture_output=True, text=True,
    )


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def headers(path):
    return [line[1:].split()[0] for line in Path(path).read_text().splitlines() if line.startswith(">")]


CHECKM_HEADER = ("Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\t"
                 "Coding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\t"
                 "Total_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n")


def checkm_row(name, completeness, contamination):
    return f"{name}\t{completeness}\t{contamination}\tm\t11\t0.9\t4\t300\t8\t0.5\t2\t2\t4\tNone\n"


# ------------------------------------------------------------------------ prepare_assembly

ASSEMBLY = ">c1 flag=1 len=8\nACGTACGT\n>c2 len=4\nGGCC\n>c3\nTTTTAAAA\n"


def prepare(tmp_path, assembly=ASSEMBLY, bins=None, checkm=None, name="S1", assembly_name="asm.fa"):
    write(tmp_path / assembly_name, assembly)
    args = ["--name", name, "--assembly", assembly_name]
    if bins is not None:
        for file_name, text in bins.items():
            write(tmp_path / "bins" / file_name, text)
        (tmp_path / "bins").mkdir(exist_ok=True)
        write(tmp_path / "checkm2.tsv", CHECKM_HEADER + (checkm or ""))
        args += ["--bins", "bins", "--checkm2", "checkm2.tsv"]
    return run("prepare_assembly.py", *args, cwd=tmp_path)


def test_contigs_and_mags_are_renamed(tmp_path):
    result = prepare(tmp_path,
                     bins={"bin.1.fa": ">c1 flag=1 len=8\nACGT\nACGT\n", "S1_bin_002.fasta": ">c3\nTTTTAAAA\n"},
                     checkm=checkm_row("bin.1", 90, 1) + checkm_row("S1_bin_002", 55.5, 4.2))
    assert result.returncode == 0, result.stderr

    assert headers(tmp_path / "S1.contigs.fa") == ["S1_c1", "S1_c2", "S1_c3"]
    assert read_tsv(tmp_path / "S1.contig_names.tsv")[1] == {"contig": "S1_c2", "original_contig": "c2", "length": "4"}
    # a bin already named after its assembly keeps its name, any other gets the prefix
    assert headers(tmp_path / "mags" / "S1_bin.1.fa") == ["S1_c1"]
    assert headers(tmp_path / "mags" / "S1_bin_002.fa") == ["S1_c3"]
    # bins are read in byte order of their file names: "S1_bin_002.fasta" < "bin.1.fa"
    assert [(r["contig"], r["mag_id"]) for r in read_tsv(tmp_path / "S1.contig2mag.tsv")] == [
        ("S1_c3", "S1_bin_002"), ("S1_c1", "S1_bin.1")]
    info = {r["mag_id"]: r for r in read_tsv(tmp_path / "S1.mag_info.tsv")}
    assert info["S1_bin.1"]["original_bin"] == "bin.1.fa"
    assert info["S1_bin.1"]["genome_size"] == "8"
    assert info["S1_bin_002"]["completeness"] == "55.5"
    assert info["S1_bin_002"]["contamination"] == "4.2"


def test_gzipped_assembly_and_bins(tmp_path):
    with gzip.open(tmp_path / "asm.fa.gz", "wt") as f:
        f.write(ASSEMBLY)
    (tmp_path / "bins").mkdir()
    with gzip.open(tmp_path / "bins" / "bin.1.fa.gz", "wt") as f:
        f.write(">c2\nGGCC\n")
    write(tmp_path / "checkm2.tsv", CHECKM_HEADER + checkm_row("bin.1", 90, 1))

    result = run("prepare_assembly.py", "--name", "S1", "--assembly", "asm.fa.gz",
                 "--bins", "bins", "--checkm2", "checkm2.tsv", cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert headers(tmp_path / "mags" / "S1_bin.1.fa") == ["S1_c2"]


def test_assembly_without_bins(tmp_path):
    result = prepare(tmp_path)
    assert result.returncode == 0, result.stderr
    assert headers(tmp_path / "S1.contigs.fa") == ["S1_c1", "S1_c2", "S1_c3"]
    assert read_tsv(tmp_path / "S1.contig2mag.tsv") == []
    assert read_tsv(tmp_path / "S1.mag_info.tsv") == []


def test_bin_contig_case_does_not_matter(tmp_path):
    result = prepare(tmp_path, bins={"b.fa": ">c1\nacgtacgt\n"}, checkm=checkm_row("b", 90, 1))
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("bins, checkm, message", [
    ({"b.fa": ">c9\nACGT\n"}, checkm_row("b", 90, 1), "missing from assembly"),
    ({"b.fa": ">c1\nACGTACGA\n"}, checkm_row("b", 90, 1), "differs from the same contig"),
    ({"b.fa": ">c1\nACGTACGT\n", "d.fa": ">c1\nACGTACGT\n"}, checkm_row("b", 90, 1) + checkm_row("d", 90, 1),
     "is in two bins"),
    ({"b.fa": ">c1\nACGTACGT\n>c1\nACGTACGT\n"}, checkm_row("b", 90, 1), "is listed twice in bin"),
    ({"b.fa": ">c1\nACGTACGT\n"}, checkm_row("other", 90, 1), "no CheckM2 row"),
    ({"notes.txt": "not a bin\n"}, "", "no FASTA file"),
    ({"b.fa": ">c1\nACGTACGT\n", "b.fasta": ">c2\nGGCC\n"}, checkm_row("b", 90, 1), "would both become MAG"),
])
def test_bins_that_do_not_match_their_assembly_are_refused(tmp_path, bins, checkm, message):
    result = prepare(tmp_path, bins=bins, checkm=checkm)
    assert result.returncode != 0
    assert message in result.stderr


def test_protein_assembly_is_refused(tmp_path):
    result = prepare(tmp_path, assembly=">p1\nMKVLAAGIVGLLLAQEFP\n")
    assert result.returncode != 0
    assert "is not DNA" in result.stderr


def test_repeated_contig_name_is_refused(tmp_path):
    result = prepare(tmp_path, assembly=">c1\nACGT\n>c1 again\nGGCC\n")
    assert result.returncode != 0
    assert "appears twice" in result.stderr


# ----------------------------------------------------------------------------- filter_mags

MAG_INFO_HEADER = "mag_id\tassembly\toriginal_bin\tn_contigs\tgenome_size\tn50\tcompleteness\tcontamination\n"


def mag_info(*rows):
    return MAG_INFO_HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows)


def filter_mags(tmp_path, *tables):
    paths = [write(tmp_path / f"t{i}.mag_info.tsv", t).name for i, t in enumerate(tables)]
    return run("filter_mags.py", "--min-completeness", 50, "--max-contamination", 10, "--min-length", 1000,
               *paths, cwd=tmp_path)


def test_filter_keeps_mags_at_the_thresholds(tmp_path):
    result = filter_mags(tmp_path,
                         mag_info(("S1_a", "S1", "a.fa", 1, 1000, 1000, 50, 10),   # exactly at every threshold
                                  ("S1_b", "S1", "b.fa", 1, 999, 999, 90, 1),     # too short
                                  ("S1_c", "S1", "c.fa", 1, 5000, 5000, 49.9, 1)),
                         mag_info(("S2_d", "S2", "d.fa", 1, 5000, 5000, 95, 10.1),
                                  ("S2_e", "S2", "e.fa", 1, 5000, 5000, "", "")))  # not assessed
    assert result.returncode == 0, result.stderr

    assert {r["mag_id"]: r["passes_filter"] for r in read_tsv(tmp_path / "mag_quality.tsv")} == {
        "S1_a": "yes", "S1_b": "no", "S1_c": "no", "S2_d": "no", "S2_e": "no"}
    assert (tmp_path / "passing_mags.txt").read_text() == "S1_a.fa\n"
    assert (tmp_path / "genome_info.csv").read_text() == "genome,completeness,contamination\nS1_a.fa,50,10\n"


def test_filter_refuses_a_mag_id_from_two_assemblies(tmp_path):
    result = filter_mags(tmp_path,
                         mag_info(("X_bin", "X", "bin.fa", 1, 5000, 5000, 90, 1)),
                         mag_info(("X_bin", "X_b", "X_bin.fa", 1, 5000, 5000, 90, 1)))
    assert result.returncode != 0
    assert "comes from assemblies" in result.stderr


# -------------------------------------------------------------------------- summarize_mags

QUALITY_HEADER = MAG_INFO_HEADER.rstrip("\n") + "\tpasses_filter\n"


def summarize(tmp_path, passing, failing=(), drep=None):
    rows = [(m, "S1", f"{m}.fa", 1, 5000, 5000, 90, 1, "yes") for m in passing]
    rows += [(m, "S1", f"{m}.fa", 1, 5000, 5000, 10, 1, "no") for m in failing]
    write(tmp_path / "mag_quality.tsv", QUALITY_HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    write(tmp_path / "S1.contig2mag.tsv",
          "contig\tmag_id\n" + "".join(f"{m}_ctg1\t{m}\n{m}_ctg2\t{m}\n" for m in [*passing, *failing]))
    mags = [write(tmp_path / "mags" / f"{m}.fa", f">{m}_ctg1\nACGT\n>{m}_ctg2\nACGT\n") for m in [*passing, *failing]]
    args = ["--quality", "mag_quality.tsv", "--contig2mag", "S1.contig2mag.tsv",
            "--mags", *[f"mags/{p.name}" for p in mags]]
    if drep:
        clusters, scores, winners = drep
        write(tmp_path / "Cdb.csv", "genome,secondary_cluster,threshold,cluster_method,comparison_algorithm,primary_cluster\n"
              + "".join(f"{g}.fa,{c},0.05,average,skani,{c.split('_')[0]}\n" for g, c in clusters.items()))
        write(tmp_path / "Sdb.csv", "genome,score\n" + "".join(f"{g}.fa,{s}\n" for g, s in scores.items()))
        write(tmp_path / "Wdb.csv", "genome,cluster,score\n" + "".join(f"{g}.fa,{c},{scores[g]}\n" for c, g in winners.items()))
        # one finer group per dRep cluster, represented by its winner
        write(tmp_path / "mag_levels.tsv", "mag_id\tsecondary_cluster\tfine_cluster\tfine_representative\n"
              + "".join(f"{g}\t{c}\t{c}.1\t{winners[c]}\n" for g, c in clusters.items()))
        args += ["--cdb", "Cdb.csv", "--sdb", "Sdb.csv", "--wdb", "Wdb.csv", "--levels", "mag_levels.tsv"]
    return run("summarize_mags.py", *args, cwd=tmp_path)


def test_summary_with_drep_tables(tmp_path):
    result = summarize(tmp_path, passing=["A", "A2", "C"], failing=["B"],
                       drep=({"A": "1_1", "A2": "1_1", "C": "2_1"},
                             {"A": 80.5, "A2": 60.1, "C": 70.0},
                             {"1_1": "A", "2_1": "C"}))
    assert result.returncode == 0, result.stderr

    summary = {r["mag_id"]: r for r in read_tsv(tmp_path / "mags_summary.tsv")}
    assert {m: r["status"] for m, r in summary.items()} == {
        "A": "final", "A2": "redundant", "B": "low_quality", "C": "final"}
    assert summary["A2"]["representative"] == "A"
    assert summary["A2"]["secondary_cluster"] == "1_1"
    assert summary["A2"]["drep_score"] == "60.1"
    assert (summary["A2"]["fine_cluster"], summary["A2"]["fine_representative"]) == ("1_1.1", "A")
    assert summary["B"]["representative"] == ""
    assert summary["B"]["fine_representative"] == ""
    assert [(r["contig"], r["mag_id"]) for r in read_tsv(tmp_path / "final_contig2mag.tsv")] == [
        ("A_ctg1", "A"), ("A_ctg2", "A"), ("C_ctg1", "C"), ("C_ctg2", "C")]
    assert sorted(p.name for p in (tmp_path / "final_mags").iterdir()) == ["A.fa", "C.fa"]
    assert headers(tmp_path / "mag_catalog.fna") == ["A_ctg1", "A_ctg2", "C_ctg1", "C_ctg2"]


def test_summary_without_drep_keeps_the_only_passing_mag(tmp_path):
    result = summarize(tmp_path, passing=["A"], failing=["B"])
    assert result.returncode == 0, result.stderr
    summary = {r["mag_id"]: r for r in read_tsv(tmp_path / "mags_summary.tsv")}
    assert {m: r["status"] for m, r in summary.items()} == {"A": "final", "B": "low_quality"}
    assert (summary["A"]["fine_cluster"], summary["A"]["fine_representative"]) == ("", "A")
    assert sorted(p.name for p in (tmp_path / "final_mags").iterdir()) == ["A.fa"]


def test_summary_without_any_mag(tmp_path):
    write(tmp_path / "mag_quality.tsv", QUALITY_HEADER)
    write(tmp_path / "S1.contig2mag.tsv", "contig\tmag_id\n")
    result = run("summarize_mags.py", "--quality", "mag_quality.tsv", "--contig2mag", "S1.contig2mag.tsv",
                 cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert read_tsv(tmp_path / "mags_summary.tsv") == []
    assert read_tsv(tmp_path / "final_contig2mag.tsv") == []
    assert not (tmp_path / "mag_catalog.fna").exists()


def test_summary_refuses_several_passing_mags_without_drep(tmp_path):
    result = summarize(tmp_path, passing=["A", "C"])
    assert result.returncode != 0
    assert "no dRep table" in result.stderr


def test_summary_refuses_drep_tables_that_disagree_with_the_filter(tmp_path):
    result = summarize(tmp_path, passing=["A", "C"],
                       drep=({"A": "1_1"}, {"A": 80.0}, {"1_1": "A"}))
    assert result.returncode != 0
    assert "dRep clustered" in result.stderr


# ------------------------------------------------------------------------------ mag_levels

NDB_HEADER = "reference,querry,ani,alignment_coverage,primary_cluster\n"


def ndb_rows(primary, ani, coverage=100.0):
    """both directions of every pair in `ani`, plus the self comparisons, as dRep writes them"""
    genomes = sorted({g for pair in ani for g in pair})
    rows = [f"{g}.fa,{g}.fa,1.0,100.0,{primary}\n" for g in genomes]
    for (a, b), value in ani.items():
        rows += [f"{a}.fa,{b}.fa,{value},{coverage},{primary}\n", f"{b}.fa,{a}.fa,{value},{coverage},{primary}\n"]
    return "".join(rows)


def levels(tmp_path, ndb, clusters, scores, fine_ani=0.98, threshold="0.050000000000000044"):
    pytest.importorskip("scipy")
    write(tmp_path / "Ndb.csv", NDB_HEADER + ndb)
    write(tmp_path / "Cdb.csv", "genome,secondary_cluster,threshold,cluster_method,comparison_algorithm,primary_cluster\n"
          + "".join(f"{g}.fa,{c},{threshold},average,skani,{c.split('_')[0]}\n" for g, c in clusters.items()))
    write(tmp_path / "Sdb.csv", "genome,score\n" + "".join(f"{g}.fa,{s}\n" for g, s in scores.items()))
    return run("mag_levels.py", "--ndb", "Ndb.csv", "--cdb", "Cdb.csv", "--sdb", "Sdb.csv",
               "--fine-ani", fine_ani, cwd=tmp_path)


def test_finer_groups_nest_in_drep_clusters(tmp_path):
    # A, A2 and A3 are one species (>= 95%); A3 is a strain of its own below 98%. C is alone.
    ani = {("A", "A2"): 0.99, ("A", "A3"): 0.96, ("A2", "A3"): 0.965}
    result = levels(tmp_path, ndb_rows(1, ani) + "C.fa,C.fa,1.0,100.0,2\n",
                    clusters={"A": "1_1", "A2": "1_1", "A3": "1_1", "C": "2_1"},
                    scores={"A": 70, "A2": 80, "A3": 90, "C": 50})
    assert result.returncode == 0, result.stderr
    rows = {r["mag_id"]: r for r in read_tsv(tmp_path / "mag_levels.tsv")}
    # numbered by the score of their representative: A3 (90) alone, then A2 (80) with A
    assert {m: (r["fine_cluster"], r["fine_representative"]) for m, r in rows.items()} == {
        "A": ("1_1.2", "A2"), "A2": ("1_1.2", "A2"), "A3": ("1_1.1", "A3"), "C": ("2_1.1", "C")}


def test_tree_that_does_not_give_back_drep_clusters_is_refused(tmp_path):
    # 96% is one species, but dRep is said to have kept A and A2 apart
    result = levels(tmp_path, ndb_rows(1, {("A", "A2"): 0.96}),
                    clusters={"A": "1_1", "A2": "1_2"}, scores={"A": 70, "A2": 80})
    assert result.returncode != 0
    assert "does not give back dRep's clusters" in result.stderr


def test_low_coverage_comparisons_are_ignored_as_drep_does(tmp_path):
    # 99% ANI over 0.1% of the genome: at or below -nc, the pair is not the same species
    result = levels(tmp_path, ndb_rows(1, {("A", "A2"): 0.99}, coverage=0.1),
                    clusters={"A": "1_1", "A2": "1_2"}, scores={"A": 70, "A2": 80})
    assert result.returncode == 0, result.stderr
    assert {r["mag_id"]: r["fine_cluster"] for r in read_tsv(tmp_path / "mag_levels.tsv")} == {
        "A": "1_1.1", "A2": "1_2.1"}


def test_finer_level_below_drep_threshold_is_refused(tmp_path):
    result = levels(tmp_path, ndb_rows(1, {("A", "A2"): 0.99}), clusters={"A": "1_1", "A2": "1_1"},
                    scores={"A": 70, "A2": 80}, fine_ani=0.9)
    assert result.returncode != 0
    assert "must be at least as strict" in result.stderr


# ------------------------------------------------------------------------- partition_genes

def test_genes_are_split_on_final_mag_contigs(tmp_path):
    write(tmp_path / "S1.fna", ">S1_k141_1_1 # 1 # 9 # 1 # ID=1_1\nATG\n>S1_k141_1_2 # x\nGCC\nGG\n"
                               ">S1_k141_12_1 # y\nCAG\n")
    write(tmp_path / "final_contig2mag.tsv", "contig\tmag_id\nS1_k141_1\tS1_bin_001\n")
    result = run("partition_genes.py", "--fna", "S1.fna", "--final-contig2mag", "final_contig2mag.tsv",
                 "--prefix", "S1", cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "S1.mag_genes.fna").read_text() == ">S1_k141_1_1 # 1 # 9 # 1 # ID=1_1\nATG\n>S1_k141_1_2 # x\nGCC\nGG\n"
    # k141_12 is not k141_1, even though its name starts with it
    assert headers(tmp_path / "S1.other_genes.fna") == ["S1_k141_12_1"]


# ---------------------------------------------------------------------------- assign_genes

def hit(query, target, fident, bits):
    return f"{query}\t{target}\t{fident}\t100\t1.0\t1.0\t1e-50\t{bits}\n"


def test_genes_join_their_best_representative(tmp_path):
    write(tmp_path / "a.other_genes.fna", ">g1\nATG\n>g2 desc\nGCC\n>g3\nCAG\nCAG\n")
    write(tmp_path / "b.other_genes.fna", ">g4\nCGT\n")
    write(tmp_path / "hits.m8",
          hit("g1", "r_9", 0.97, 200) + hit("g1", "r_2", 0.99, 250)      # higher bitscore wins
          + hit("g2", "r_5", 0.96, 300) + hit("g2", "r_3", 0.98, 300)    # same bitscore: identity
          + hit("g4", "r_12", 0.99, 300) + hit("g4", "r_1", 0.99, 300))  # full tie: smallest id
    result = run("assign_genes.py", "--hits", "hits.m8", "b.other_genes.fna", "a.other_genes.fna", cwd=tmp_path)
    assert result.returncode == 0, result.stderr

    assert (tmp_path / "assigned.tsv").read_text() == "r_2\tg1\nr_3\tg2\nr_1\tg4\n"
    assert (tmp_path / "unassigned.fna").read_text() == ">g3\nCAG\nCAG\n"


def test_without_hits_every_gene_is_unassigned(tmp_path):
    write(tmp_path / "a.other_genes.fna", ">g1\nATG\n")
    result = run("assign_genes.py", "a.other_genes.fna", cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "assigned.tsv").read_text() == ""
    assert (tmp_path / "unassigned.fna").read_text() == ">g1\nATG\n"


def test_hits_for_unknown_genes_are_refused(tmp_path):
    write(tmp_path / "a.other_genes.fna", ">g1\nATG\n")
    write(tmp_path / "hits.m8", hit("ghost", "r_1", 0.99, 100))
    result = run("assign_genes.py", "--hits", "hits.m8", "a.other_genes.fna", cwd=tmp_path)
    assert result.returncode != 0
    assert "absent from the inputs" in result.stderr


# --------------------------------------------------------------------------- build_catalog

# S1_c1 is in final MAG F, S1_c3 in the redundant MAG R, S2_c1 in final MAG G; the rest is unbinned
GENES = {
    "S1": {"S1_c1": ["S1_c1_1", "S1_c1_2"], "S1_c2": ["S1_c2_1"], "S1_c3": ["S1_c3_1"]},
    "S2": {"S2_c1": ["S2_c1_1"], "S2_c2": ["S2_c2_1", "S2_c2_2"]},
}
CONTIG2MAG = {"S1": {"S1_c1": "F", "S1_c3": "R"}, "S2": {"S2_c1": "G"}}
STATUS = {"F": "final", "G": "final", "R": "redundant"}

MAG_CLUSTERS = [("S1_c1_1", "S1_c1_1"), ("S1_c1_1", "S2_c1_1"), ("S1_c1_2", "S1_c1_2")]  # G's gene collapses into F's
ASSIGNED = [("S1_c1_1", "S1_c3_1"), ("S1_c1_2", "S2_c2_1")]
OTHER_CLUSTERS = [("S1_c2_1", "S1_c2_1"), ("S1_c2_1", "S2_c2_2")]


def build(tmp_path, mag_clusters=MAG_CLUSTERS, assigned=ASSIGNED, other_clusters=OTHER_CLUSTERS, genes=GENES):
    for assembly, contigs in genes.items():
        faa = fna = gff = ""
        for contig, contig_genes in contigs.items():
            for i, gene in enumerate(contig_genes):
                faa += f">{gene} # {i * 300 + 1} # {i * 300 + 300} # 1 # ID=x\nMKV\n"
                fna += f">{gene} # {i * 300 + 1} # {i * 300 + 300} # 1 # ID=x\nATGAAAGTG\n"
                gff += f"{contig}\tpyrodigal_v3.7.0\tCDS\t{i * 300 + 1}\t{i * 300 + 300}\t9.9\t+\t0\tID={gene};partial=00;\n"
        write(tmp_path / f"{assembly}.faa", faa)
        write(tmp_path / f"{assembly}.fna", fna)
        write(tmp_path / f"{assembly}.gff", "##gff-version  3\n# Sequence Data: seqnum=1\n" + gff)
        write(tmp_path / f"{assembly}.contig2mag.tsv",
              "contig\tmag_id\n" + "".join(f"{c}\t{m}\n" for c, m in CONTIG2MAG.get(assembly, {}).items()))
    write(tmp_path / "mags_summary.tsv", "mag_id\tstatus\trepresentative\n"
          + "".join(f"{m}\t{s}\t{'F' if s == 'redundant' else m}\n" for m, s in STATUS.items()))

    args = []
    for flag, pairs, name in [("--mag-clusters", mag_clusters, "mag_cluster.tsv"),
                              ("--assigned", assigned, "assigned.tsv"),
                              ("--other-clusters", other_clusters, "other_cluster.tsv")]:
        if pairs is not None:
            write(tmp_path / name, "".join(f"{r}\t{m}\n" for r, m in pairs))
            args += [flag, name]
    args += ["--faa", *[f"{a}.faa" for a in genes], "--fna", *[f"{a}.fna" for a in genes],
             "--gff", *[f"{a}.gff" for a in genes], "--contig2mag", *[f"{a}.contig2mag.tsv" for a in genes],
             "--mags-summary", "mags_summary.tsv"]
    return run("build_catalog.py", *args, cwd=tmp_path)


def test_catalog_holds_one_representative_per_cluster(tmp_path):
    result = build(tmp_path)
    assert result.returncode == 0, result.stderr

    reps = ["S1_c1_1", "S1_c1_2", "S1_c2_1"]
    assert headers(tmp_path / "gene_catalog.faa") == reps
    assert headers(tmp_path / "gene_catalog.fna") == reps
    gff = (tmp_path / "gene_catalog.gff").read_text().splitlines()
    assert gff[0] == "##gff-version 3"
    assert [line.split("\t")[8].split(";")[0] for line in gff[1:]] == [f"ID={r}" for r in reps]

    clusters = {r["member"]: r for r in read_tsv(tmp_path / "gene_clusters.tsv")}
    assert len(clusters) == 7
    assert clusters["S2_c1_1"] == {"representative": "S1_c1_1", "member": "S2_c1_1", "member_assembly": "S2",
                                   "member_contig": "S2_c1", "member_mag": "G", "member_mag_status": "final",
                                   "final_mag": "G", "step": "mag_cluster"}
    assert clusters["S1_c3_1"]["member_mag_status"] == "redundant"
    assert clusters["S1_c3_1"]["step"] == "mag_assigned"
    assert clusters["S2_c2_2"]["member_mag_status"] == "unbinned"
    assert clusters["S2_c2_2"]["step"] == "de_novo"
    # who carries each gene: a final MAG, the one of the dRep cluster for a redundant MAG, none outside the MAGs
    assert {g: clusters[g]["final_mag"] for g in ("S1_c1_1", "S1_c3_1", "S1_c2_1", "S2_c2_1")} == {
        "S1_c1_1": "F", "S1_c3_1": "F", "S1_c2_1": "", "S2_c2_1": ""}
    # a catalog gene is a sequence of its own; the genes of the final MAGs are on their contigs
    assert [tuple(r.values()) for r in read_tsv(tmp_path / "gene_catalog.saf")] == [(r, r, "1", "300", "+") for r in reps]
    assert [tuple(r.values()) for r in read_tsv(tmp_path / "mag_catalog.saf")] == [
        ("S1_c1_1", "S1_c1", "1", "300", "+"), ("S1_c1_2", "S1_c1", "301", "600", "+"), ("S2_c1_1", "S2_c1", "1", "300", "+")]

    stats = {r["metric"]: int(r["value"]) for r in read_tsv(tmp_path / "gene_catalog_stats.tsv")}
    assert stats == {
        "genes": 7,
        "final_mag_genes": 3,
        "representatives": 3,
        "final_mag_representatives": 2,
        "genes_absorbed_by_final_mag_representatives": 2,
        "de_novo_clusters": 1,
        "final_mag_contigs": 2,
        # G's only gene collapsed into F's, so S2_c1 has no gene of its own in the catalog
        "final_mag_contigs_in_catalog_gff": 1,
    }


def test_catalog_without_any_final_mag(tmp_path):
    genes = {"S1": {"S1_c2": ["S1_c2_1", "S1_c2_2"]}}
    result = build(tmp_path, mag_clusters=None, assigned=[], genes=genes,
                   other_clusters=[("S1_c2_1", "S1_c2_1"), ("S1_c2_1", "S1_c2_2")])
    assert result.returncode == 0, result.stderr
    assert headers(tmp_path / "gene_catalog.faa") == ["S1_c2_1"]


def test_final_mag_gene_represented_from_outside_the_final_mags_is_refused(tmp_path):
    # G's gene ends up under an unbinned representative: exactly what the forcing rule forbids
    result = build(tmp_path,
                   mag_clusters=[("S1_c1_1", "S1_c1_1"), ("S1_c1_2", "S1_c1_2")],
                   other_clusters=OTHER_CLUSTERS + [("S1_c2_1", "S2_c1_1")])
    assert result.returncode != 0
    assert "represented by a gene outside the final MAGs" in result.stderr
    assert not (tmp_path / "gene_catalog.faa").exists()


@pytest.mark.parametrize("change, message", [
    (dict(assigned=ASSIGNED + [("S1_c2_1", "S2_c2_2")]), "member of two clusters"),
    (dict(other_clusters=[("S1_c2_1", "S1_c2_1")]), "belong to no cluster"),
    (dict(other_clusters=[("S1_c2_1", "S2_c2_2"), ("S2_c2_2", "S1_c2_1")]), "is itself a member of another cluster"),
    (dict(assigned=ASSIGNED + [("S1_c1_1", "ghost_1")]), "which no assembly predicts"),
])
def test_inconsistent_clusters_are_refused(tmp_path, change, message):
    result = build(tmp_path, **change)
    assert result.returncode != 0
    assert message in result.stderr


def test_gene_predicted_in_two_assemblies_is_refused(tmp_path):
    genes = {"S1": {"X_c1": ["X_c1_1"]}, "S2": {"X_c1": ["X_c1_1"]}}
    result = build(tmp_path, mag_clusters=None, assigned=[], other_clusters=[("X_c1_1", "X_c1_1")], genes=genes)
    assert result.returncode != 0
    assert "is predicted in both" in result.stderr


# ------------------------------------------------------------------------ aggregate_counts

def featurecounts(path, counts, assigned):
    """`counts`: gene -> (length, fragments)"""
    write(path, "# Program:featureCounts v2.1.1\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tr1.bam\n"
          + "".join(f"{g}\tx\t1\t{length}\t+\t{length}\t{n}\n" for g, (length, n) in counts.items()))
    write(Path(f"{path}.summary"), f"Status\tr1.bam\nAssigned\t{assigned}\nUnassigned_NoFeatures\t6\n")


def stats(path, reads, mapped, bases):
    write(path, f"# samtools stats\nSN\traw total sequences:\t{reads}\t# excluding supplementary\n"
                f"SN\treads mapped:\t{mapped}\nSN\ttotal length:\t{bases}\t# ignores clipping\n")


def aggregate(tmp_path, with_mags=True):
    """a DNA library of 2 Gbp and an RNA library; final MAGs A (two genes) and B (one gene, of the cluster of A_1),
    and U_1, the gene of an unbinned contig"""
    write(tmp_path / "libraries.tsv", "library\tsample\tmolecule\tplatform\tlayout\tstrandedness\n"
          "d1\ts1\tdna\tont\tsingle\t\nr1\ts1\trna\tillumina\tpaired\treverse\n")
    write(tmp_path / "gene_clusters.tsv", "representative\tmember\tmember_mag\tmember_mag_status\n"
          "A_1\tA_1\tA\tfinal\nA_1\tB_1\tB\tfinal\nA_2\tA_2\tA\tfinal\nU_1\tU_1\t\tunbinned\n")
    # SortMeRNA was given 130 reads, 30 of them rRNA: 100 reached the mapper
    write(tmp_path / "r1.sortmerna.log", " Results:\n    Total reads = 130\n"
          "    Total reads passing E-value threshold = 30 (23.08)\n")
    stats(tmp_path / "gene" / "d1.stats.txt", 100, 95, 2000000000)
    stats(tmp_path / "gene" / "r1.stats.txt", 100, 90, 15000)
    write(tmp_path / "gene.tsv", "Contig\td1 Mean\td1 Trimmed Mean\nA_1\t6\t5\nA_2\t0\t0\nU_1\t2\t1.6\n")
    featurecounts(tmp_path / "gene" / "r1.featureCounts.tsv", {"A_1": (100, 30), "A_2": (100, 0), "U_1": (300, 10.5)}, 41)
    args = ["--gene-stats", "gene/d1.stats.txt", "gene/r1.stats.txt", "--gene-coverm", "gene.tsv",
            "--gene-featurecounts", "gene/r1.featureCounts.tsv"]
    if with_mags:
        # the BAMs on the MAGs hold the reads that passed the identity filter, and no other
        stats(tmp_path / "mag" / "d1.stats.txt", 60, 60, 1200000000)
        stats(tmp_path / "mag" / "r1.stats.txt", 80, 80, 12000)
        write(tmp_path / "mag.tsv", "Genome\td1 Mean\td1 Trimmed Mean\td1 Covered Fraction\nA\t5.0\t4.5\t0.8\nB\t0\t0\t0\n")
        featurecounts(tmp_path / "mag" / "r1.featureCounts.tsv", {"A_1": (100, 10), "A_2": (200, 20), "B_1": (100, 1)}, 31)
        args += ["--mag-stats", "mag/d1.stats.txt", "mag/r1.stats.txt", "--mag-coverm", "mag.tsv",
                 "--mag-featurecounts", "mag/r1.featureCounts.tsv"]
    return run("aggregate_counts.py", "--libraries", "libraries.tsv", "--gene-clusters", "gene_clusters.tsv",
               "--sortmerna-log", "r1.sortmerna.log", *args, cwd=tmp_path)


def test_reads_are_counted_on_each_catalog(tmp_path):
    result = aggregate(tmp_path)
    assert result.returncode == 0, result.stderr

    libraries = {r["library"]: r for r in read_tsv(tmp_path / "libraries.tsv")}
    counted = ["input_reads", "rrna_reads", "library_bases", "mapped_mags", "mapped_genes", "assigned_mags", "assigned_genes"]
    assert [libraries["d1"][c] for c in counted] == ["100", "", "2000000000", "60", "95", "", ""]
    assert [libraries["r1"][c] for c in counted] == ["130", "30", "15000", "80", "90", "31", "41"]

    # DNA: every MAG has a row, a gene only where it has some depth. Per Gbp of the whole library: 2 Gbp.
    assert [tuple(r.values()) for r in read_tsv(tmp_path / "mag_dna_abundance.tsv")] == [
        ("A", "d1", "0.8", "5.0", "4.5", "2.5", "2.25"), ("B", "d1", "0", "0", "0", "0", "0")]
    assert [tuple(r.values()) for r in read_tsv(tmp_path / "gene_dna_abundance.tsv")] == [
        ("A_1", "d1", "6", "5", "3", "2.5"), ("U_1", "d1", "2", "1.6", "1", "0.8")]

    # RNA: TPM among all the genes of the catalog, and among those of each MAG: A_1 and A_2 are as
    # expressed in A, and B_1 is all there is in B, however little
    assert {r["representative"]: (r["reads"], round(float(r["tpm"]))) for r in read_tsv(tmp_path / "gene_expression.tsv")} == {
        "A_1": ("30", 895522), "U_1": ("10.5", 104478)}
    assert [(r["mag_id"], r["gene"], r["representative"], r["reads"], r["tpm"])
            for r in read_tsv(tmp_path / "mag_gene_expression.tsv")] == [
        ("A", "A_1", "A_1", "10", "500000"), ("A", "A_2", "A_2", "20", "500000"), ("B", "B_1", "A_1", "1", "1000000")]


def test_reads_are_counted_on_the_genes_alone_without_a_final_mag(tmp_path):
    result = aggregate(tmp_path, with_mags=False)
    assert result.returncode == 0, result.stderr
    assert read_tsv(tmp_path / "mag_dna_abundance.tsv") == read_tsv(tmp_path / "mag_gene_expression.tsv") == []
    assert len(read_tsv(tmp_path / "gene_expression.tsv")) == 2
    assert [r["mapped_mags"] for r in read_tsv(tmp_path / "libraries.tsv")] == ["", ""]


# -------------------------------------------------------------------------- build_database

def test_database_holds_every_table_and_derives_the_rest(tmp_path):
    duckdb = pytest.importorskip("duckdb")
    aggregate(tmp_path)
    tables = ("libraries", "mag_dna_abundance", "mag_gene_expression", "gene_dna_abundance", "gene_expression")
    for name in tables:
        write(tmp_path / "counts" / f"{name}.tsv", (tmp_path / f"{name}.tsv").read_text())
    write(tmp_path / "assemblies.tsv", "assembly\tkind\tsamples\tsource\nS1\tsingle\ts1\ta.fa\nS2\tco\ts1;s2\tb.fa\n")
    write(tmp_path / "S1.contig_names.tsv", "contig\toriginal_contig\tlength\nA\tc1\t900\nU\tu1\t1000\n")
    write(tmp_path / "S2.contig_names.tsv", "contig\toriginal_contig\tlength\nB\tc1\t200\n")
    write(tmp_path / "S.contig2mag.tsv", "contig\tmag_id\nA\tA\nB\tB\n")
    write(tmp_path / "mags_summary.tsv",
          "mag_id\tassembly\toriginal_bin\tn_contigs\tgenome_size\tn50\tcompleteness\tcontamination\tstatus\t"
          "secondary_cluster\trepresentative\tdrep_score\tfine_cluster\tfine_representative\n"
          "A\tS1\ta.fa\t1\t900\t900\t90\t1\tfinal\t1_1\tA\t80\t1_1.1\tA\n"
          "B\tS2\tb.fa\t1\t200\t200\t80\t2\tfinal\t2_1\tB\t60\t2_1.1\tB\n")
    cds = "{0}\tp\tCDS\t{2}\t{3}\t.\t+\t0\tID={1};partial=00\n".format
    write(tmp_path / "S1.gff", "##gff-version 3\n" + cds("A", "A_1", 1, 100) + cds("A", "A_2", 201, 400) + cds("U", "U_1", 1, 300))
    write(tmp_path / "S2.gff", "##gff-version 3\n" + cds("B", "B_1", 1, 100))
    write(tmp_path / "clusters.tsv", "representative\tmember\tstep\nA_1\tA_1\tmag_cluster\nA_1\tB_1\tmag_cluster\n"
          "A_2\tA_2\tmag_cluster\nU_1\tU_1\tde_novo\n")
    write(tmp_path / "catalog.faa", ">A_1\nMK*\n>A_2\nML*\n>U_1\nMV*\n")
    write(tmp_path / "catalog.fna", ">A_1\nATGAAA\n>A_2\nATGTTA\n>U_1\nATGGTT\n")
    result = run("build_database.py", "--assemblies", "assemblies.tsv",
                 "--contig-names", "S1.contig_names.tsv", "S2.contig_names.tsv",
                 "--contig2mag", "S.contig2mag.tsv", "--mags-summary", "mags_summary.tsv", "--gff", "S1.gff", "S2.gff",
                 "--gene-clusters", "clusters.tsv", "--catalog-faa", "catalog.faa", "--catalog-fna", "catalog.fna",
                 "--counts", "counts", cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    checks = {r["check"]: r["value"] for r in read_tsv(tmp_path / "database_checks.tsv")}
    assert all(v == "0" for k, v in checks.items() if k.startswith("broken:"))
    assert checks["rows:gene"] == "4" and checks["rows:sample"] == "2" and checks["rows:assembly_sample"] == "3"

    con = duckdb.connect(str(tmp_path / "clustermg.duckdb"), read_only=True)

    def query(sql):
        return sorted(con.execute(sql).fetchall(), key=str)

    # who carries each gene of the catalog
    assert query("SELECT * FROM gene_carrier") == sorted([
        ("A_1", "A", 1), ("A_1", "B", 1), ("A_2", "A", 1), ("U_1", None, 1)], key=str)

    # what the views derive from the raw tables is what aggregate_counts.py wrote
    for view, key, columns in (
            ("mag_dna_abundance", "mag_id", ["mean_per_gbp", "trimmed_mean_per_gbp"]),
            ("gene_dna_abundance", "representative", ["mean_per_gbp", "trimmed_mean_per_gbp"]),
            ("gene_expression", "representative", ["reads", "tpm"]),
            ("mag_gene_expression", "gene", ["reads", "tpm"])):
        expected = {(r[key], r["library"]): [float(r[c]) for c in columns] for r in read_tsv(tmp_path / f"{view}.tsv")}
        found = {(r[0], r[1]): list(r[2:]) for r in query(
            f"SELECT {'mag_id' if key == 'mag_id' else 'gene_id'}, library_id, {', '.join(columns)} FROM {view}")}
        assert found.keys() == expected.keys() and expected, view
        assert all(found[k] == pytest.approx(expected[k], abs=1e-3) for k in expected), view
    assert (tmp_path / "parquet" / "schema.sql").exists()
