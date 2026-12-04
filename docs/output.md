# dsamoht/clustermg: Output

## Introduction

Every path below is relative to
`--outdir`.

## Pipeline overview

- [MAGs](#mags) — the dereplicated MAG set and the fate of every input MAG
- [Gene catalog](#gene-catalog) — the non-redundant genes and the cluster of every gene
- [Gene predictions](#gene-predictions) — every gene of every assembly
- [Assemblies](#assemblies) — the renamed contigs
- [Read libraries](#read-libraries) — what became of the reads, with `--reads` only
- [Database](#database) — every result in one DuckDB database
- [Pipeline information](#pipeline-information)

### MAGs

<details markdown="1">
<summary>Output files</summary>

- `mags/final/`
  - `<mag_id>.fa`: the final MAGs, one per dRep cluster. Contig headers are the renamed contigs,
    `<name>_<contig>`, the seqids of `genes/gene_catalog.gff`.
- `mags/`
  - `mags_summary.tsv`: every input MAG, one row each, columns in this order:
    - `mag_id`, `assembly`, `original_bin`: the MAG, the assembly it comes from, and its bin file.
    - `n_contigs`, `genome_size`, `n50`: computed from the bin.
    - `completeness`, `contamination`: from the CheckM2 report.
    - `status`: `final`, `redundant` (represented by another MAG of its dRep cluster) or
      `low_quality` (failed the quality filter, never dereplicated).
    - `secondary_cluster`, `representative`, `drep_score`: the dRep cluster, the final MAG that
      represents it, and its dRep score. Empty for `low_quality` MAGs, and every column but
      `representative` is empty when dRep did not run.
    - `fine_cluster`, `fine_representative`: the finer group (`--mag_ani_fine`, 98% by default),
      named `<secondary_cluster>.<n>`, and the MAG that represents it. A MAG dereplicated alone is
      its own representative.
  - `final_contig2mag.tsv`: `contig, mag_id` for every contig of the final MAGs.
  - with `--reads`, the reads mapped on the final MAGs:
    - `mag_dna_abundance.tsv`: final MAG × DNA library: `mag_id, library, covered_fraction, mean,
      trimmed_mean, mean_per_gbp, trimmed_mean_per_gbp`. CoverM depths, the last two divided by the
      gigabases of the library.
    - `mag_gene_expression.tsv`: gene of a final MAG × RNA library: `mag_id, gene, representative,
      library, reads, tpm`. `representative` is the catalog gene it belongs to: its rows tell which
      of its MAGs turns it up or down. TPM is among the genes of the MAG. Rows with no read are left out.
- `mags/drep/`
  - `Cdb.csv`, `Ndb.csv`, `Sdb.csv`, `Wdb.csv`, `Widb.csv`, `genomeInformation.csv`: dRep's
    clusters, secondary (skani) comparisons, scores, winners, winner details and genome
    statistics. Only when dRep ran, i.e. when at least two MAGs passed the filter.

</details>

### Gene catalog

<details markdown="1">
<summary>Output files</summary>

- `genes/`
  - `gene_catalog.faa`, `gene_catalog.fna`, `gene_catalog.gff`: the representative of every gene
    cluster, with Pyrodigal's headers and attributes. A gene id is `<name>_<contig>_<n>`.
  - `gene_clusters.tsv`: every gene of every assembly, one row each, columns in this order:
    - `representative`, `member`: the catalog gene that represents the gene, and the gene.
    - `member_assembly`, `member_contig`, `member_mag`: where the gene comes from; `member_mag` is
      empty for an unbinned contig.
    - `member_mag_status`: `final`, `redundant`, `low_quality` (the status of its MAG, see
      `mags_summary.tsv`) or `unbinned`.
    - `final_mag`: who carries the gene: the final MAG, empty for a contig outside the MAGs. See
      [Who carries a gene](./usage.md#who-carries-a-gene).
    - `step`: `mag_cluster` (a final-MAG gene, clustered with the other final-MAG genes),
      `mag_assigned` (another gene, absorbed by a final-MAG representative) or `de_novo` (a gene no
      final-MAG representative took, clustered with the others left).
  - `gene_catalog_stats.tsv`: number of genes, final-MAG genes, representatives, final-MAG
    representatives, genes absorbed by final-MAG representatives, de novo clusters, final-MAG contigs,
    and final-MAG contigs with at least one gene in the catalog gff.
  - with `--reads`, the reads mapped on the catalog:
    - `gene_dna_abundance.tsv`: catalog gene × DNA library: `representative, library, mean,
      trimmed_mean, mean_per_gbp, trimmed_mean_per_gbp`. Rows with no depth are left out.
    - `gene_expression.tsv`: catalog gene × RNA library: `representative, library, reads, tpm`. Rows
      with no read are left out.

</details>

Every gene of a final MAG has a final-MAG gene as representative: the pipeline stops before publishing
the catalog otherwise. Final-MAG genes can represent each other, so a final-MAG contig can have genes
in `gene_clusters.tsv` that are not in the catalog files. See the forcing rule in
[usage](./usage.md#the-forcing-rule).

### Gene predictions

<details markdown="1">
<summary>Output files</summary>

- `genes/predicted/`
  - `<name>.gff`, `<name>.fna`, `<name>.faa`: Pyrodigal (metagenomic mode) predictions on the
    renamed contigs of each assembly, every gene of `gene_clusters.tsv` included.

</details>

### Assemblies

<details markdown="1">
<summary>Output files</summary>

- `assemblies/`
  - `<name>.contig_names.tsv`: `contig, original_contig, length` for every contig of the assembly.
  - `<name>.contig2mag.tsv`: `contig, mag_id` for every contig of every MAG of the assembly, final
    or not.

</details>

### Read libraries

<details markdown="1">
<summary>Output files</summary>

- `mapping/`, with `--reads` only
  - `libraries.tsv`: `library, sample, molecule, platform, layout, strandedness`, then, in reads (mates
    counted separately): `input_reads` (in its FastQ files), `rrna_reads` (removed by SortMeRNA before
    mapping, RNA only), `library_bases` (bases of the reads left), `mapped_mags` and `mapped_genes`
    (mapped on each catalog), and for RNA `assigned_mags` and `assigned_genes` (fragments on a gene).
- `mapping/mags/` and `mapping/genes/`, with `--save_bams`
  - `<library>.bam`, `<library>.bam.bai`: the library on the final MAGs, only the reads that count, and
    on the gene catalog, every read.

</details>

The counts are next to the MAGs (`mags/`) and the genes (`genes/`). How they are made: see
[Read libraries](./usage.md#read-libraries).

### Database

<details markdown="1">
<summary>Output files</summary>

- `database/`
  - `clustermg.duckdb`: every result, tables for the facts and views for what is derived. See
    [The database](./usage.md#the-database).
  - `parquet/`: every table as Parquet, with `schema.sql` and `load.sql`.
  - `database_checks.tsv`: rows of every table, and the links inside a table that point nowhere
    (`broken:*`, all 0: the run stops otherwise).

</details>

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - `clustermg_software_versions.yml`: versions of every tool that ran.
  - `execution_report_*.html`, `execution_timeline_*.html`, `execution_trace_*.txt`,
    `pipeline_dag_*.html`: Nextflow run reports.

</details>
