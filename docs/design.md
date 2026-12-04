# Why two catalogs

clustermg takes several assemblies of the same samples, so the same DNA comes in several copies. Reads
must map to a reference that holds it once, or they split between the copies. So the MAGs are
dereplicated with dRep, the genes with MMseqs2, and every library is mapped on each.

## Pros

1. **No gene is left out.** Every gene of every assembly, binned or not, is in the catalog, or has a
   representative there that is at least 95% identical.
2. **The depth of a gene can be trusted.** On the gene catalog, 98% of genes were within 10% of their true
   depth.
3. **Building both catalogs is common practice.** [ATLAS](https://metagenome-atlas.readthedocs.io/en/latest/usage/output.html)
   also builds and quantifies a MAG catalog and a gene catalog, and
   [nf-core/magmap](https://nf-co.re/magmap/usage) maps metatranscriptomes onto a set of genomes.

## Cons

1. **The RNA of a relative without a MAG counts on the MAG.** Short reads of conserved genes are too alike
   to be told apart. When an equally abundant relative had no MAG, 86–92% of genes were correctly called
   up, down or unchanged, against 98–100% when it had one.
2. **An organism can show up twice.** Unbinned contigs are neither linked to the MAGs nor classified. One from
   the species of a MAG is listed as another carrier of its genes, with nothing to tell.
3. **No depth for whole unbinned contigs**, only for their genes. It is noisier: about ±20% at 10–20×
   coverage, against ±3–10% for a whole contig.
4. **Outside the MAGs, the copies of a gene share one total.** It does not tell which of them is expressed.
5. **Every library is mapped twice**, and the two sets of counts must never be added up.

## Genes are clustered on DNA, not on proteins

Both are done. [ATLAS](https://github.com/metagenome-atlas/atlas/blob/main/workflow/rules/genecatalog.smk)
clusters proteins (90% identity by default), then maps reads on the DNA of the representatives. The
[Global Microbial Gene Catalog](https://link.springer.com/article/10.1038/s41586-021-04233-4) clusters DNA
at 95% identity, as clustermg does.

- **Pro:** reads map on DNA, and two genes can make the same protein with very different DNA. When a copy was
  82% identical to its representative, half of its Illumina reads did not map; at 75%, nearly none did.
- **Con:** the same protein in distant species is several catalog genes. For one number per function, add them
  up with your annotations.

## When to revisit it

- Many abundant species have no MAG: RNA mapped on genes dereplicated at 99% identity gave 98–100% correct
  calls with or without a MAG for the relative.
- The depth of whole unbinned contigs is needed.

The numbers come from small simulations made for this choice in December 2026 (ONT reads 98.5% accurate,
stranded Illumina RNA), not from real data. Their scripts are not in this repository.
