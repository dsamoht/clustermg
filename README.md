[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

```
         __              __
  _____ / /__  __ _____ / /_ ___   _____ ____ ___   ____ _
 / ___// // / / // ___// __// _ \ / ___// __ `__ \ / __ `/
/ /__ / // /_/ /(__  )/ /_ /  __// /   / / / / / // /_/ /
\___//_/ \__,_//____/ \__/ \___//_/   /_/ /_/ /_/ \__, /
                                                 /____/

Dereplicate MAGs and genes from metagenomes

     Github: https://github.com/dsamoht/clustermg
     Version: v2.0.0
```

## tl;dr
```bash
nextflow run dsamoht/clustermg --help # nextflow pulls the repo automatically
```

## How it works
Inputs :
  1) assemblies (fasta) 
  2) corresponding MAGs (fasta or "contig2bin" .txt file). 
  3) MAGs statistics from CheckM2  
  4) (optional) DNA reads 
  5) (optional) RNA reads 

clustermg build: 
- one final set of MAGs, dereplicated with dRep after a CheckM2 quality filter;
- one gene catalog of every gene of every assembly, binned or not, dereplicated with MMseqs2, in which the genes of the final MAGs are only ever represented by a final MAG gene;
- who carries each gene: its MAGs, and its contigs outside the MAGs;
- (optional) features (MAGs, genes) abundance/expression level matrices when reads libraries are provided: every library is mapped on the MAGs and on the gene catalog, separately; 
- (experimental) one DuckDB database and a local application to ease results exploration.

## pipeline overview

```mermaid
flowchart LR
    input[/"assemblies, bins,<br/>CheckM2 reports"/] --> PREPARE_ASSEMBLY["PREPARE_ASSEMBLY<br/>rename contigs"]
    PREPARE_ASSEMBLY --> PYRODIGAL["PYRODIGAL<br/>predict genes"]
    reads[/"read libraries<br/>(optional)"/]

    subgraph MAG_DEREPLICATION
        FILTER_MAGS["FILTER_MAGS<br/>CheckM2 quality"] --> DREP["DREP<br/>95% ANI"] --> MAG_LEVELS["MAG_LEVELS<br/>98% ANI groups"] --> SUMMARIZE_MAGS["SUMMARIZE_MAGS<br/>final MAGs"]
    end

    subgraph GENE_CATALOG
        MMSEQS_EASYCLUSTER_MAG["MMSEQS_EASYCLUSTER_MAG<br/>1. final-MAG genes"] --> MMSEQS_EASYSEARCH["MMSEQS_EASYSEARCH<br/>2. other genes"] --> MMSEQS_EASYCLUSTER_OTHER["MMSEQS_EASYCLUSTER_OTHER<br/>3. genes left over"] --> BUILD_CATALOG["BUILD_CATALOG<br/>gene catalog"]
    end

    subgraph READ_MAPPING
        SORTMERNA["SORTMERNA<br/>remove rRNA"]
        MAP_READS_MAGS["MAP_READS_MAGS<br/>map onto the final MAGs,<br/>count RNA"]
        MAP_READS_GENES["MAP_READS_GENES<br/>map onto the gene catalog,<br/>count RNA"]
        COVERM_GENOME["COVERM_GENOME<br/>DNA on MAGs"]
        COVERM_CONTIG["COVERM_CONTIG<br/>DNA on genes"]
        SORTMERNA --> MAP_READS_MAGS
        SORTMERNA --> MAP_READS_GENES
        MAP_READS_MAGS --> COVERM_GENOME --> AGGREGATE_COUNTS["AGGREGATE_COUNTS<br/>abundance, expression"]
        MAP_READS_GENES --> COVERM_CONTIG --> AGGREGATE_COUNTS
    end

    PREPARE_ASSEMBLY --> FILTER_MAGS
    PYRODIGAL --> MMSEQS_EASYCLUSTER_MAG
    SUMMARIZE_MAGS --> MMSEQS_EASYCLUSTER_MAG
    SUMMARIZE_MAGS --> MAP_READS_MAGS
    BUILD_CATALOG --> MAP_READS_GENES
    reads -. DNA .-> MAP_READS_MAGS
    reads -. DNA .-> MAP_READS_GENES
    reads -. RNA .-> SORTMERNA
    BUILD_CATALOG --> BUILD_DATABASE
    AGGREGATE_COUNTS --> BUILD_DATABASE
    BUILD_DATABASE --> db[("clustermg.duckdb")]
```

## software dependencies

- Nextflow
- a container engine (i.e. docker/singularity) or conda

## documentation

Full documentation: [usage](./docs/usage.md).  
Pipeline outputs: [output](./docs/output.md).  
Why two catalogs, with pros and cons: [design](./docs/design.md).
