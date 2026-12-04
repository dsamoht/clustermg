#!/usr/bin/env nextflow

include { AGGREGATE_COUNTS             } from '../../modules/local/aggregate_counts'
include { COVERM_CONTIG                } from '../../modules/local/coverm/contig'
include { COVERM_GENOME                } from '../../modules/local/coverm/genome'
include { MAP_READS as MAP_READS_GENES } from '../../subworkflows/local/map_reads'
include { MAP_READS as MAP_READS_MAGS  } from '../../subworkflows/local/map_reads'
include { SORTMERNA                    } from '../../modules/local/sortmerna'
include { SORTMERNA_INDEX              } from '../../modules/local/sortmerna/index'

//
// Every read library is mapped onto each of the two catalogs, on its own:
//
//   - the final MAGs: the depth of every MAG (DNA), and the expression of every one of its genes
//     (RNA), which tells the MAG that turns a gene up or down from the others that carry it;
//   - the gene catalog: the depth (DNA) and the expression (RNA) of every gene, binned or not, all
//     its carriers together.
//
// Both count the same reads, so their counts are never added up.
//
workflow READ_MAPPING {

    take:
    ch_reads          // channel: [ meta, [ fastq ] ], one entry per read library
    ch_mag_catalog    // channel: [ meta, mag_catalog.fna ], none without a final MAG
    ch_mag_saf        // channel: [ meta, mag_catalog.saf ], the genes of the final MAGs
    ch_final_mags     // channel: [ meta, [ final MAG fasta ] ]
    ch_gene_catalog   // channel: [ meta, gene_catalog.fna ]
    ch_gene_saf       // channel: [ meta, gene_catalog.saf ], the genes of the catalog
    ch_gene_clusters  // channel: [ meta, gene_clusters.tsv ]
    ch_rrna_databases // channel: [ rRNA FASTA ], value, empty when the rRNA is not removed

    main:
    ch_versions = channel.empty()

    //
    // MODULES: remove the rRNA reads of the RNA libraries, the index built once for all of them
    //
    ch_dna = ch_reads.filter { meta, _reads -> meta.molecule == 'dna' }
    ch_rna = ch_reads.filter { meta, _reads -> meta.molecule == 'rna' }

    if (params.skip_rrna_removal) {
        ch_rna_to_map = ch_rna
        ch_rrna_logs = channel.empty()
    }
    else {
        SORTMERNA_INDEX(
            ch_rna.count()
                .filter { n -> n > 0 }
                .combine(ch_rrna_databases.map { databases -> [ databases ] })
                .map { _n, databases -> databases }
        )
        ch_versions = ch_versions.mix(SORTMERNA_INDEX.out.versions)

        SORTMERNA(ch_rna, ch_rrna_databases, SORTMERNA_INDEX.out.index.first())
        ch_versions = ch_versions.mix(SORTMERNA.out.versions.first())

        ch_rna_to_map = SORTMERNA.out.reads
        ch_rrna_logs = SORTMERNA.out.log
    }

    ch_to_map = ch_dna.mix(ch_rna_to_map)

    //
    // SUBWORKFLOW and MODULE: the reads on the final MAGs, and the depth of every MAG
    //
    MAP_READS_MAGS(ch_to_map, ch_mag_catalog, ch_mag_saf)
    ch_versions = ch_versions.mix(MAP_READS_MAGS.out.versions)

    COVERM_GENOME(
        MAP_READS_MAGS.out.dna_bams.map { bams, bais -> [ [ id: 'mags' ], bams, bais ] },
        ch_final_mags.map { _meta, mags -> mags }
    )
    ch_versions = ch_versions.mix(COVERM_GENOME.out.versions)

    //
    // SUBWORKFLOW and MODULE: the reads on the gene catalog, and the depth of every gene
    //
    MAP_READS_GENES(ch_to_map, ch_gene_catalog, ch_gene_saf)
    ch_versions = ch_versions.mix(MAP_READS_GENES.out.versions)

    COVERM_CONTIG(MAP_READS_GENES.out.dna_bams.map { bams, bais -> [ [ id: 'genes' ], bams, bais ] })
    ch_versions = ch_versions.mix(COVERM_CONTIG.out.versions)

    //
    // MODULE: gather every count (skipped without a read library)
    //
    ch_library_sheet = ch_reads
        .map { meta, _reads ->
            [ meta.id, meta.sample, meta.molecule, meta.platform, meta.single_end ? 'single' : 'paired', meta.strandedness ?: '' ].join('\t')
        }
        .collectFile(name: 'library_sheet.tsv', seed: 'library\tsample\tmolecule\tplatform\tlayout\tstrandedness', newLine: true, sort: true)
        .map { sheet -> [ [ id: 'counts' ], sheet ] }

    AGGREGATE_COUNTS(
        ch_library_sheet,
        ch_gene_clusters.map { _meta, clusters -> clusters },
        ch_rrna_logs.map { _meta, log -> log }.toSortedList { a, b -> a.name <=> b.name },
        MAP_READS_MAGS.out.stats.map { _meta, stats -> stats }.toSortedList { a, b -> a.name <=> b.name },
        COVERM_GENOME.out.stats.map { _meta, stats -> stats }.ifEmpty([]),
        MAP_READS_MAGS.out.counts
            .flatMap { _meta, table, summary -> [ table, summary ] }
            .toSortedList { a, b -> a.name <=> b.name },
        MAP_READS_GENES.out.stats.map { _meta, stats -> stats }.toSortedList { a, b -> a.name <=> b.name },
        COVERM_CONTIG.out.stats.map { _meta, stats -> stats }.ifEmpty([]),
        MAP_READS_GENES.out.counts
            .flatMap { _meta, table, summary -> [ table, summary ] }
            .toSortedList { a, b -> a.name <=> b.name }
    )
    ch_versions = ch_versions.mix(AGGREGATE_COUNTS.out.versions)

    emit:
    libraries   = AGGREGATE_COUNTS.out.libraries // channel: [ meta, libraries.tsv ]
    mag_counts  = AGGREGATE_COUNTS.out.mag_dna_abundance.mix(AGGREGATE_COUNTS.out.mag_gene_expression)  // channel: [ meta, table of the MAGs ]
    gene_counts = AGGREGATE_COUNTS.out.gene_dna_abundance.mix(AGGREGATE_COUNTS.out.gene_expression)     // channel: [ meta, table of the genes ]
    mag_bams    = MAP_READS_MAGS.out.bams        // channel: [ meta, bam, bai ]
    gene_bams   = MAP_READS_GENES.out.bams       // channel: [ meta, bam, bai ]
    versions    = ch_versions                    // channel: [ versions.yml ]
}
