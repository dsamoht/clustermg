//
// Map every read library onto one catalog, and count the RNA on its genes
//

include { BWAMEM2_INDEX         } from '../../../modules/local/bwamem2/index'
include { BWAMEM2_MEM           } from '../../../modules/local/bwamem2/mem'
include { MINIMAP2_ALIGN        } from '../../../modules/local/minimap2/align'
include { MINIMAP2_INDEX        } from '../../../modules/local/minimap2/index'
include { SAMTOOLS_STATS        } from '../../../modules/local/samtools/stats'
include { SUBREAD_FEATURECOUNTS } from '../../../modules/local/subread/featurecounts'

workflow MAP_READS {

    take:
    ch_reads   // channel: [ meta, [ fastq ] ], one entry per read library
    ch_catalog // channel: [ meta, fasta ], nothing is mapped without it
    ch_saf     // channel: [ meta, saf ], the genes of the catalog

    main:
    ch_versions = channel.empty()

    //
    // MODULES: long reads, onto a minimap2 index per preset in use. PacBio reads are taken as HiFi.
    //
    def presets = [ ont: 'map-ont', pacbio: 'map-hifi' ]
    ch_long = ch_reads
        .filter { meta, _reads -> meta.platform != 'illumina' }
        .map { meta, reads -> [ meta + [ preset: presets[meta.platform] ], reads ] }

    MINIMAP2_INDEX(
        ch_long
            .map { meta, _reads -> meta.preset }
            .unique()
            .combine(ch_catalog)
            .map { preset, meta, catalog -> [ meta, preset, catalog ] }
    )
    ch_versions = ch_versions.mix(MINIMAP2_INDEX.out.versions.first())

    MINIMAP2_ALIGN(
        ch_long
            .map { meta, reads -> [ meta.preset, meta, reads ] }
            .combine(MINIMAP2_INDEX.out.index.map { _meta, preset, index -> [ preset, index ] }, by: 0)
            .map { _preset, meta, reads, index -> [ meta, reads, index ] }
    )
    ch_versions = ch_versions.mix(MINIMAP2_ALIGN.out.versions.first())

    //
    // MODULES: Illumina reads, DNA and RNA alike, onto one bwa-mem2 index
    //
    ch_short = ch_reads.filter { meta, _reads -> meta.platform == 'illumina' }

    BWAMEM2_INDEX(
        ch_short.count()
            .filter { n -> n > 0 }
            .combine(ch_catalog)
            .map { _n, meta, catalog -> [ meta, catalog ] }
    )
    ch_versions = ch_versions.mix(BWAMEM2_INDEX.out.versions)

    BWAMEM2_MEM(ch_short.combine(BWAMEM2_INDEX.out.index.map { _meta, index -> index }))
    ch_versions = ch_versions.mix(BWAMEM2_MEM.out.versions.first())

    ch_bams = MINIMAP2_ALIGN.out.bam.mix(BWAMEM2_MEM.out.bam)

    //
    // MODULE: the reads and bases of every library
    //
    SAMTOOLS_STATS(ch_bams)
    ch_versions = ch_versions.mix(SAMTOOLS_STATS.out.versions.first())

    //
    // MODULE: count the RNA on every gene, strand-aware
    //
    SUBREAD_FEATURECOUNTS(
        ch_bams.filter { meta, _bam, _bai -> meta.molecule == 'rna' },
        ch_saf.first()
    )
    ch_versions = ch_versions.mix(SUBREAD_FEATURECOUNTS.out.versions.first())

    // The DNA libraries together, sorted so that the task that takes them keeps its hash
    ch_dna_bams = ch_bams
        .filter { meta, _bam, _bai -> meta.molecule == 'dna' }
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .filter { libraries -> libraries }
        .map { libraries -> [ libraries.collect { lib -> lib[1] }, libraries.collect { lib -> lib[2] } ] }

    emit:
    bams     = ch_bams                          // channel: [ meta, bam, bai ], one entry per read library
    dna_bams = ch_dna_bams                      // channel: [ [ bam ], [ bai ] ], the DNA libraries together
    stats    = SAMTOOLS_STATS.out.stats         // channel: [ meta, stats.txt ], one entry per read library
    counts   = SUBREAD_FEATURECOUNTS.out.counts // channel: [ meta, featureCounts.tsv, summary ], one entry per RNA library
    versions = ch_versions                      // channel: [ versions.yml ]
}
