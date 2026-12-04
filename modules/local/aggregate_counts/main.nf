process AGGREGATE_COUNTS {

    label 'process_medium'

    tag "$meta.id"

    conda "${moduleDir}/environment.yml"
    container "docker.io/dsamoht/bio-utils@sha256:f0cad0d32d8d8fac7bb971736f158200cf19b4817dd796bd9d76240a054bacf2"

    input:
    tuple val(meta), path(library_sheet)
    path(gene_clusters)
    path(sortmerna_logs, stageAs: 'sortmerna/*')
    path(mag_stats, stageAs: 'mag/stats/*')
    path(mag_coverm, stageAs: 'mag/*')
    path(mag_featurecounts, stageAs: 'mag/featurecounts/*')
    path(gene_stats, stageAs: 'gene/stats/*')
    path(gene_coverm, stageAs: 'gene/*')
    path(gene_featurecounts, stageAs: 'gene/featurecounts/*')

    output:
    tuple val(meta), path("libraries.tsv")          , emit: libraries
    tuple val(meta), path("mag_dna_abundance.tsv")  , emit: mag_dna_abundance
    tuple val(meta), path("mag_gene_expression.tsv"), emit: mag_gene_expression
    tuple val(meta), path("gene_dna_abundance.tsv") , emit: gene_dna_abundance
    tuple val(meta), path("gene_expression.tsv")    , emit: gene_expression
    path "versions.yml"                             , emit: versions

    script:
    // Only the gene catalog's `stats` are always there: CoverM needs a DNA library, featureCounts an
    // RNA library, the SortMeRNA logs the rRNA removal, and the MAG catalog a final MAG
    def sortmerna_args = sortmerna_logs ? '--sortmerna-log sortmerna/*' : ''
    def mag_args = [
        mag_stats         ? '--mag-stats mag/stats/*' : '',
        mag_coverm        ? "--mag-coverm ${mag_coverm}" : '',
        mag_featurecounts ? '--mag-featurecounts mag/featurecounts/*.featureCounts.tsv' : '',
    ].join(' ')
    def gene_args = [
        gene_coverm        ? "--gene-coverm ${gene_coverm}" : '',
        gene_featurecounts ? '--gene-featurecounts gene/featurecounts/*.featureCounts.tsv' : '',
    ].join(' ')
    """
    aggregate_counts.py \\
        --libraries ${library_sheet} \\
        --gene-clusters ${gene_clusters} \\
        ${sortmerna_args} \\
        ${mag_args} \\
        --gene-stats gene/stats/* \\
        ${gene_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
