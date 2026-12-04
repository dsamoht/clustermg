process COVERM_GENOME {

    label 'process_medium'

    tag "$meta.id"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/coverm:0.7.0--hcb7b614_4' :
        'biocontainers/coverm:0.7.0--hcb7b614_4' }"

    input:
    tuple val(meta), path(bams), path(bais)
    path(mags, stageAs: 'mags/*')

    output:
    tuple val(meta), path("coverm_genome.tsv"), emit: stats
    path "versions.yml"                       , emit: versions

    script:
    // A column is named after its BAM: <library> Mean, <library> Trimmed Mean and so on
    def args = task.ext.args ?: ''
    """
    coverm genome \\
        ${args} \\
        --genome-fasta-directory mags \\
        --genome-fasta-extension fa \\
        --bam-files ${bams} \\
        --threads ${task.cpus} \\
        --output-file coverm_genome.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coverm: \$(coverm --version | sed 's/coverm //')
    END_VERSIONS
    """
}
