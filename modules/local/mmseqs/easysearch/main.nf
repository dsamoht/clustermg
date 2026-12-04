process MMSEQS_EASYSEARCH {

    label 'process_high'

    tag "$meta.id"

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mmseqs2:18.8cc5c--hd6d6fdc_0' :
        'biocontainers/mmseqs2:18.8cc5c--hd6d6fdc_0' }"

    input:
    tuple val(meta), path(queries, stageAs: 'query/*')
    path(targets, stageAs: 'target/*')

    output:
    tuple val(meta), path("*.m8"), emit: hits
    path "versions.yml"          , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Left to itself, MMseqs2 takes as much memory as the whole machine has
    def memory = task.memory ? "--split-memory-limit ${(task.memory.toMega() * 0.8) as int}M" : ''
    """
    mmseqs easy-search \\
        query/* \\
        target/* \\
        ${prefix}.m8 \\
        tmp \\
        --threads ${task.cpus} \\
        ${memory} \\
        --format-output query,target,fident,alnlen,qcov,tcov,evalue,bits \\
        ${args}

    rm -rf tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mmseqs: \$(mmseqs version)
    END_VERSIONS
    """
}
