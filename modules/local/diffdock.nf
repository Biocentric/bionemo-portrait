process DIFFDOCK_DOCK {
    tag "$meta.id"
    label 'gpu'

    container "${ params.mock ?
        ( workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'https://depot.galaxyproject.org/singularity/pandas:1.5.2' : 'quay.io/biocontainers/pandas:1.5.2' ) :
        "${params.sif_dir}/diffdock.sif" }"

    input:
    tuple val(meta), path(pharmcat), path(complexes)

    output:
    tuple val(meta), path("docking/docking.tsv"), emit: docking
    tuple val(meta), path("docking"),             emit: poses, optional: true
    path "versions.yml",                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    diffdock_run.py \\
        --pharmcat ${pharmcat} \\
        --structure-dir . \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diffdock: ${params.mock ? 'mock' : 'DiffDock-sm120'}
    END_VERSIONS
    """

    stub:
    """
    mkdir -p docking
    printf 'gene\\tdrug\\tdiffdock_confidence\\tpose\\n' > docking/docking.tsv
    touch versions.yml
    """
}
