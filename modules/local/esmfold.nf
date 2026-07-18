process ESMFOLD_FOLD {
    tag "$meta.id"
    label 'gpu'

    container "${ params.mock ?
        ( workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'https://depot.galaxyproject.org/singularity/pandas:1.5.2' : 'quay.io/biocontainers/pandas:1.5.2' ) :
        "${params.sif_dir}/esmfold.sif" }"

    input:
    tuple val(meta), path(scores)
    path pharmcat

    output:
    tuple val(meta), path("structure/structure_impact.tsv"), emit: impact
    tuple val(meta), path("structure"),                      emit: structures, optional: true
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def pc = pharmcat && pharmcat.name != 'NO_FILE' ? "--pharmcat ${pharmcat}" : ''
    """
    esmfold_score.py \\
        --scores ${scores} \\
        ${pc} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        esmfold: ${params.mock ? 'mock' : 'facebook/esmfold_v1'}
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tgene\\thgvsp\\tresidue\\tdelta_plddt\\tverdict\\n' > structure_impact.tsv
    touch versions.yml
    """
}
