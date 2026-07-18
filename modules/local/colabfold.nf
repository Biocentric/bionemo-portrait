process COLABFOLD_FOLD {
    tag "$meta.id"
    label 'gpu'

    container "${ params.mock ?
        ( workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'https://depot.galaxyproject.org/singularity/pandas:1.5.2' : 'quay.io/biocontainers/pandas:1.5.2' ) :
        "${params.sif_dir}/colabfold.sif" }"

    input:
    tuple val(meta), path(structure_impact)

    output:
    tuple val(meta), path("colabfold/colabfold_impact.tsv"), emit: impact, optional: true
    tuple val(meta), path("colabfold"),                      emit: structures, optional: true
    path "versions.yml",                                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    colabfold_run.py \\
        --impact ${structure_impact} \\
        --top ${params.colabfold_escalate_top} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        colabfold: ${params.mock ? 'mock' : 'localcolabfold'}
    END_VERSIONS
    """

    stub:
    """
    printf 'gene\\thgvsp\\tcolabfold_plddt\\n' > colabfold_impact.tsv
    touch versions.yml
    """
}
