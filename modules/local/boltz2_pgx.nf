process BOLTZ2_PGX {
    tag "$meta.id"
    label 'gpu'

    container "${ params.mock ?
        ( workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'https://depot.galaxyproject.org/singularity/pandas:1.5.2' : 'quay.io/biocontainers/pandas:1.5.2' ) :
        "${params.sif_dir}/boltz2.sif" }"

    input:
    tuple val(meta), path(pharmcat)
    path ligands

    output:
    tuple val(meta), path("pgx/affinity.tsv"), emit: affinity
    tuple val(meta), path("pgx"),              emit: complexes, optional: true
    path "versions.yml",                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def lig  = ligands && ligands.name != 'NO_FILE' ? "--ligands ${ligands}" : ''
    """
    boltz2_pgx.py \\
        --pharmcat ${pharmcat} \\
        ${lig} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        boltz2: ${params.mock ? 'mock' : 'boltz-open-MIT'}
    END_VERSIONS
    """

    stub:
    """
    printf 'gene\\tdrug\\tdiplotype\\tphenotype\\twt_affinity\\tvar_affinity\\taffinity_shift\\tbinding_altered\\n' > affinity.tsv
    touch versions.yml
    """
}
