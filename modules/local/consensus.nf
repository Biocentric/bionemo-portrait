process CONSENSUS_FUSE {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), path(scores), path(structure)

    output:
    tuple val(meta), path("consensus.tsv"), emit: consensus
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def struct = structure && structure.name != 'NO_FILE' ? "--structure ${structure}" : ''
    """
    consensus_fuse.py \\
        --scores ${scores} \\
        ${struct}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tgene\\thgvsp\\tconsensus_score\\tconsensus_call\\tdisagreement\\n' > consensus.tsv
    touch versions.yml
    """
}
