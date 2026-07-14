process PRIORITISE {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), path(candidates)
    path acmg_panel
    path pgx_panel

    output:
    tuple val(meta), path("prioritised.tsv"),            emit: prioritised
    tuple val(meta), path("background.tsv"),             emit: background
    tuple val(meta), path("prioritisation_summary.json"), emit: summary
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def acmg = acmg_panel ? "--acmg-panel ${acmg_panel}" : ''
    def pgx  = pgx_panel  ? "--pgx-panel ${pgx_panel}"   : ''
    """
    prioritise.py \\
        --candidates ${candidates} \\
        --rare-af ${params.gnomad_af_rare} \\
        --common-af ${params.gnomad_af_common} \\
        --max-variants ${params.max_variants} \\
        --n-background ${params.n_background} \\
        ${acmg} ${pgx}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch prioritised.tsv background.tsv prioritisation_summary.json versions.yml
    """
}
