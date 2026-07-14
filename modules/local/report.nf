process BUILD_REPORT {
    tag "$meta.id"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), path(consensus), path(vus), path(noncoding), path(structure), path(pgx), path(summary)

    output:
    tuple val(meta), path("bionemo_report.html"), emit: report
    path "versions.yml",                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def mock = params.mock ? '--mock' : ''
    def st   = structure && structure.name != 'NO_FILE' ? "--structure ${structure}" : '--structure NONE'
    def pg   = pgx && pgx.name != 'NO_FILE' ? "--pgx ${pgx}" : '--pgx NONE'
    """
    build_report.py \\
        --sample ${meta.id} \\
        --consensus ${consensus} \\
        --vus ${vus} \\
        --noncoding ${noncoding} \\
        ${st} \\
        ${pg} \\
        --summary ${summary} \\
        ${mock} \\
        --out bionemo_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo "<html><body>stub</body></html>" > bionemo_report.html
    touch versions.yml
    """
}
