process INGEST_NORMALISE {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("candidates.tsv"), emit: tsv
    path "candidates.parquet",               emit: parquet, optional: true
    path "versions.yml",                     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    ingest_normalise.py \\
        --vcf ${vcf} \\
        --sample ${meta.id} \\
        --out-prefix candidates

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tchrom\\tpos\\tref\\talt\\tconsequence\\tgene\\thgvsp\\tgnomad_af\\tclnsig\\tvariant_key\\n' > candidates.tsv
    touch versions.yml
    """
}
