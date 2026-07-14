process EVO2_SCORE {
    tag "$meta.id"
    label 'gpu'

    // Custom sm_120 image built from containers/evo2/ (Apptainer .def). Evo 2 is
    // run DIRECTLY from open weights (Vortex), not the 48 GB NIM. In --mock mode
    // the pandas image is enough (no GPU, no evo2), selected via containerOverride.
    container "${ params.mock ?
        ( workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
            'https://depot.galaxyproject.org/singularity/pandas:1.5.2' : 'quay.io/biocontainers/pandas:1.5.2' ) :
        "${params.sif_dir}/evo2.sif" }"

    input:
    tuple val(meta), path(prioritised), path(background)
    path fasta
    path fai

    output:
    tuple val(meta), path("variant_scores.tsv"),      emit: scores
    tuple val(meta), path("vus_triage.tsv"),          emit: vus
    tuple val(meta), path("noncoding_spotlight.tsv"), emit: noncoding
    path "versions.yml",                              emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    evo2_score.py \\
        --prioritised ${prioritised} \\
        --background ${background} \\
        --fasta ${fasta} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        evo2: ${params.mock ? 'mock-surrogate' : params.evo2_model}
    END_VERSIONS
    """

    stub:
    """
    printf 'sample\\tvariant_key\\tgene\\tconsequence\\tclnsig\\tevo2_delta\\tevo2_disruptive_pct\\n' | tee variant_scores.tsv vus_triage.tsv noncoding_spotlight.tsv > /dev/null
    touch versions.yml
    """
}
