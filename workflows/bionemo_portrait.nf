/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW: BIONEMO_PORTRAIT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Sequential single-GPU schedule (one heavy model resident at a time):
      ingest → prioritise → Evo2 (1) → ESMFold (2) → ColabFold (3)
             → Boltz-2 (4) → DiffDock (5) → consensus + report (6)
*/

include { samplesheetToList } from 'plugin/nf-schema'

include { SAMTOOLS_FAIDX } from '../modules/nf-core/samtools/faidx/main'
include { INGEST         } from '../subworkflows/local/ingest'
include { EVO2_SCORE     } from '../modules/local/evo2_score'
include { STRUCTURE      } from '../subworkflows/local/structure'
include { PGX            } from '../subworkflows/local/pgx'
include { CONSENSUS_FUSE } from '../modules/local/consensus'
include { BUILD_REPORT   } from '../modules/local/report'

workflow BIONEMO_PORTRAIT {

    main:
    def NO_FILE = file("${projectDir}/assets/NO_FILE")
    ch_versions = Channel.empty()

    // ---- Input samplesheet ------------------------------------------------
    Channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .multiMap { meta, vcf, tbi, pharmcat, _prs ->
            vcf:      [ meta, file(vcf), tbi ? file(tbi) : [] ]
            pharmcat: [ meta, pharmcat ? file(pharmcat) : NO_FILE ]
        }
        .set { ch_input }

    // ---- Reference --------------------------------------------------------
    ch_fasta = Channel.value([ [id: 'reference'], file(params.fasta) ])

    if (params.fai) {
        ch_fai = Channel.value(file(params.fai))
    } else {
        SAMTOOLS_FAIDX(ch_fasta, [ [id: 'reference'], [] ])
        ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions)
        ch_fai = SAMTOOLS_FAIDX.out.fai.map { _meta, f -> f }
    }
    ch_fasta_file = ch_fasta.map { _meta, f -> f }

    // ---- Stage 0: ingest + prioritisation gate ---------------------------
    acmg_panel = file(params.prioritise.acmg_sf_panel, checkIfExists: false)
    pgx_panel  = file(params.prioritise.pgx_core_panel, checkIfExists: false)

    INGEST(ch_input.vcf, ch_fasta, acmg_panel, pgx_panel)
    ch_versions = ch_versions.mix(INGEST.out.versions)

    // ---- Stage 1: Evo 2 variant-effect prediction (centerpiece) ----------
    if (params.run_evo2) {
        ch_evo2_in = INGEST.out.prioritised.join(INGEST.out.background)
        EVO2_SCORE(ch_evo2_in, ch_fasta_file, ch_fai)
        ch_versions = ch_versions.mix(EVO2_SCORE.out.versions)

        ch_scores    = EVO2_SCORE.out.scores
        ch_vus       = EVO2_SCORE.out.vus
        ch_noncoding = EVO2_SCORE.out.noncoding
    } else {
        log.warn 'run_evo2=false — Evo 2 is the centerpiece; downstream stages are limited.'
        ch_scores    = INGEST.out.prioritised
        ch_vus       = INGEST.out.prioritised
        ch_noncoding = INGEST.out.prioritised
    }

    // ---- Stage 2/3: structure (ESMFold + optional ColabFold) -------------
    if (params.run_structure) {
        STRUCTURE(ch_scores, ch_input.pharmcat)
        ch_versions = ch_versions.mix(STRUCTURE.out.versions)
        ch_structure = STRUCTURE.out.impact
    } else {
        ch_structure = ch_scores.map { meta, _s -> [ meta, NO_FILE ] }
    }

    // ---- Stage 4/5: PGx (Boltz-2 affinity + optional DiffDock) -----------
    if (params.run_pgx) {
        ligands = params.ligand_library ? file(params.ligand_library) : NO_FILE
        PGX(ch_input.pharmcat, ligands)
        ch_versions = ch_versions.mix(PGX.out.versions)
        ch_pgx = PGX.out.affinity
    } else {
        ch_pgx = ch_scores.map { meta, _s -> [ meta, NO_FILE ] }
    }

    // ---- Stage 6a: consensus fusion --------------------------------------
    ch_consensus_in = ch_scores.join(ch_structure)
    CONSENSUS_FUSE(ch_consensus_in)
    ch_versions = ch_versions.mix(CONSENSUS_FUSE.out.versions)

    // ---- Stage 6b: report supplement -------------------------------------
    if (params.run_report) {
        ch_report_in = CONSENSUS_FUSE.out.consensus
            .join(ch_vus)
            .join(ch_noncoding)
            .join(ch_structure)
            .join(ch_pgx)
            .join(INGEST.out.summary)
        BUILD_REPORT(ch_report_in)
        ch_versions = ch_versions.mix(BUILD_REPORT.out.versions)
    }

    // ---- Software versions ------------------------------------------------
    ch_versions
        .unique()
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.outdir}/pipeline_info",
            sort: true
        )

    emit:
    consensus = CONSENSUS_FUSE.out.consensus
    versions  = ch_versions
}
