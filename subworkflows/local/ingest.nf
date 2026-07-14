//
// INGEST — normalise (optional), parse annotations, apply the prioritisation gate.
//

include { BCFTOOLS_NORM     } from '../../modules/nf-core/bcftools/norm/main'
include { INGEST_NORMALISE  } from '../../modules/local/ingest_normalise'
include { PRIORITISE        } from '../../modules/local/prioritise'

workflow INGEST {

    take:
    ch_vcf        // channel: [ val(meta), path(vcf), path(tbi) ]
    ch_fasta      // channel: [ val(meta2), path(fasta) ]
    acmg_panel    // path
    pgx_panel     // path

    main:
    ch_versions = Channel.empty()

    // Optional re-normalisation (GenomePortrait already normalises).
    if (params.run_norm) {
        BCFTOOLS_NORM(ch_vcf, ch_fasta)
        ch_for_ingest = BCFTOOLS_NORM.out.vcf
        ch_versions   = ch_versions.mix(BCFTOOLS_NORM.out.versions)
    } else {
        ch_for_ingest = ch_vcf.map { meta, vcf, _tbi -> [ meta, vcf ] }
    }

    INGEST_NORMALISE(ch_for_ingest)
    ch_versions = ch_versions.mix(INGEST_NORMALISE.out.versions)

    PRIORITISE(INGEST_NORMALISE.out.tsv, acmg_panel, pgx_panel)
    ch_versions = ch_versions.mix(PRIORITISE.out.versions)

    emit:
    prioritised = PRIORITISE.out.prioritised   // [ meta, prioritised.tsv ]
    background  = PRIORITISE.out.background     // [ meta, background.tsv ]
    summary     = PRIORITISE.out.summary        // [ meta, summary.json ]
    versions    = ch_versions
}
