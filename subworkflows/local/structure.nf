//
// STRUCTURE — ESMFold missense folding, with optional ColabFold escalation.
//

include { ESMFOLD_FOLD   } from '../../modules/local/esmfold'
include { COLABFOLD_FOLD } from '../../modules/local/colabfold'

workflow STRUCTURE {

    take:
    ch_scores     // channel: [ val(meta), path(variant_scores.tsv) ]
    ch_pharmcat   // channel: [ val(meta), path(pharmcat|NO_FILE) ]

    main:
    ch_versions = Channel.empty()

    ESMFOLD_FOLD(ch_scores, ch_pharmcat.map { _meta, pc -> pc })
    ch_versions = ch_versions.mix(ESMFOLD_FOLD.out.versions)

    if (params.run_colabfold) {
        COLABFOLD_FOLD(ESMFOLD_FOLD.out.impact)
        ch_versions = ch_versions.mix(COLABFOLD_FOLD.out.versions)
    }

    emit:
    impact   = ESMFOLD_FOLD.out.impact   // [ meta, structure_impact.tsv ]
    versions = ch_versions
}
