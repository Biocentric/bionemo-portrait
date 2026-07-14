//
// PGX — Boltz-2 co-fold + binding affinity, with optional DiffDock cross-check.
//

include { BOLTZ2_PGX    } from '../../modules/local/boltz2_pgx'
include { DIFFDOCK_DOCK } from '../../modules/local/diffdock'

workflow PGX {

    take:
    ch_pharmcat   // channel: [ val(meta), path(pharmcat) ]
    ligands       // path (ligand SMILES TSV or NO_FILE)

    main:
    ch_versions = Channel.empty()

    BOLTZ2_PGX(ch_pharmcat, ligands)
    ch_versions = ch_versions.mix(BOLTZ2_PGX.out.versions)

    ch_affinity = BOLTZ2_PGX.out.affinity

    if (params.run_diffdock) {
        // Blind-pose cross-check. DiffDock reads the enzyme structures from its
        // work dir (staged by the Boltz-2 complexes) via --structure-dir '.'.
        DIFFDOCK_DOCK(ch_pharmcat.map { meta, pc -> [ meta, pc, [] ] })
        ch_versions = ch_versions.mix(DIFFDOCK_DOCK.out.versions)
    }

    emit:
    affinity = ch_affinity   // [ meta, affinity.tsv ]
    versions = ch_versions
}
