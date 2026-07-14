#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Biocentric/bionemo-portrait
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    An AI molecular-mechanism layer for GenomePortrait, running open-weight
    biomolecular foundation models (Evo 2, ESMFold, ColabFold, Boltz-2, DiffDock)
    directly on a single NVIDIA RTX 5070 Ti (16 GB), serially, on-device.

    Github : https://github.com/Biocentric/bionemo-portrait
    Plan   : genomeportrait-bionemo-rtx5070ti-plan
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BIONEMO_PORTRAIT } from './workflows/bionemo_portrait'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:

    // Validate parameters against nextflow_schema.json (nf-schema plugin).
    if (params.validate_params) {
        validateParameters()
    }
    log.info paramsSummaryLog(workflow)

    if (params.help) {
        log.info """
        Biocentric/bionemo-portrait  —  AI mechanism layer for GenomePortrait

        Usage:
          nextflow run Biocentric/bionemo-portrait \\
              --input samplesheet.csv \\
              --fasta GRCh38.fa \\
              --outdir results \\
              -profile singularity

        See docs/usage.md for the full parameter reference.
        """.stripIndent()
        System.exit(0)
    }

    BIONEMO_PORTRAIT()
}
