#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { RMATS_SASHIMIPLOT } from './modules/rmats2sashimiplot'

//params.rmats_dir = "/Resultados_objetivo1/rMATS_out/"
//params.genes_of_interest = "ATRX,NCOR1,PTP4A3,E2F3,HIPK2,KAT6A"

// Define results directory with timestamp
//def timestamp = new Date().format('yyyyMMdd_HHmmss')
//params.results_dir = "${params.outdir}/analysis_${timestamp}"

def validateParams() {
    def required = ['bam1', 'outdir', 'bam2', 'reference_level', 'target_level', 'grouping_file', 'genes_of_interest', 'rmats_file']
    required.each { param ->
        if (!params[param]) {
            error "Parameter '--${param}' is required"
        }
    }

    // Validar que exista el archivo de rMATS
    if (!file("${params.rmats_dir}/${params.rmats_file}").exists()) {
        error "rMATS file not found: ${params.rmats_dir}/${params.rmats_file}"
    }
}

workflow {
    validateParams()

    // Verificar y obtener rutas absolutas
    rmats_file = file("${params.rmats_dir}/${params.rmats_file}", checkIfExists: true)
    bam1_file = file(params.bam1, checkIfExists: true)
    bam2_file = file(params.bam2, checkIfExists: true)
    grouping_file = file(params.grouping_file, checkIfExists: true)

    println "RMATS file: ${rmats_file}"
    println "BAM1 file: ${bam1_file}"
    println "BAM2 file: ${bam2_file}"
    println "Grouping file: ${grouping_file}"

    Channel
        .fromPath(rmats_file)
        .map { file -> tuple(params.splicing_event, file) } //Modificar
        .set { rmats_results }

    RMATS_SASHIMIPLOT(
        rmats_results,
        bam1_file, //target
        bam2_file, //reference
        grouping_file,
        params.genes_of_interest,
        params.target_level,
        params.reference_level
        
    )
}


workflow.onError {
    log.error """
    Pipeline execution failed!
    Error: ${workflow.errorMessage}
    Exit status: ${workflow.exitStatus}
    """
}

workflow.onComplete {
    log.info """
    Pipeline completed!
    Status: ${workflow.success ? 'SUCCESS' : 'FAILED'}
    Duration: ${workflow.duration}
    Output directory: ${params.outdir}
    """
}


