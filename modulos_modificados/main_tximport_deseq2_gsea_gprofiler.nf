#!/usr/bin/env nextflow

nextflow.enable.dsl = 2


include { TXIMPORT } from './modules/tximport'                 

include { DESEQ2_DIFFERENTIAL } from './modules/deseq2_differential'
include { GENERATE_DESEQ2_REPORT } from './modules/generate_deseq2_report'
include { PREPARE_GSEA_INPUT } from './modules/prepare_gsea_input'
include { GSEA } from './modules/gsea'
include { GPROFILER } from './modules/gprofiler'

// Define results directory with timestamp
def timestamp = new Date().format('yyyyMMdd_HHmmss')
params.results_dir = "${params.outdir}/analysis_${timestamp}"

def validateParams() {
    def required = ['samplesheet', 'outdir', 'gtf', 'reference_level', 'target_level', 'sample_info']
    required.each { param ->
        if (!params[param]) {
            error "Parameter '--${param}' is required"
        }
    }

    if (!file(params.samplesheet).exists()) {
        error "Sample sheet not found: ${params.samplesheet}"
    }
    if (!file(params.gtf).exists()) {
        error "GTF file not found: ${params.gtf}"
    }
}

workflow {
    validateParams()

    // Read input files from original outdir

    def salmon_results_path = "${params.outdir}/salmon_quant/"
    def tx2gene_file_path = "${params.outdir}/gffread/*.tx2gene.tsv"
    // Verificamos que las rutas existen, es una buena práctica.
    if (!file(salmon_results_path).isDirectory()) {
        error "La ruta de resultados de Salmon no se encontró: ${salmon_results_path}"
    }
    //if (!file(tx2gene_file_path).exists()) {
    //    error "El archivo tx2gene no se encontró: ${tx2gene_file_path}"
    //}

    // Para wildcards, usar una verificación diferente
    def tx2gene_files = file(tx2gene_file_path)
    if (tx2gene_files.isEmpty()) {
        error "No se encontraron archivos .tx2gene.tsv en: ${params.outdir}/gffread/"
    }

    // Ahora puedes usar el primer archivo encontrado
    def tx2gene_actual_path = tx2gene_files[0]

    // Canal para el archivo tx2gene
    Channel.fromPath(tx2gene_actual_path)
        .set { tx2gene_ch }

    // Canal para los archivos quant.sf
    Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def sample_id = row.sample_id
            def sample_dir = file("${salmon_results_path}/${sample_id}")
            def quant_file = file("${salmon_results_path}/${sample_id}/quant.sf")
            
            if (!sample_dir.isDirectory()) {
                error "Directorio de la muestra '${sample_id}' no encontrado en: ${sample_dir}"
            }
            if (!quant_file.exists()) {
                error "Archivo de cuantificación para la muestra '${sample_id}' no encontrado en: ${quant_file}"
            }
            // Retornar el directorio de la muestra, no el archivo quant.sf
            return sample_dir
        }
        .collect()
        .set { salmon_quant_files_ch }
    
    Channel.fromPath(params.samplesheet)
        .set { samplesheet_ch }
    
    Channel.fromPath(params.gtf)
        .set { gtf_ch }

    // Set output directory for new results
    params.outdir = params.results_dir

    // Se realiza tximport 
    TXIMPORT(
        salmon_quant_files_ch,
        tx2gene_ch,
        file("$projectDir/tximport.R")
    )

    // Run analyses
    DESEQ2_DIFFERENTIAL(
        TXIMPORT.out.counts_gene_length_scaled,
        samplesheet_ch,
        params.contrast_variable,
        params.reference_level,
        params.target_level,
        gtf_ch
    )

    GENERATE_DESEQ2_REPORT(
        DESEQ2_DIFFERENTIAL.out.results,
        DESEQ2_DIFFERENTIAL.out.normalized_counts,
        samplesheet_ch,
        file("$projectDir/modules/DESeq2_Interactive_Report.Rmd")
    )

    deseq_results_ch = DESEQ2_DIFFERENTIAL.out.rds
        .map { file -> 
            def meta = [id: file.simpleName]
            tuple(meta, file)
        }

    if (params.gsea_run) {
        // Verifica si los archivos GMT existen
        def gmt_files = params.gsea_gmt_symbols.collect { gmt_path ->
            def gmt_file = file(gmt_path)
            if (!gmt_file.exists()) {
                error "El archivo GMT no existe: $gmt_path"
            }
            return gmt_path
        }
        PREPARE_GSEA_INPUT(deseq_results_ch, "${params.sample_info}")
        // Crea un canal con los archivos GMT
        Channel.fromPath(gmt_files)
            .collect()
            .set { gmt_files_ch }
        GSEA(PREPARE_GSEA_INPUT.out.gct, PREPARE_GSEA_INPUT.out.cls, gmt_files_ch)
    }




    if (params.gprofiler_run) {
        GPROFILER(deseq_results_ch)
    }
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