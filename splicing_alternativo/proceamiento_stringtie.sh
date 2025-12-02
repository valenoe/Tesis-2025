#!/bin/bash

# Script para procesamiento de datos genómicos
# Creado: $(date)

# Configuración de rutas y parámetros
BASE_DIR="/mnt/disco_3/valery/resultados_tesis"
REFERENCE_GTF="/mnt/disco_2/valery/objetivo_1/datos_humano/gencode.v47.basic.annotation.gtf"
OUTPUT_DIR="${BASE_DIR}/analisis_merge_stringtie"
THREADS=14

# Crear directorio de salida si no existe
mkdir -p ${OUTPUT_DIR}
cd ${OUTPUT_DIR}

# Función para hacer merge de BAMs por grupo
merge_bams() {
    grupo=$1
    output_bam="${OUTPUT_DIR}/grupo_${grupo}_merge.bam"
    
    echo "$(date) - Haciendo merge de archivos BAM para grupo ${grupo}..."
    
    if [ "${grupo}" == "CTRL" ]; then
        # Para CTRL, usamos los archivos de la carpeta A
        samtools merge -@ ${THREADS} ${output_bam} \
            ${BASE_DIR}/Resultados_U5A_vs_CTRL/samtools/CTRL1.sorted.bam \
            ${BASE_DIR}/Resultados_U5A_vs_CTRL/samtools/CTRL2.sorted.bam \
            ${BASE_DIR}/Resultados_U5A_vs_CTRL/samtools/CTRL3.sorted.bam \
            ${BASE_DIR}/Resultados_U5A_vs_CTRL/samtools/CTRL4.sorted.bam
    else
        # Para otros grupos (A, B, D, E, F)
        samtools merge -@ ${THREADS} ${output_bam} \
            ${BASE_DIR}/Resultados_U5${grupo}_vs_CTRL/samtools/${grupo}1.sorted.bam \
            ${BASE_DIR}/Resultados_U5${grupo}_vs_CTRL/samtools/${grupo}2.sorted.bam \
            ${BASE_DIR}/Resultados_U5${grupo}_vs_CTRL/samtools/${grupo}3.sorted.bam \
            ${BASE_DIR}/Resultados_U5${grupo}_vs_CTRL/samtools/${grupo}4.sorted.bam
    fi
    
    # Indexar el BAM merged
    echo "$(date) - Indexando BAM para grupo ${grupo}..."
    samtools index ${output_bam}
    
    return 0
}


