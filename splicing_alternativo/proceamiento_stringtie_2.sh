#!/bin/bash

# Script para continuar procesamiento de datos genómicos (StringTie y pasos posteriores)
# Creado: $(date)

# Configuración de rutas y parámetros
BASE_DIR="/mnt/disco_3/valery/resultados_tesis"
REFERENCE_GTF="/mnt/disco_2/valery/objetivo_1/datos_humano/gencode.v47.basic.annotation.gtf"
OUTPUT_DIR="${BASE_DIR}/analisis_merge_stringtie"
THREADS=14  # Aumentado a 6 como indicabas en tu ejemplo inicial

# Verificar que estamos en el directorio correcto
cd ${OUTPUT_DIR}
echo "$(date) - Continuando procesamiento en directorio: $(pwd)"

# Función para ejecutar StringTie por grupo
run_stringtie() {
    grupo=$1
    input_bam="${OUTPUT_DIR}/grupo_${grupo}_merge.bam"
    output_gtf="${OUTPUT_DIR}/grupo_${grupo}.gtf"
    
    echo "$(date) - Ejecutando StringTie para grupo ${grupo}..."
    if [ -f "${input_bam}" ]; then
        stringtie ${input_bam} -G ${REFERENCE_GTF} -o ${output_gtf} -p ${THREADS} -a 8
        echo "$(date) - StringTie completado para grupo ${grupo}"
    else
        echo "$(date) - ERROR: Archivo BAM no encontrado para grupo ${grupo}: ${input_bam}"
        return 1
    fi
    
    return 0
}

# Procesamiento StringTie para cada grupo
echo "$(date) - Iniciando procesamiento StringTie para todos los grupos..."
GRUPOS=("CTRL" "A" "B" "D" "E" "F")

for grupo in "${GRUPOS[@]}"; do
    echo "$(date) - Procesando StringTie para grupo ${grupo}..."
    run_stringtie ${grupo}
done

# StringTie merge de todos los GTFs
echo "$(date) - Preparando StringTie merge de todos los GTFs..."
cd ${OUTPUT_DIR}
ls -1 grupo_*.gtf > assembly_gtf_list.txt

echo "$(date) - Ejecutando StringTie merge..."
stringtie --merge -G ${REFERENCE_GTF} -o stringtie_merged.gtf assembly_gtf_list.txt -p ${THREADS}

# Ejecutar gffcompare
echo "$(date) - Ejecutando gffcompare..."
gffcompare -R -V -r ${REFERENCE_GTF} stringtie_merged.gtf

# Verificar si el paquete rtracklayer está instalado en R
#echo "$(date) - Verificando paquete rtracklayer en R..."
#R --quiet --vanilla -e "if (!requireNamespace('rtracklayer', quietly = TRUE)) {cat('El paquete rtracklayer no está instalado. Intentando instalarlo...\n'); if (!requireNamespace('BiocManager', quietly = TRUE)) {install.packages('BiocManager', repos='http://cran.us.r-project.org')}; BiocManager::install('rtracklayer')}"

# Ejecutar el script R para corregir nombres de genes
echo "$(date) - Ejecutando script R para corrección de nombres de genes..."
cd ${OUTPUT_DIR}
Rscript ${OUTPUT_DIR}/correct_gene_names.R

# Convertir GFF corregido a GTF
echo "$(date) - Convirtiendo GFF corregido a GTF..."
gffread -E gffcmp.annotated.corrected.gff -T -o gffcmp.annotated.corrected.gtf

echo "$(date) - Procesamiento completado!"
