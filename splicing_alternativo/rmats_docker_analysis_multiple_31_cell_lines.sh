#!/bin/bash

# Script para análisis rMATS-turbo de 31 líneas celulares usando Docker
# CORREGIDO: Todos los comandos rMATS se ejecutan dentro del contenedor Docker

# =============================================================================
# CONFIGURACIÓN - USANDO TU CONFIGURACIÓN DE DOCKER
# =============================================================================

echo "=== Iniciando análisis rMATS-turbo de 31 líneas celulares ==="

# Rutas locales (fuera del contenedor)
LOCAL_BASE_DIR="/mnt/disco_3/valery/DATOS_TESIS_2/resultados_set_2"
LOCAL_GTF_FILE="/mnt/disco_2/valery/objetivo_1/datos_humano/gffcmp.annotated.corrected_sin_random.gtf"
LOCAL_OUTPUT_DIR="/mnt/disco_3/valery/DATOS_TESIS_2/rmats_analysis"
LOCAL_PIPELINE_DIR="/home/valery/practica_2/objetivo_1/Splicing_Analysis"

# Rutas dentro del contenedor Docker
DOCKER_BASE_DIR="/resultados_set_2"
DOCKER_GTF_FILE="/Data_humano_referencia/gffcmp.annotated.corrected_sin_random.gtf"
DOCKER_OUTPUT_DIR="/rmats_analysis"
DOCKER_PREP_DIR="/rmats_analysis/prep_temp"
DOCKER_CONFIG_DIR="/rmats_analysis/config"

# Parámetros de rMATS
READ_LENGTH=51
LIB_TYPE="fr-firststrand"
ANCHOR_LENGTH=1
NTHREADS=4

# Imagen Docker
DOCKER_IMAGE="rnaseq_pipeline:latest"

# =============================================================================
# FUNCIONES
# =============================================================================

log_message() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

setup_local_directories() {
    log_message "Configurando directorios locales..."
    mkdir -p "${LOCAL_OUTPUT_DIR}"
    mkdir -p "${LOCAL_OUTPUT_DIR}/config/prep"
    mkdir -p "${LOCAL_OUTPUT_DIR}/config/post"
    log_message "Directorios locales creados"
}

find_and_create_configs() {
    log_message "Buscando archivos BAM y creando configuraciones..."
    
    # Tipos de células
    CELL_TYPES=("Basal-A" "Basal-B" "Her2+" "Luminal" "Normal")
    
    # Buscar todos los archivos BAM y crear listas
    ALL_BAMS_LOCAL=()
    ALL_BAMS_DOCKER=()
    BAM_COUNT=0
    
    for cell_type in "${CELL_TYPES[@]}"; do
        cell_dir="${LOCAL_BASE_DIR}/${cell_type}/samtools"
        if [ -d "${cell_dir}" ]; then
            log_message "Procesando tipo celular: ${cell_type}"
            
            # Encontrar archivos .sorted.bam
            for bam_file in "${cell_dir}"/*.sorted.bam; do
                if [ -f "${bam_file}" ]; then
                    # Ruta local
                    ALL_BAMS_LOCAL+=("${bam_file}")
                    # Ruta dentro del Docker
                    docker_path="${DOCKER_BASE_DIR}/${cell_type}/samtools/$(basename ${bam_file})"
                    ALL_BAMS_DOCKER+=("${docker_path}")
                    BAM_COUNT=$((BAM_COUNT + 1))
                    log_message "  Encontrado: $(basename ${bam_file})"
                fi
            done
        else
            log_message "ADVERTENCIA: No se encontró directorio ${cell_dir}"
        fi
    done
    
    log_message "Total de archivos BAM encontrados: ${BAM_COUNT}"
    
    if [ ${BAM_COUNT} -eq 0 ]; then
        log_message "ERROR: No se encontraron archivos BAM"
        exit 1
    fi
    
    # Crear archivos de configuración para PREP
    for i in "${!ALL_BAMS_DOCKER[@]}"; do
        config_file="${LOCAL_OUTPUT_DIR}/config/prep/bam$((i+1)).txt"
        echo "${ALL_BAMS_DOCKER[$i]}" > "${config_file}"
    done
    
    # Crear archivo de configuración para POST
    post_config="${LOCAL_OUTPUT_DIR}/config/post/all_bams.txt"
    printf '%s,' "${ALL_BAMS_DOCKER[@]}" | sed 's/,$//' > "${post_config}"
    
    log_message "Archivos de configuración creados:"
    log_message "  - Archivos PREP: ${#ALL_BAMS_DOCKER[@]}"
    log_message "  - Archivo POST: ${post_config}"
}

# FUNCIÓN AUXILIAR: Ejecutar comando rMATS en Docker
run_rmats_in_docker() {
    local rmats_command="$1"
    local log_file="$2"
    
    sudo docker run \
        -v /mnt/disco_3/valery/DATOS_TESIS_2/resultados_set_2:/resultados_set_2 \
        -v /mnt/disco_2/valery/objetivo_1/datos_humano:/Data_humano_referencia \
        -v "${LOCAL_OUTPUT_DIR}:/rmats_analysis" \
        -v "${LOCAL_PIPELINE_DIR}:/pipeline" \
        -w /rmats_analysis \
        --rm \
        "${DOCKER_IMAGE}" \
        bash -c "${rmats_command}" >> "${log_file}" 2>&1
    
    return $?
}

run_docker_prep() {
    log_message "=== INICIANDO PASO PREP EN DOCKER ==="
    log_message "Procesando ${#ALL_BAMS_DOCKER[@]} muestras..."
    
    # Crear directorio de logs
    mkdir -p "${LOCAL_OUTPUT_DIR}/logs"
    
    # Función para ejecutar PREP individual
    run_single_prep() {
        local bam_num=$1
        local config_file="/rmats_analysis/config/prep/bam${bam_num}.txt"
        local log_file="${LOCAL_OUTPUT_DIR}/logs/prep_${bam_num}.log"
        
        log_message "Iniciando PREP para muestra ${bam_num}"
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] Iniciando PREP para muestra ${bam_num}" > "${log_file}"
        
        # Comando rMATS que se ejecutará DENTRO del contenedor Docker
        local rmats_cmd="
        mkdir -p /rmats_analysis/prep_temp && \
        rmats.py \
            --gtf /Data_humano_referencia/gffcmp.annotated.corrected_sin_random.gtf \
            --tmp /rmats_analysis/prep_temp \
            --od /rmats_analysis \
            --readLength 51 \
            --b1 ${config_file} \
            -t paired \
            --anchorLength 1 \
            --nthread 1 \
            --libType fr-firststrand \
            --task prep \
            --variable-read-length
        "
        
        # Ejecutar en Docker
        run_rmats_in_docker "${rmats_cmd}" "${log_file}"
        local exit_code=$?
        
        if [ ${exit_code} -eq 0 ]; then
            echo "[$(date '+%Y-%m-%d %H:%M:%S')] PREP ${bam_num} completado exitosamente" >> "${log_file}"
            log_message "PREP ${bam_num} completado exitosamente"
        else
            echo "[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: PREP ${bam_num} falló con código ${exit_code}" >> "${log_file}"
            log_message "ERROR: PREP ${bam_num} falló con código ${exit_code}"
        fi
        
        return ${exit_code}
    }
    
    # Ejecutar PREP para todas las muestras en paralelo (controlado)
    PREP_PIDS=()
    MAX_PARALLEL=10  # Ajustar según tu sistema
    FAILED_PREPS=0
    
    for i in $(seq 1 ${#ALL_BAMS_DOCKER[@]}); do
        run_single_prep $i &
        PREP_PIDS+=($!)
        
        # Controlar procesos paralelos
        if [ $((i % MAX_PARALLEL)) -eq 0 ]; then
            log_message "Esperando grupo de procesos PREP..."
            for pid in "${PREP_PIDS[@]}"; do
                wait $pid
                if [ $? -ne 0 ]; then
                    FAILED_PREPS=$((FAILED_PREPS + 1))
                fi
            done
            PREP_PIDS=()
        fi
    done
    
    # Esperar procesos restantes
    for pid in "${PREP_PIDS[@]}"; do
        wait $pid
        if [ $? -ne 0 ]; then
            FAILED_PREPS=$((FAILED_PREPS + 1))
        fi
    done
    
    if [ ${FAILED_PREPS} -eq 0 ]; then
        log_message "=== PASO PREP COMPLETADO EXITOSAMENTE ==="
    else
        log_message "ERROR: ${FAILED_PREPS} procesos PREP fallaron"
        exit 1
    fi
}

run_docker_post() {
    log_message "=== INICIANDO PASO POST EN DOCKER ==="
    
    local log_file="${LOCAL_OUTPUT_DIR}/logs/post.log"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] Iniciando paso POST con todas las muestras..." > "${log_file}"
    
    # Comando rMATS POST que se ejecutará DENTRO del contenedor Docker
    local rmats_post_cmd="
    rmats.py \
        --gtf /Data_humano_referencia/gffcmp.annotated.corrected_sin_random.gtf \
        --tmp /rmats_analysis/prep_temp \
        --od /rmats_analysis \
        --readLength 51 \
        --b1 /rmats_analysis/config/post/all_bams.txt \
        -t paired \
        --anchorLength 1 \
        --nthread 4 \
        --libType fr-firststrand \
        --task post \
        --variable-read-length \
        --statoff
    "
    
    # Ejecutar POST en Docker
    log_message "Ejecutando POST step en Docker..."
    run_rmats_in_docker "${rmats_post_cmd}" "${log_file}"
    
    if [ $? -eq 0 ]; then
        log_message "=== PASO POST COMPLETADO ==="
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] POST step completado exitosamente" >> "${log_file}"
    else
        log_message "ERROR: Falló el paso POST"
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: POST step falló" >> "${log_file}"
        exit 1
    fi
}

show_results() {
    log_message "=== RESULTADOS FINALES ==="
    log_message "Directorio de resultados: ${LOCAL_OUTPUT_DIR}"
    
    if [ -d "${LOCAL_OUTPUT_DIR}" ]; then
        log_message ""
        log_message "Archivos de eventos de splicing generados:"
        
        for event_type in SE A3SS A5SS MXE RI; do
            file="${LOCAL_OUTPUT_DIR}/${event_type}.MATS.JC.txt"
            if [ -f "${file}" ]; then
                num_events=$(($(wc -l < "${file}") - 1))  # -1 para excluir header
                log_message "  ${event_type}: ${num_events} eventos detectados"
                log_message "    Archivo: ${file}"
            else
                log_message "  ${event_type}: No generado"
            fi
        done
        
        log_message ""
        log_message "Otros archivos importantes:"
        ls -lh "${LOCAL_OUTPUT_DIR}"/*.txt 2>/dev/null | while read line; do
            log_message "  ${line}"
        done
        
        # Verificar logs si existen
        if [ -d "${LOCAL_OUTPUT_DIR}/logs" ]; then
            log_message ""
            log_message "Logs de PREP disponibles en: ${LOCAL_OUTPUT_DIR}/logs/"
            log_message "Número de logs PREP: $(ls ${LOCAL_OUTPUT_DIR}/logs/prep_*.log 2>/dev/null | wc -l)"
        fi
    fi
}

# =============================================================================
# FUNCIÓN PRINCIPAL
# =============================================================================

main() {
    log_message "=== INICIANDO ANÁLISIS rMATS-turbo CON DOCKER ==="
    log_message "Configuración:"
    log_message "  - Directorio base: ${LOCAL_BASE_DIR}"
    log_message "  - Archivo GTF: ${LOCAL_GTF_FILE}"
    log_message "  - Directorio de salida: ${LOCAL_OUTPUT_DIR}"
    log_message "  - Imagen Docker: ${DOCKER_IMAGE}"
    log_message "  - Read length: ${READ_LENGTH} bp"
    log_message "  - Library type: ${LIB_TYPE}"
    
    # Verificar que existen los directorios y archivos necesarios
    if [ ! -d "${LOCAL_BASE_DIR}" ]; then
        log_message "ERROR: No existe directorio base ${LOCAL_BASE_DIR}"
        exit 1
    fi
    
    if [ ! -f "${LOCAL_GTF_FILE}" ]; then
        log_message "ERROR: No existe archivo GTF ${LOCAL_GTF_FILE}"
        exit 1
    fi
    
    # Configurar directorios locales
    setup_local_directories
    
    # Encontrar BAMs y crear configuraciones
    find_and_create_configs
    
    # Ejecutar paso PREP
    run_docker_prep
    
    # Ejecutar paso POST
    run_docker_post
    
    # Mostrar resultados
    show_results
    
    log_message "=== ANÁLISIS COMPLETADO EXITOSAMENTE ==="
    log_message ""
    log_message "Para analizar los resultados, revisa los archivos .MATS.JC.txt en:"
    log_message "${LOCAL_OUTPUT_DIR}"
}

# =============================================================================
# VERIFICACIÓN Y EJECUCIÓN
# =============================================================================

# Mostrar ayuda
if [ "$1" == "--help" ] || [ "$1" == "-h" ]; then
    echo "Script para análisis rMATS-turbo de 31 líneas celulares usando Docker"
    echo ""
    echo "Uso: $0"
    echo ""
    echo "El script:"
    echo "  1. Busca automáticamente todos los archivos .sorted.bam"
    echo "  2. Ejecuta el paso PREP en paralelo usando Docker"
    echo "  3. Ejecuta el paso POST combinando todas las muestras"
    echo "  4. Genera archivos de eventos de splicing alternativo"
    echo ""
    echo "IMPORTANTE: rMATS se ejecuta completamente dentro del contenedor Docker"
    echo ""
    echo "Configuración actual:"
    echo "  - Directorio base: ${LOCAL_BASE_DIR}"
    echo "  - Archivo GTF: ${LOCAL_GTF_FILE}"
    echo "  - Salida: ${LOCAL_OUTPUT_DIR}"
    echo "  - Docker image: ${DOCKER_IMAGE}"
    exit 0
fi

# Verificar que Docker está disponible
if ! command -v docker &> /dev/null; then
    log_message "ERROR: Docker no está disponible"
    exit 1
fi

# Verificar que la imagen Docker existe
if ! sudo docker images "${DOCKER_IMAGE}" | grep -q "rnaseq_pipeline"; then
    log_message "ERROR: No se encontró la imagen Docker ${DOCKER_IMAGE}"
    exit 1
fi

# Ejecutar análisis
main
