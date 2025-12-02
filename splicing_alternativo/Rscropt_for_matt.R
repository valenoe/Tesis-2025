

# =========================================================================
# SCRIPT PARA CONVERTIR ARCHIVOS RMATS YA FILTRADOS AL FORMATO DE MATT
# =========================================================================

# --- 1. CONFIGURACIÓN ---
# Define aquí los datasets y eventos a procesar.
datasets <- c("A", "B", "D", "E", "F")
eventos  <- c("SE", "RI", "A5SS", "A3SS", "MXE")

# Define los prefijos y sufijos de tus archivos de entrada
# Basado en "novelSSfalse_stringtie_A_analysis7_SE.MATS.JCEC.txt"
prefijo_entrada <- "novelSSfalse_stringtie"
sufijo_entrada  <- "analysis8"

# Directorio donde se guardarán los archivos listos para Matt
directorio_salida <- "tablas_para_matt_counts_10"
if (!dir.exists(directorio_salida)) {
  dir.create(directorio_salida, showWarnings = FALSE)
}


# --- 2. FUNCIÓN DE CONVERSIÓN ---
convertir_a_formato_matt <- function(datos_rmats, tipo_evento) {
  
  # Verificar si hay datos
  if (nrow(datos_rmats) == 0) return(NULL)
  
  # --- Columnas comunes a todos los eventos ---
  df_matt <- data.frame(
    GENE_ID             = datos_rmats$GeneID,
    GENE_SYMBOL         = datos_rmats$geneSymbol,
    CHROM               = datos_rmats$chr,
    STRAND              = datos_rmats$strand,
    IncLevelDifference  = datos_rmats$IncLevelDifference,
    FDR                 = datos_rmats$FDR
  )
  
  # Usaremos el ID_region que ya creaste en tu script original
  df_matt$EVENT_ID <- datos_rmats$ID_region
  
  # --- Añadir coordenadas según el tipo de evento (base 1) ---
  if (tipo_evento == "SE") {
    df_matt$UP_EX_START   <- datos_rmats$upstreamES + 1
    df_matt$UP_EX_END     <- datos_rmats$upstreamEE
    df_matt$EX_START      <- datos_rmats$exonStart_0base + 1
    df_matt$EX_END        <- datos_rmats$exonEnd
    df_matt$DOWN_EX_START <- datos_rmats$downstreamES + 1
    df_matt$DOWN_EX_END   <- datos_rmats$downstreamEE
    
  } else if (tipo_evento == "RI") {
    # Coordenadas para cmpr_introns
    df_matt$UP_EX_START   <- datos_rmats$upstreamES + 1
    df_matt$UP_EX_END     <- datos_rmats$upstreamEE
    df_matt$RI_START      <- datos_rmats$riExonStart_0base + 1
    df_matt$RI_END        <- datos_rmats$riExonEnd
    df_matt$DOWN_EX_START <- datos_rmats$downstreamES + 1
    df_matt$DOWN_EX_END   <- datos_rmats$downstreamEE
  
  } else {
    # Para A3SS, A5SS, MXE, creamos una tabla genérica con las coordenadas principales.
    # Esta tabla es útil para comandos como `matt get_seqs`.
    # Matt no tiene comandos de alto nivel para estos eventos, así que no hay un formato "oficial".
    if("longExonStart_0base" %in% names(datos_rmats)) { # A5SS y A3SS
      df_matt$long_exon_start   <- datos_rmats$longExonStart_0base + 1
      df_matt$long_exon_end     <- datos_rmats$longExonEnd
      df_matt$short_exon_start  <- datos_rmats$shortES + 1
      df_matt$short_exon_end    <- datos_rmats$shortEE
      df_matt$flanking_exon_start <- datos_rmats$flankingES + 1
      df_matt$flanking_exon_end   <- datos_rmats$flankingEE
    }
    if("1stExonStart_0base" %in% names(datos_rmats)) { # MXE
      df_matt$first_exon_start  <- datos_rmats$X1stExonStart_0base + 1
      df_matt$first_exon_end    <- datos_rmats$X1stExonEnd
      df_matt$second_exon_start <- datos_rmats$X2ndExonStart_0base + 1
      df_matt$second_exon_end   <- datos_rmats$X2ndExonEnd
    }
  }

  return(df_matt)
}


# --- 3. BUCLE PRINCIPAL DE PROCESAMIENTO ---
cat("Iniciando conversión de archivos...\n")
for (d in datasets) {
  for (e in eventos) {
    
    # Construir la ruta del archivo de entrada ya filtrado
    nombre_archivo_entrada <- paste0(prefijo_entrada, "_", d, "_", sufijo_entrada, "_", e, ".MATS.JCEC.txt")
    
    cat(paste("Procesando:", nombre_archivo_entrada, "\n"))
    
    # Verificar si el archivo de entrada existe
    if (!file.exists(nombre_archivo_entrada)) {
      cat("  --> ARCHIVO NO ENCONTRADO. Saltando...\n")
      next # Pasa al siguiente
    }
    
    # Leer el archivo
    datos_filtrados <- read.delim(nombre_archivo_entrada, header = TRUE, sep = "\t")
    
    if (nrow(datos_filtrados) > 0) {
      # Convertir al formato de Matt
      tabla_para_matt <- convertir_a_formato_matt(datos_filtrados, e)
      
      if (!is.null(tabla_para_matt)) {
        # Construir el nombre del archivo de salida
        nombre_salida <- paste0("matt_format_", d, "_", e, "_", sufijo_entrada, ".tsv")
        ruta_salida <- file.path(directorio_salida, nombre_salida)
        
        # Guardar el archivo
        write.table(tabla_para_matt,
                    file = ruta_salida,
                    sep = "\t",
                    quote = FALSE,
                    row.names = FALSE)
        
        cat(paste("  --> Archivo para Matt creado en:", ruta_salida, "\n"))
      }
    } else {
      cat("  --> El archivo de entrada está vacío. No se generará salida para Matt.\n")
    }
  }
}

cat("\nProceso de conversión completado.\n")
