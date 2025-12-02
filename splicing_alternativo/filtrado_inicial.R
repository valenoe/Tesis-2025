library(VennDiagram)
library(dplyr)
library(writexl)
library(UpSetR)  # Add UpSetR for UpSet plots
# Configurar VennDiagram para no mostrar mensajes
futile.logger::flog.threshold(futile.logger::ERROR)

# Función para verificar profundidad
verificar_profundidad <- function(row, min_depth) {
  ijc1 <- as.numeric(strsplit(as.character(row$IJC_SAMPLE_1), ",")[[1]])
  sjc1 <- as.numeric(strsplit(as.character(row$SJC_SAMPLE_1), ",")[[1]])
  ijc2 <- as.numeric(strsplit(as.character(row$IJC_SAMPLE_2), ",")[[1]])
  sjc2 <- as.numeric(strsplit(as.character(row$SJC_SAMPLE_2), ",")[[1]])
  
  depth_rep1 <- ijc1 + sjc1
  depth_rep2 <- ijc2 + sjc2
  
  return(all(depth_rep1 >= min_depth) && all(depth_rep2 >= min_depth))
}

# Función para procesar archivos rMATS
procesar_rmats <- function(archivo, min_depth, fdr_threshold, psi_threshold, use_pvalue = FALSE, output_file = NULL, name, tipo_evento) {
  #cat("Este es el", name)
  if(name != "analysis8" && name != "analysis9"  && name != "analysis12"){ 
  	
	  datos_filtrados <- archivo[
	    sapply(1:nrow(archivo), function(i) verificar_profundidad(archivo[i,], 
	    min_depth)) & abs(archivo$IncLevelDifference) > psi_threshold & 
	    (if(use_pvalue) archivo$PValue < fdr_threshold else archivo$FDR < fdr_threshold),]
	} else {
	datos_filtrados <- archivo[
	    sapply(1:nrow(archivo), function(i) verificar_profundidad(archivo[i,], 
	    min_depth)) & abs(archivo$IncLevelDifference) >= psi_threshold & 
	    (if(use_pvalue) archivo$PValue <= fdr_threshold else archivo$FDR <= fdr_threshold),]
	}
  
  # Crear IDs
  datos_filtrados <- crear_id_region(datos_filtrados, tipo_evento)
  
  
  # Guardar versión filtrada en formato original si se proporciona output_file
  if (!is.null(output_file)) {
    write.table(datos_filtrados, 
                file = output_file, 
                sep = "\t", 
                quote = FALSE, 
                row.names = FALSE)
    cat("\nArchivo guardado en:", output_file)
  }
  
  cat("\nDatos filtrados:")
  cat("\n  Total de eventos:", nrow(datos_filtrados))
  cat("\n  Eventos únicos por ID_region:", length(unique(datos_filtrados$ID_region)))
  
  return(datos_filtrados)
}

# Función para crear un diagrama de Venn
crear_venn <- function(sets, nombres, titulo) {
  tryCatch({
    if (length(sets) == 2) {
      venn.plot <- venn.diagram(
        x = sets,
        category.names = nombres,
        filename = NULL,
        output = FALSE,
        height = 3000,
        width = 3000,
        resolution = 300,
        lwd = 2,
        col = c("#228C77", "#C73270"),
        fill = c("#228C7780", "#C7327080"),
        cex = 1,  # Tamaño de los números
        fontfamily = "sans",
        cat.cex = 1.2,  # Tamaño de las etiquetas
        cat.pos = c(0, 0),  # Posición de las etiquetas
        cat.dist = 0.07,  # Distancia de las etiquetas al círculo
        cat.col = c("#228C77", "#C73270"),
        cat.fontfamily = "sans",
        main = titulo,
        main.cex = 1.5,
        main.pos = c(0.5, 1.05),
        margin = 0.05  # Margen adicional alrededor del diagrama
      )
    } else if (length(sets) == 3) {
      venn.plot <- venn.diagram(
        x = sets,
        category.names = nombres,
        filename = NULL,
        output = FALSE,
        height = 3000,
        width = 3000,
        resolution = 300,
        lwd = 2,
        col = c("#228C77", "#C73270", "#191970"),
        fill = c("#228C7780", "#C7327080", "#19197080"),
        cex = 1,
        fontfamily = "sans",
        cat.cex = 1.2,
        cat.pos = c(0, 0, 180),
        cat.dist = c(0.07, 0.07, 0.07),
        cat.col = c("#228C77", "#C73270", "#191970"),
        cat.fontfamily = "sans",
        main = titulo,
        main.cex = 1.5,
        main.pos = c(0.5, 1.05),
        margin = 0.05
      )
    }
    return(venn.plot)
  }, error = function(e) {
    warning("Error al crear el diagrama de Venn:", e$message)
    print(str(sets))
    return(NULL)
  })
}

# Función para crear ID_region según el tipo de evento
crear_id_region <- function(datos, tipo_evento) {
  # Verificar si hay datos
  if (nrow(datos) == 0) {
    return(datos)
  }
  
  # Crear ID_region según el tipo de evento
  if (tipo_evento == "SE") {
    datos$ID_region <- paste(
      gsub("chr", "", datos$chr), ":",
      datos$upstreamES, "_",
      datos$upstreamEE + 1, "_",
      datos$exonStart_0base + 1, "_",
      datos$exonEnd, "_",
      datos$downstreamES, "_",
      datos$downstreamEE + 1,
      sep = ""
    )
  } else if (tipo_evento == "RI") {
    datos$ID_region <- paste(
      gsub("chr", "", datos$chr), ":",
      datos$upstreamES, "_",
      datos$upstreamEE + 1, "_",
      datos$riExonStart_0base + 1, "_",
      datos$riExonEnd, "_",
      datos$downstreamES, "_",
      datos$downstreamEE + 1,
      sep = ""
    )
  } else if (tipo_evento == "MXE") {
    datos$ID_region <- paste(
      gsub("chr", "", datos$chr), ":",
      datos$upstreamES, "_",
      datos$upstreamEE + 1, "_",
      datos$X1stExonStart_0base + 1, "_",
      datos$X1stExonEnd, "_",
      datos$X2ndExonStart_0base + 1, "_",
      datos$X2ndExonEnd, "_",
      datos$downstreamES, "_",
      datos$downstreamEE + 1,
      sep = ""
    )
  } else if (tipo_evento == "A5SS") {
    datos$ID_region <- paste(
      gsub("chr", "", datos$chr), ":",
      datos$flankingES, "_",
      datos$flankingEE + 1, "_",
      datos$longExonStart_0base + 1, "_",
      datos$longExonEnd, "_",
      datos$shortES, "_",
      datos$shortEE + 1,
      sep = ""
    )
  } else if (tipo_evento == "A3SS") {
    datos$ID_region <- paste(
      gsub("chr", "", datos$chr), ":",
      datos$flankingES, "_",
      datos$flankingEE + 1, "_",
      datos$longExonStart_0base + 1, "_",
      datos$longExonEnd, "_",
      datos$shortES, "_",
      datos$shortEE + 1,
      sep = ""
    )
  } else {
    stop("Tipo de evento desconocido:", tipo_evento)
  }
  
  return(datos)
}


# Nueva función principal para analizar múltiples novelSS
analizar_multiple_novelss <- function(datasets, tipos_archivos, tipos_eventos) {

#cat("hola")
  # Crear directorios para salidas
  for (evento in c("SE", "MXE", "RI", "A5SS", "A3SS")) {
    if (!dir.exists(paste0("diagramas_JCEC_", evento))) 
      dir.create(paste0("diagramas_JCEC_", evento))
    # if (!dir.exists(paste0("upset_plots_", evento)))
    #   dir.create(paste0("upset_plots_", evento))
    # Directorio para los Excels consolidados
    if (!dir.exists(paste0("resultados_excel_", evento)))
      dir.create(paste0("resultados_excel_", evento))
  }
  

  # Definir configuraciones
  configs <- list(
    #list(depth=5, fdr=0.1, psi=0.1, use_pvalue=FALSE, name="analysis2"),
    #list(depth=10, fdr=0.05, psi=0.1, use_pvalue=FALSE, name="analysis6"),
    #list(depth=10, fdr=0.05, psi=0.2, use_pvalue=FALSE, name="analysis7")
    #list(depth=10, fdr=1, psi=0, use_pvalue=FALSE, name="analysis8"),
    #list(depth=40, fdr=1, psi=0, use_pvalue=FALSE, name="analysis9")
    list(depth=20, fdr=0.05, psi=0.2, use_pvalue=FALSE, name="analysis10"),
    list(depth=40, fdr=0.05, psi=0.2, use_pvalue=FALSE, name="analysis11"),
    list(depth=20, fdr=1, psi=0, use_pvalue=FALSE, name="analysis12")
  )
  
  # Para cada tipo de evento de splicing
  for (evento in tipos_eventos) {
    cat("\n\n======= Procesando eventos de tipo", evento, "=======\n")
    
    # Para cada configuración
    for (config in configs) {
      cat("\n\n=== Iniciando", config$name, "para evento", evento, "===")
      cat("\nParámetros:")
      cat("\n - Profundidad mínima:", config$depth)
      cat("\n - Umbral", if(config$use_pvalue) "P-value" else "FDR", ":", config$fdr)
      cat("\n - Umbral PSI:", config$psi)
      
      # Para almacenar resultados por tipo de archivo
      resultados_por_tipo <- list()
      
      # Procesar cada tipo de archivo
      for (tipo in tipos_archivos) {
       # cat("\n\nProcesando tipo de archivo:", tipo)
        
        # Almacenar resultados para cada dataset de este tipo
        resultados_data <- list()
        
        # Procesar cada dataset dentro de este tipo
        for (dataset in datasets) {
        #  cat("\nProcesando dataset", dataset, "de tipo", tipo)
          
          # Construir la ruta del archivo
          ruta_archivo <- paste0(tipo, "_", dataset, "/", evento, ".MATS.JCEC.txt")
         # cat("\nRuta: ", ruta_archivo)
          
          # Verificar si el archivo existe
          if (file.exists(ruta_archivo)) {
           # cat("\nEl archivo existe")
            # Leer archivo
            archivo_raw <- read.delim(ruta_archivo, header=TRUE)
            
            # Filtrar datos
            nombre_salida <- paste0(tipo, "_", dataset, "_", config$name, "_", evento, ".MATS.JCEC.txt")
          #  cat("\nEl resultado se va a llamar:", nombre_salida, "\n")
            datos_filtrados <- procesar_rmats(
              archivo_raw, 
              min_depth = config$depth, 
              fdr_threshold = config$fdr, 
              psi_threshold = config$psi,
              use_pvalue = config$use_pvalue, 
              output_file = nombre_salida,
              name = config$name,
              tipo_evento = evento
            )
            
            # Guardar resultados
            resultados_data[[dataset]] <- datos_filtrados
           # cat("\n\n\nTerminados los de tipo:",dataset)
          } else {
            cat("\n¡ADVERTENCIA! No se encontró el archivo:", ruta_archivo)
            resultados_data[[dataset]] <- data.frame() # Dataset vacío
          }
        }
        
        # Guardar resultados de este tipo
        resultados_por_tipo[[tipo]] <- resultados_data
       # cat("\n\n\nTerminados los de tipo:",tipo)
        
      }
      
    #  cat("seguimos en la configuracion:", config$name, "ya sefiltraron tdoos los archivos para", evento, "de este analisis")
      
      # Extraer eventos por tipo y dataset
      eventos_por_tipo_dataset <- list()
      
      # recordad que tipo de archivos es ("novelSStrue", "novelSSfalse", "novelSSfalse_stringtie")
      # y dataset A B D E F
      # este ciclo guarda solo los id unicos de cada dataset por tipo, si salio todo bien entonces todos los id vana  ser unicos
      for (tipo in tipos_archivos) {
        eventos_por_tipo_dataset[[tipo]] <- list()
        for (dataset in datasets) {
          if (!is.null(resultados_por_tipo[[tipo]][[dataset]]) && 
              nrow(resultados_por_tipo[[tipo]][[dataset]]) > 0) {
            eventos_por_tipo_dataset[[tipo]][[dataset]] <- 
              unique(resultados_por_tipo[[tipo]][[dataset]]$ID_region)
          } else {
            eventos_por_tipo_dataset[[tipo]][[dataset]] <- character(0)
          }
        }
      }
      
      # Nombre base para archivos de salida
      nombre_base <- paste0(config$name, "_", evento)
    #  cat("ya pasamos el ciclo para guardar ids, ahora preparamos el nobmbre bae:", nombre_base)
      
      # --- COMPARACIÓN ENTRE TIPOS DE ARCHIVOS ---
      
      # Para cada dataset, comparar los tres tipos de archivos
      # for (dataset in datasets) {
      #   cat("\n\nCreando diagramas para dataset", dataset)
      #   
      #   # Obtener eventos para cada tipo
      #   eventos_true <- eventos_por_tipo_dataset[["novelSStrue"]][[dataset]]
      #   eventos_false <- eventos_por_tipo_dataset[["novelSSfalse"]][[dataset]]
      #   eventos_false_stringtie <- eventos_por_tipo_dataset[["novelSSfalse_stringtie"]][[dataset]]
      #    
      #   
      #   # Verificar que hay datos
      #   if (length(eventos_true) > 0 || length(eventos_false) > 0) {
      #     # Crear Venn diagram para true vs false
      #     venn_true_false <- crear_venn(
      #       sets = list(
      #         True = eventos_false_stringtie, 
      #         False = eventos_false
      #       ),
      #       nombres = c("NovelSS-False-Stringtie", "NovelSS-False"),
      #       titulo = paste0("Comparación True vs False - Dataset ", dataset, " (", config$name, ") en ", evento)
      #     )
      #     
      #     # Guardar Venn diagram true-false
      #     png_file_tf <- paste0("diagramas_JCEC_", evento, "/", nombre_base, "_", dataset, "_venn_stringtie_false.png")
      #     png(png_file_tf, width = 2000, height = 2000, res = 300)
      #     grid::grid.draw(venn_true_false)
      #     dev.off()
      #     cat("\nDiagrama True-False guardado como:", png_file_tf)
      #   } else {
      #     cat("\nNo hay suficientes datos para crear el diagrama True-False para dataset", dataset)
      #   }
      #   
      #   
      #   # Verificar que hay datos
      #   if (length(eventos_true) > 0 || length(eventos_false) > 0) {
      #     # Crear Venn diagram para true vs false
      #     venn_true_false <- crear_venn(
      #       sets = list(
      #         True = eventos_true, 
      #         False = eventos_false_stringtie
      #       ),
      #       nombres = c("NovelSS-True", "NovelSS-False-Stringtie"),
      #       titulo = paste0("Comparación True vs False - Dataset ", dataset, " (", config$name, ") en ", evento)
      #     )
      #     
      #     # Guardar Venn diagram true-false
      #     png_file_tf <- paste0("diagramas_JCEC_", evento, "/", nombre_base, "_", dataset, "_venn_true_stringtie.png")
      #     png(png_file_tf, width = 2000, height = 2000, res = 300)
      #     grid::grid.draw(venn_true_false)
      #     dev.off()
      #     cat("\nDiagrama True-False guardado como:", png_file_tf)
      #   } else {
      #     cat("\nNo hay suficientes datos para crear el diagrama True-False para dataset", dataset)
      #   }
      # 
      #   # Verificar que hay datos para el diagrama de tres conjuntos
      #   if (length(eventos_true) > 0 || length(eventos_false) > 0 || length(eventos_false_stringtie) > 0) {
      #     # Crear Venn diagram para true vs false vs false_stringtie
      #     venn_tres <- crear_venn(
      #       sets = list(
      #         True = eventos_true,
      #         False = eventos_false,
      #         FalseStringtie = eventos_false_stringtie
      #       ),
      #       nombres = c("NovelSS-True", "NovelSS-False", "NovelSS-False-Stringtie"),
      #       titulo = paste0("Comparación tres tipos - Dataset ", dataset, " (", config$name, ") en ", evento)
      #     )
      # 
      #     # Guardar Venn diagram de tres conjuntos
      #     png_file_tres <- paste0("diagramas_JCEC_", evento, "/", nombre_base, "_", dataset, "_venn_tres_tipos.png")
      #     png(png_file_tres, width = 2000, height = 2000, res = 300)
      #     grid::grid.draw(venn_tres)
      #     dev.off()
      #     cat("\nDiagrama de tres tipos guardado como:", png_file_tres)
      #   } else {
      #     cat("\nNo hay suficientes datos para crear el diagrama de tres tipos para dataset", dataset)
      #   }
      # }
      # 
      if(config$name != "analysis8" && config$name != "analysis9" && config$name != "analysis12"){
        # --- INICIO: BLOQUE PARA GENERAR EXCEL CONSOLIDADO ---
        # (Este bloque reemplaza tu sección comentada original)
        cat("\n\n--- Preparando Excel consolidado ---")
        
        # 1. Recolectar TODOS los ID_region únicos de esta config/evento
        todos_eventos_combinados <- character(0)
        for (tipo in tipos_archivos) {
          for (dataset in datasets) {
            df_actual <- resultados_por_tipo[[tipo]][[dataset]]
            # Verificar que sea dataframe, tenga filas y la columna ID_region
            if (is.data.frame(df_actual) && nrow(df_actual) > 0 && "ID_region" %in% names(df_actual)) {
              # Asegurarse que no añadimos NAs si existen en ID_region
              ids_validos <- df_actual$ID_region[!is.na(df_actual$ID_region)]
              if(length(ids_validos) > 0) {
                todos_eventos_combinados <- c(todos_eventos_combinados, ids_validos)
              }
            }
          }
        }
        todos_eventos_unicos <- unique(todos_eventos_combinados)
        cat("\nTotal de eventos únicos encontrados en todas las combinaciones:", length(todos_eventos_unicos))
        
        # Solo proceder si se encontraron eventos únicos
        if (length(todos_eventos_unicos) > 0) {
          
          # 2. Crear el data frame base para la comparación
          datos_comparacion <- data.frame(ID_region = todos_eventos_unicos, stringsAsFactors = FALSE)
          
          # 3. Añadir columnas de presencia e IncLevelDifference para CADA dataset y TIPO
          for (tipo in tipos_archivos) {
            for (dataset in datasets) {
              # Nombres de las nuevas columnas
              presencia_col <- paste0("presente_", dataset, "_", tipo)
              inclevel_col <- paste0("IncLevelDiff_", dataset, "_", tipo)
              
              # Inicializar columnas
              datos_comparacion[[presencia_col]] <- FALSE
              datos_comparacion[[inclevel_col]] <- NA_real_ # Usar NA específico para numérico
              
              # Obtener los datos filtrados para esta combinación específica
              df_actual <- resultados_por_tipo[[tipo]][[dataset]]
              
              # Si hay datos válidos para esta combinación, rellenar la información
              if (is.data.frame(df_actual) && nrow(df_actual) > 0 && "ID_region" %in% names(df_actual)) {
                
                # Usar match para encontrar correspondencias eficientemente
                # Asegurarse de trabajar solo con IDs no-NA de df_actual
                idx_df_validos <- !is.na(df_actual$ID_region)
                eventos_actuales_validos <- df_actual$ID_region[idx_df_validos]
                
                if (length(eventos_actuales_validos) > 0) {
                  indices_match_comparacion <- match(eventos_actuales_validos, datos_comparacion$ID_region)
                  
                  # Filtrar NAs que podrían resultar si un ID no está en datos_comparacion (no debería pasar)
                  indices_validos_comparacion <- indices_match_comparacion[!is.na(indices_match_comparacion)]
                  # Obtener los índices correspondientes en el df_actual *original* que sí tuvieron match
                  indices_validos_df_original <- which(idx_df_validos)[!is.na(indices_match_comparacion)]
                  
                  
                  if(length(indices_validos_comparacion) > 0) {
                    # Marcar presencia
                    datos_comparacion[[presencia_col]][indices_validos_comparacion] <- TRUE
                    
                    # Añadir IncLevelDifference si la columna existe
                    if ("IncLevelDifference" %in% names(df_actual)) {
                      # Intentar convertir a numérico robustamente
                      inclevel_values <- suppressWarnings(as.numeric(df_actual$IncLevelDifference[indices_validos_df_original]))
                      # Asignar los valores convertidos (serán NA si la conversión falla)
                      datos_comparacion[[inclevel_col]][indices_validos_comparacion] <- inclevel_values
                    } else {
                      # Advertir solo una vez por combinación si falta la columna
                      if (!exists("warned_inclevel", where = environment())) {
                        cat("\n ¡ADVERTENCIA! Columna 'IncLevelDifference' no encontrada en los datos de:", tipo, dataset)
                        assign("warned_inclevel", TRUE, envir = environment())
                      }
                    }
                  }
                }
              }
            } # Fin loop interno dataset (relleno info)
          } # Fin loop interno tipo (relleno info)
          
          # 4. Añadir información de genes (geneSymbol, chr, strand) - Tomarla de la primera fuente donde aparezca
          datos_comparacion$geneSymbol <- NA_character_
          datos_comparacion$chr <- NA_character_
          datos_comparacion$strand <- NA_character_
          
          # Crear un lookup rápido para la información básica (más eficiente que buscar en cada iteración)
          info_basica_lookup <- list()
          for (tipo in tipos_archivos) {
            for (dataset in datasets) {
              df_actual <- resultados_por_tipo[[tipo]][[dataset]]
              if (is.data.frame(df_actual) && nrow(df_actual) > 0 && "ID_region" %in% names(df_actual)) {
                # Asegurar que las columnas necesarias existen
                if (!"geneSymbol" %in% names(df_actual)) df_actual$geneSymbol <- NA_character_
                if (!"chr" %in% names(df_actual)) df_actual$chr <- NA_character_
                if (!"strand" %in% names(df_actual)) df_actual$strand <- NA_character_
                
                # Guardar solo las columnas necesarias indexadas por ID_region (la primera aparición si hay duplicados)
                df_info <- df_actual[!is.na(df_actual$ID_region) & !duplicated(df_actual$ID_region),
                                     c("ID_region", "geneSymbol", "chr", "strand")]
                if (nrow(df_info) > 0) {
                  # Convertir a lista nombrada para acceso rápido
                  temp_list <- split(df_info[, -1], df_info$ID_region) # Crea lista donde cada elemento es un df de 1 fila
                  info_basica_lookup <- c(info_basica_lookup, temp_list)
                  # Mantener solo la primera vez que aparece un ID si hay solapamiento entre archivos
                  info_basica_lookup <- info_basica_lookup[!duplicated(names(info_basica_lookup))]
                }
              }
            }
          }
          
          
          # Rellenar usando el lookup
          ids_a_buscar <- datos_comparacion$ID_region
          indices_en_lookup <- match(ids_a_buscar, names(info_basica_lookup))
          
          for(i in 1:nrow(datos_comparacion)) {
            idx_lookup <- indices_en_lookup[i]
            if (!is.na(idx_lookup)) {
              info <- info_basica_lookup[[idx_lookup]]
              # Asignar si la info no es NA
              if (!is.na(info$geneSymbol[1])) datos_comparacion$geneSymbol[i] <- info$geneSymbol[1]
              if (!is.na(info$chr[1])) datos_comparacion$chr[i] <- info$chr[1]
              if (!is.na(info$strand[1])) datos_comparacion$strand[i] <- info$strand[1]
            }
          }
          
          
          # 5. Preparar la lista de hojas para Excel
          hojas_excel <- list()
          # Añadir la hoja de comparación primero
          hojas_excel[["comparacion_eventos"]] <- datos_comparacion
          
          # Añadir una hoja por cada dataset/tipo original con los datos filtrados
          for (tipo in tipos_archivos) {
            for (dataset in datasets) {
              nombre_hoja <- paste0("eventos_", dataset, "_", tipo)
              df_hoja <- resultados_por_tipo[[tipo]][[dataset]]
              
              # Añadir la hoja incluso si está vacía, con un mensaje claro
              if (!is.data.frame(df_hoja) || nrow(df_hoja) == 0) {
                hojas_excel[[nombre_hoja]] <- data.frame(Mensaje = paste("No se encontraron eventos significativos para", dataset, tipo, "con config", config$name))
              } else {
                # Considera convertir todo a caracter si write_xlsx da problemas con tipos mixtos
                # tryCatch({ df_hoja[] <- lapply(df_hoja, as.character) }, error = function(e) {})
                hojas_excel[[nombre_hoja]] <- df_hoja
              }
            }
          }
          
          # 6. Guardar el archivo Excel
          archivo_excel <- file.path(paste0("resultados_excel_", evento), paste0(nombre_base, "_consolidado.xlsx"))
          tryCatch({
            write_xlsx(hojas_excel, archivo_excel)
            cat("\n   Excel consolidado guardado en:", archivo_excel)
          }, error = function(e) {
            cat("\n¡ERROR! No se pudo guardar el archivo Excel:", archivo_excel, "-", e$message)
            # Opcional: Intenta guardar como CSV como respaldo
            csv_file <- sub("\\.xlsx$", "_comparacion.csv", archivo_excel)
            tryCatch({
              write.csv(datos_comparacion, csv_file, row.names = FALSE, quote = TRUE, na = "")
              cat("\n   Hoja de comparación guardada como CSV de respaldo en:", csv_file)
            }, error = function(e_csv){
              cat("\n¡ERROR! Tampoco se pudo guardar el CSV de respaldo:", csv_file, "-", e_csv$message)
            })
          })
          
        } else {
          cat("\nNo se encontraron eventos únicos en ninguna combinación para", config$name, evento, "- No se generará archivo Excel.")
        } # Fin if hay eventos únicos
        
        # --- FIN: BLOQUE PARA GENERAR EXCEL CONSOLIDADO ---
        
    }  
      
      
      
      cat(paste0("\n=== Fin de ", config$name, " para evento ", evento, " ==="))
    } # Fin loop configs
    cat(paste0("\n======= Fin del procesamiento para eventos de tipo ", evento, " ======="))
  } # Fin loop tipos_eventos
  
  cat("\n\nAnálisis completo para todos los tipos de eventos!")
}

# Ejecutar el análisis

# Definir los datasets a analizar (A, B, D, E, F)
datasets <- c("A", "B", "D", "E", "F")
#datasets <- c("A")
# Definir tipos de archivos (novelSStrue, novelSSfalse, novelSSfalse_stringtie)
#tipos_archivos <- c("novelSStrue", "novelSSfalse", "novelSSfalse_stringtie")
tipos_archivos <- c("novelSSfalse_stringtie")
# Definir tipos de eventos de splicing
tipos_eventos <- c("SE", "MXE", "RI", "A5SS", "A3SS")
#tipos_eventos <- c("A3SS")

analizar_multiple_novelss(datasets, tipos_archivos, tipos_eventos)
