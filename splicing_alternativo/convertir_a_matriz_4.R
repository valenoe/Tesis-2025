# Script para extraer valores PSI de eventos de splicing y unificarlos por ID_region
# Cargar librerías necesarias
library(readr)
library(dplyr)
library(stringr)
library(tidyr)

# Función para extraer valores PSI de eventos de splicing y unificarlos por ID_region
procesar_eventos_splicing <- function(n_filtro, prefijo_salida = NULL) {
# Definir los tipos de eventos de splicing y las letras
eventos <- c("SE", "RI", "MXE", "A5SS", "A3SS")
letras <- c("A", "B", "D", "E", "F")

# Crear una lista para almacenar dataframes por tipo de evento
eventos_df <- list()

# Procesar cada tipo de evento de forma independiente
for (evento in eventos) {
  cat("\n=============================================\n")
  cat("Procesando evento:", evento, "\n")
  cat("=============================================\n")
  
  # Lista para almacenar dataframes de cada letra para este evento específico
  letras_df <- list()
  
  # Procesar cada letra para este evento específico
  for (letra in letras) {
    # Construir el nombre de archivo según el patrón
    nombre_archivo <- paste0("../novelSSfalse_stringtie_", letra, "_analysis",n_filtro,"_", evento, ".MATS.JCEC.txt")
    
    # Verificar si el archivo existe
    if (file.exists(nombre_archivo)) {
      tryCatch({
        # Leer el archivo
        df <- read_delim(nombre_archivo, delim = "\t", col_types = cols(.default = "c"), show_col_types = FALSE)
        
        # Verificar si las columnas necesarias existen
        if (all(c("IncLevel1", "IncLevel2", "ID_region") %in% colnames(df))) {
          # Extraer valores PSI de IncLevel1 (treatment) e IncLevel2 (control)
          df <- df %>%
            mutate(
              # Para tratamiento (IncLevel1)
              PSI_1 = sapply(strsplit(IncLevel1, ","), function(x) if(length(x) >= 1) trimws(x[1]) else NA),
              PSI_2 = sapply(strsplit(IncLevel1, ","), function(x) if(length(x) >= 2) trimws(x[2]) else NA),
              PSI_3 = sapply(strsplit(IncLevel1, ","), function(x) if(length(x) >= 3) trimws(x[3]) else NA),
              PSI_4 = sapply(strsplit(IncLevel1, ","), function(x) if(length(x) >= 4) trimws(x[4]) else NA),
              
              # Para control (IncLevel2)
              PSI_CTRL1 = sapply(strsplit(IncLevel2, ","), function(x) if(length(x) >= 1) trimws(x[1]) else NA),
              PSI_CTRL2 = sapply(strsplit(IncLevel2, ","), function(x) if(length(x) >= 2) trimws(x[2]) else NA),
              PSI_CTRL3 = sapply(strsplit(IncLevel2, ","), function(x) if(length(x) >= 3) trimws(x[3]) else NA),
              PSI_CTRL4 = sapply(strsplit(IncLevel2, ","), function(x) if(length(x) >= 4) trimws(x[4]) else NA)
            )
          
          # Convertir columnas PSI a numérico
          columnas_psi <- c("PSI_1", "PSI_2", "PSI_3", "PSI_4", "PSI_CTRL1", "PSI_CTRL2", "PSI_CTRL3", "PSI_CTRL4")
          df <- df %>%
            mutate(across(all_of(columnas_psi), as.numeric))
          
          # Seleccionar solo las columnas que nos interesan y renombrarlas con prefijo de la letra
          df_reducido <- df %>%
            select(ID_region, 
                   !!paste0("PSI_", letra, "1") := PSI_1, 
                   !!paste0("PSI_", letra, "2") := PSI_2,
                   !!paste0("PSI_", letra, "3") := PSI_3,
                   !!paste0("PSI_", letra, "4") := PSI_4,
                   !!paste0("PSI_CTRL1") := PSI_CTRL1,
                   !!paste0("PSI_CTRL2") := PSI_CTRL2,
                   !!paste0("PSI_CTRL3") := PSI_CTRL3,
                   !!paste0("PSI_CTRL4") := PSI_CTRL4)
          
          # Añadir a la lista para este evento específico
          letras_df[[letra]] <- df_reducido
          
          cat("Archivo procesado para", evento, "letra", letra, ":", nombre_archivo, "\n")
          cat("  Número de filas:", nrow(df_reducido), "\n")
        } else {
          cat("Las columnas necesarias no existen en el archivo:", nombre_archivo, "\n")
        }
      }, error = function(e) {
        cat("Error al procesar el archivo", nombre_archivo, ":", e$message, "\n")
      })
    } else {
      cat("El archivo", nombre_archivo, "no existe y será omitido.\n")
    }
  }
  
  if (length(letras_df) > 0) {
    cat("\nCombinando datos para el evento", evento, "\n")
    cat("Archivos encontrados para letras:", paste(names(letras_df), collapse=", "), "\n")
    
    # Extraer los ID_region de todos los dataframes para este evento específico
    todos_ids <- unique(unlist(lapply(letras_df, function(df) df$ID_region)))
    cat("Total de ID_region únicos para este evento:", length(todos_ids), "\n")
    
    # Crear un dataframe base con todos los ID_region para este evento específico
    df_base <- data.frame(ID_region = todos_ids)
    
    # 1. Primero, manejar las columnas de control de manera más robusta
    # Identificar todas las columnas de control en todos los dataframes
    columnas_ctrl_all <- unique(unlist(lapply(letras_df, function(df) {
      grep("^PSI_CTRL", names(df), value = TRUE)  
    })))
    
    # Para cada columna de control
    for (col_ctrl in columnas_ctrl_all) {
      # Vector temporal para almacenar valores para cada ID_region
      valores_col <- rep(NA, nrow(df_base))
      names(valores_col) <- df_base$ID_region
      
      # Para cada letra, obtener los valores no-NA para esta columna de control
      for (letra in names(letras_df)) {
        # Si esta letra tiene esta columna de control
        if (col_ctrl %in% names(letras_df[[letra]])) {
          # Obtener los valores e IDs
          valores_letra <- letras_df[[letra]][[col_ctrl]]
          ids_letra <- letras_df[[letra]]$ID_region
          
          # Solo para IDs que todavía tienen NA en el vector temporal
          for (i in 1:length(ids_letra)) {
            id <- ids_letra[i]
            # Si tenemos un valor y el ID está en nuestra lista y aún es NA
            if (!is.na(id) && id %in% names(valores_col) && is.na(valores_col[id])) {
              valor <- valores_letra[i]
              # Solo asignar si no es NA y no es "NS"
              if (!is.na(valor) && valor != "NS") {
                valores_col[id] <- valor
              }
            }
          }
        }
      }
      
      # Añadir esta columna al dataframe base
      df_base[[col_ctrl]] <- valores_col[df_base$ID_region]
    }
    
    # 2. Ahora, manejar las columnas PSI específicas de cada letra
    for (letra in names(letras_df)) {
      columnas_letra <- grep(paste0("^PSI_", letra), names(letras_df[[letra]]), value = TRUE)
      if (length(columnas_letra) > 0) {
        df_letra <- letras_df[[letra]] %>% select(ID_region, all_of(columnas_letra))
        df_base <- left_join(df_base, df_letra, by = "ID_region")
        cat("Columnas añadidas para la letra:", letra, "\n")
      }
    }
    
    # 3. Añadir la columna de tipo de evento
    df_base$Tipo_Evento <- evento
    
    # 4. Verificar si hay NAs en columnas de control y reportar
    columnas_ctrl_en_base <- grep("^PSI_CTRL", names(df_base), value = TRUE)
    nas_en_ctrl <- sapply(columnas_ctrl_en_base, function(col) sum(is.na(df_base[[col]])))
    
    if (sum(nas_en_ctrl) > 0) {
      cat("ADVERTENCIA: Todavía hay valores NA en columnas de control:\n")
      print(nas_en_ctrl)
    }
    
    # 5. Reemplazar NA con "NS", pero solo en columnas que no son de control
    # (esto es opcional, depende de si quieres mantener NAs en columnas de control)
    columnas_no_ctrl <- setdiff(names(df_base), c("ID_region", "Tipo_Evento", columnas_ctrl_en_base))
    for (col in columnas_no_ctrl) {
      df_base[[col]][is.na(df_base[[col]])] <- "NS"
    }
    
    # 6. Añadir a la lista de eventos manteniendo separados los diferentes tipos de eventos
    eventos_df[[evento]] <- df_base
    
    cat("Combinación completada para el evento", evento, "\n")
    cat("Número de filas en el resultado combinado:", nrow(df_base), "\n\n")
  } else {
    cat("No se encontraron archivos para el evento:", evento, "\n\n")
  }
}


# Verificar que se hayan procesado algunos eventos
if (length(eventos_df) == 0) {
  stop("No se encontraron archivos. Verifica que los archivos estén en el directorio de trabajo correcto.")
}

# Combinar todos los dataframes de eventos, manteniendo los eventos separados en el resultado final
datos_combinados <- bind_rows(eventos_df)

# Ordenar por tipo de evento y luego por ID_region
datos_combinados <- datos_combinados %>%
  arrange(Tipo_Evento, ID_region)

# Guardar en formato CSV
nombre_salida_csv <- paste0("Eventos_Splicing_Unificados_por_ID_",prefijo_salida,".csv")
write_csv(datos_combinados, nombre_salida_csv)

cat("\n¡Proceso completado! Se guardó el archivo:", nombre_salida_csv, "\n")
cat("Número total de registros:", nrow(datos_combinados), "\n")
cat("Tipos de eventos encontrados:", paste(unique(datos_combinados$Tipo_Evento), collapse=", "), "\n")

# Generar un resumen de los datos procesados
resumen <- datos_combinados %>%
  group_by(Tipo_Evento) %>%
  summarise(Cantidad = n(), .groups = "drop")

cat("\nResumen por tipo de evento:\n")
print(resumen)

# También podemos contar cuántos ID_region tienen datos de cada letra
columnas_por_letra <- list()
for (letra in letras) {
  columnas_por_letra[[letra]] <- grep(paste0("^PSI_", letra), names(datos_combinados), value = TRUE)
}

cat("\nVerificando presencia de datos por letra...\n")
for (letra in letras) {
  if (length(columnas_por_letra[[letra]]) > 0) {
    # Crear una columna que indique si hay datos para esta letra (no igual a "NS")
    datos_combinados <- datos_combinados %>%
      mutate(!!paste0("tiene_", letra) := rowSums(select(., all_of(columnas_por_letra[[letra]])) != "NS") > 0)
    cat("  Letra", letra, "- columnas encontradas:", length(columnas_por_letra[[letra]]), "\n")
  } else {
    cat("  Letra", letra, "- no se encontraron columnas\n")
  }
}

# Contar cuántos ID_region tienen datos de cada letra por tipo de evento
resumen_letras <- datos_combinados %>%
  group_by(Tipo_Evento) %>%
  summarise(across(starts_with("tiene_"), sum), .groups = "drop")

cat("\nResumen de presencia de datos por letra y tipo de evento:\n")
print(resumen_letras)

# Opcionalmente, guardar también un resumen
write_csv(resumen_letras, paste0("Resumen_Letras_por_Evento_",prefijo_salida,".csv"))
cat("\nSe guardó un resumen en: Resumen_Letras_por_Evento_",prefijo_salida,".csv\n")

}


#datos_filtro7 <- procesar_eventos_splicing("7", "psi_02")
#datos_filtro6 <- procesar_eventos_splicing("6", "psi_01")
#datos_filtro8 <- procesar_eventos_splicing("8", "psi_00")
datos_filtro9 <- procesar_eventos_splicing("9", "psi_00_40")
