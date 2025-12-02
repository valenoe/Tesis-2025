# Script para combinar archivos de splicing alternativo
# Cargar librerías necesarias


library(readr)
library(dplyr)
library(writexl)


unir_set <- function(n_filtro, prefijo_salida = NULL) {
  
  # Definir los tipos de eventos de splicing y las letras
  eventos <- c("SE", "RI", "MXE", "A5SS", "A3SS")
  letras <- c("A", "B", "D", "E", "F")
  
  # Crear una lista para almacenar todos los dataframes
  todos_df <- list()
  
  # Recorrer todas las combinaciones de letras y eventos
  for (letra in letras) {
    for (evento in eventos) {
      # Construir el nombre de archivo según el patrón
      nombre_archivo <- paste0("../novelSSfalse_stringtie_", letra, "_analysis",n_filtro,"_", evento, ".MATS.JCEC.txt")
      
      # Verificar si el archivo existe
      if (file.exists(nombre_archivo)) {
        tryCatch({
          # Leer el archivo
          df <- read_delim(nombre_archivo, delim = "\t", col_types = cols(.default = "c"), show_col_types = FALSE)        
          # Añadir columnas para identificar el tipo de archivo
          df$Tipo_Evento <- evento
          df$Letra <- letra
          
          # Añadir a la lista
          todos_df[[paste(letra, evento, sep = "_")]] <- df
          
          cat("Archivo procesado:", nombre_archivo, "\n")
        }, error = function(e) {
          cat("Error al procesar el archivo", nombre_archivo, ":", e$message, "\n")
        })
      } else {
        cat("El archivo", nombre_archivo, "no existe y será omitido.\n")
      }
    }
  }
  
  # Verificar que se hayan cargado algunos archivos
  if (length(todos_df) == 0) {
    stop("No se encontró ningún archivo. Verifica que los archivos estén en el directorio de trabajo correcto.")
  }
  
  # Intentar combinar todos los dataframes
  # Primero verificamos que todos tengan las mismas columnas o ajustamos según sea necesario
  nombres_columnas <- unique(unlist(lapply(todos_df, colnames)))
  
  # # Convertir todas las columnas numéricas que puedan tener inconsistencias a character
  # columnas_problematicas <- c("IJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_1", "SJC_SAMPLE_2", 
  #                             "IncLevel1", "IncLevel2", "GeneID", "geneSymbol")
  
  for (i in seq_along(todos_df)) {
    # Añadir columnas faltantes
    cols_faltantes <- setdiff(nombres_columnas, colnames(todos_df[[i]]))
    if (length(cols_faltantes) > 0) {
      for (col in cols_faltantes) {
        todos_df[[i]][[col]] <- NA
      }
    }
    
    # # Convertir columnas problemáticas a character
    # for (col in intersect(columnas_problematicas, colnames(todos_df[[i]]))) {
    #   todos_df[[i]][[col]] <- as.character(todos_df[[i]][[col]])
    # }
  }
  
  # Ahora intentamos combinar los dataframes con tipos de datos consistentes
  datos_combinados <- bind_rows(todos_df)
  
  # Lista de columnas numéricas que mencionaste
  columnas_numericas <- c(
    "ID", "exonStart_0base", "exonEnd", 
    "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
    "ID.1", "IncFormLen", "SkipFormLen", 
    "PValue", "FDR", "IncLevelDifference", 
    "riExonStart_0base", "riExonEnd", 
    "X1stExonStart_0base", "X1stExonEnd", 
    "X2ndExonStart_0base", "X2ndExonEnd", 
    "longExonStart_0base", "longExonEnd", 
    "shortES", "shortEE", "flankingES", "flankingEE"
  )
  
  # Asegurarte que existan en el dataframe (por si algún tipo de evento no las tiene)
  columnas_a_convertir <- intersect(columnas_numericas, colnames(df))
  
  # Convertirlas a numeric
  df <- df %>%
    mutate(across(all_of(columnas_a_convertir), as.numeric))
  
  # Ordenar y reorganizar columnas si es necesario
  # Movemos las columnas de identificación al principio
  cols_id <- c("Tipo_Evento", "Letra")
  otros_cols <- setdiff(colnames(datos_combinados), cols_id)
  datos_combinados <- datos_combinados[, c(cols_id, otros_cols)]
  
  # Separar los datos por letra para guardar en diferentes hojas
  # Primero creamos una lista para almacenar los dataframes separados por letra
  datos_por_letra <- list()
  
  for (letra in letras) {
    # Filtrar los datos para la letra actual
    datos_letra <- datos_combinados %>% filter(Letra == letra)
    
    # Si hay datos para esta letra, guardarlos en la lista
    if (nrow(datos_letra) > 0) {
      datos_por_letra[[letra]] <- datos_letra
    }
  }
  
  # Guardar los dataframes en un archivo Excel con una hoja por letra
  nombre_salida <- paste0("Eventos_Splicing_Combinados_novelSSfalse_stringtie_",prefijo_salida,".xlsx")
  write_xlsx(datos_por_letra, nombre_salida)
  
  # Guardar cada hoja como un CSV separado
  for (letra in names(datos_por_letra)) {
    nombre_csv <- paste0("Eventos_Splicing_", letra, "_novelSSfalse_stringtie_", prefijo_salida, ".csv")
    write_csv(datos_por_letra[[letra]], nombre_csv)
  }
  
  
  cat("¡Proceso completado! Se guardó el archivo:", nombre_salida, "\n")
  cat("Número total de registros:", nrow(datos_combinados), "\n")
  cat("Número de archivos procesados:", length(todos_df), "\n")
  cat("Hojas creadas en el Excel:", paste(names(datos_por_letra), collapse = ", "), "\n")
  
  # Mostrar resumen de eventos por letra
  resumen <- datos_combinados %>%
    group_by(Letra, Tipo_Evento) %>%
    summarise(Cantidad = n(), .groups = "drop")
  
  print(n=25, resumen)
  
}

unir_set("9", "psi_00_40_para_sashimis_heatmap")
#unir_set("11", "psi_02_40")

