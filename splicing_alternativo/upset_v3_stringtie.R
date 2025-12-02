# Cargar librerías necesarias
library(tidyverse)
library(UpSetR)
library(ggplot2)
library(ggplotify)
library(grid)

## Diccionarios ES/EN para este UpSet de eventos
upset_evt_text <- list(
  es = list(
    set_x   = "Número de eventos por comparación",
    main_y  = "Tamaño de la intersección",
    title_pos_incl  = "Intersección de eventos de splicing con mayor inclusión",
    title_neg_incl  = "Intersección de eventos de splicing con menor inclusión",
    saved   = "\nUpSet plot guardado como:"
  ),
  en = list(
    set_x   = "Number of events per comparison",
    main_y  = "Intersection size",
    title_pos_incl  = "Intersection of splicing events with higher inclusion",
    title_neg_incl  = "Intersection of splicing events with lower inclusion",
    saved   = "\nUpSet plot saved as:"
  )
)



crear_upset <- function(lista_eventos, nombre_archivo, lang = c("es","en"),
                        title_kind = c("positive","negative"), color = "#C71F3C") {
  lang <- match.arg(lang)
  title_kind <- match.arg(title_kind)  # "more" (mayor inclusión) o "less" (menor inclusión)
  mapa_sets <- c(
    A = "U5A vs CTRL",
    B = "U5B vs CTRL",
    D = "U5D vs CTRL",
    E = "U5E vs CTRL",
    F = "U5F vs CTRL"
  )
  
  # renombrar las filas
  nombres_orig <- names(lista_eventos)
  names(lista_eventos) <- ifelse(nombres_orig %in% names(mapa_sets),
                                 mapa_sets[nombres_orig],
                                 nombres_orig)
  
  # Crear un dataframe con todos los eventos y marcadores de presencia
  todos_eventos <- unique(unlist(lista_eventos))
  
  # Crear matriz de presencia/ausencia
  matriz_presencia <- matrix(0, nrow = length(todos_eventos), ncol = length(lista_eventos))
  rownames(matriz_presencia) <- todos_eventos
  colnames(matriz_presencia) <- names(lista_eventos)
  
  # Calcular el tamaño máximo de los sets para escalar el eje correctamente
  max_set_size <- max(sapply(lista_eventos, length))
  escala_maxima <- max_set_size * 1.2
  # Añadimos un 25% de espacio extra (puedes ajustar este valor entre 1.2 y 1.4)
  # Esto "empuja" las barras hacia abajo, dejando espacio para los números
  
  # Rellenar matriz
  for (i in 1:length(lista_eventos)) {
    set_name <- names(lista_eventos)[i]
    eventos_en_set <- lista_eventos[[i]]
    if (length(eventos_en_set) > 0) {
      indices <- match(eventos_en_set, rownames(matriz_presencia))
      indices <- indices[!is.na(indices)]
      matriz_presencia[indices, set_name] <- 1
    }
  }
  
  # Convertir a dataframe para UpSetR
  df_presencia <- as.data.frame(matriz_presencia)
  
  titulo     <- if (title_kind == "positive") upset_evt_text[[lang]]$title_pos_incl else upset_evt_text[[lang]]$title_neg_incl
  
  upset_obj <- upset(df_presencia, 
                     sets = colnames(df_presencia),
                     sets.bar.color = "#5cc0c0",
                     order.by = "freq", 
                     empty.intersections = "on",
                     main.bar.color = color,
                     mainbar.y.max = 170,
                     mainbar.y.label = upset_evt_text[[lang]]$main_y,
                     sets.x.label = upset_evt_text[[lang]]$set_x,
                     text.scale = 1,
                     point.size = 2.5,
                     line.size = 1.0,
                     mb.ratio = c(0.6, 0.4),
                     set_size.show = TRUE,
                     matrix.color = color,
                     set_size.scale_max = escala_maxima,
                     set_size.numbers_size = 8)
  
  # Crear y guardar el plot como PNG
  png(nombre_archivo, width = 1400, height = 800, res = 150, bg = "white")
  print(upset_obj)
  grid.text(titulo, 
            x = 0.6, y = 0.95,  # Posición: centro horizontal, arriba
            gp = gpar(fontsize = 13, fontface = "bold"))  
  dev.off()
  
  # También guardar como PDF para mejor calidad
  pdf(gsub("\\.png$", ".pdf", nombre_archivo), width = 14, height = 8, )
  print(upset_obj)
  grid.text(titulo, 
            x = 0.6, y = 0.95,  # Posición: centro horizontal, arriba
            gp = gpar(fontsize = 13, fontface = "bold"))  
  dev.off()
  
  cat("\nUpSet plot guardado como:", nombre_archivo, "y", gsub("\\.png$", ".pdf", nombre_archivo))
  
  return(list(
    total_eventos = length(todos_eventos),
    eventos_por_zona = sapply(lista_eventos, length)
  ))
}

funcion_principal <- function(archivos_lista, psi,direccion = c("all","positive","negative"), lang = c("es","en")) {
  direccion <- match.arg(direccion)
  lang <- match.arg(lang)
  # Validar dirección
  if (!direccion %in% c("all", "positive", "negative")) {
    stop("El parámetro 'direccion' debe ser 'all', 'positive', o 'negative'")
  }
  
  # Leer y combinar los datos
  datos_combinados <- map2_df(names(archivos_lista), archivos_lista, ~ {
    df <- read_csv(.y, show_col_types = FALSE)
    
    # Asegurarse de que exista la columna dPSI
    if (!"IncLevelDifference" %in% colnames(df)) {
      stop(paste("El archivo", .y, "no contiene la columna IncLevelDifference"))
    }
    
    # # Filtrar por dirección de dPSI si es necesario
    # if (direccion == "positive") {
    #   df <- df %>% filter(IncLevelDifference > 0)
    # } else if (direccion == "negative") {
    #   df <- df %>% filter(IncLevelDifference < 0)
    # }
    
    df %>%
      mutate(Zona = .x,
             ID_completo = paste0(Tipo_Evento, "|", ID_region)) %>%
            #ID_completo = ID_region) %>%
      select(Zona, ID_completo, IncLevelDifference)
  })
  
  # SEGUNDO: Filtrar por dirección de dPSI (DESPUÉS de crear ID_completo)
  if (direccion == "positive") {
    datos_combinados <- datos_combinados %>% filter(IncLevelDifference > 0)
  } else if (direccion == "negative") {
    datos_combinados <- datos_combinados %>% filter(IncLevelDifference < 0)
  }
  
  # Crear lista: zona -> conjunto de eventos únicos
  lista_eventos_global <- datos_combinados %>%
    distinct(Zona, ID_completo) %>%
    group_by(Zona) %>%
    summarise(Eventos = list(unique(ID_completo))) %>%
    deframe()
  
  # Determinar sufijo y color según la dirección
  sufijo <- if (direccion == "all") "" else paste0("_", direccion)
  color <- if (direccion == "negative") "#3D71C7" else "#C71F3C"
  
  title_kind <- direccion 
  
  # Crear el UpSet plot
  resultado <- crear_upset(
    lista_eventos_global,
    nombre_archivo = paste0("UpSet_Eventos_Splicing_", psi, sufijo,"_",lang,".png"),
    lang = lang,
    title_kind = title_kind,
    color = color
  )
  
  # Agregar información sobre la dirección a los resultados
  resultado$direccion <- direccion
  
  
  
  return(list(
    datos = datos_combinados,
    eventos = lista_eventos_global,
    estadisticas = resultado
  ))
}

# Primer conjunto de archivos (psi_02)
archivos_psi02 <- list(
  A = "Eventos_Splicing_A_novelSSfalse_stringtie_psi_02.csv",
  B = "Eventos_Splicing_B_novelSSfalse_stringtie_psi_02.csv",
  D = "Eventos_Splicing_D_novelSSfalse_stringtie_psi_02.csv",
  E = "Eventos_Splicing_E_novelSSfalse_stringtie_psi_02.csv",
  F = "Eventos_Splicing_F_novelSSfalse_stringtie_psi_02.csv"
)

# Ejecutar para psi_02 (todos los eventos)
#resultados_psi02_all <- funcion_principal(archivos_psi02, "psi_02", "all")

# Ejecutar para psi_02 (eventos con dPSI positivo)
resultados_psi02_pos_es <- funcion_principal(archivos_psi02, "psi_02", "positive", lang = "es")

# Ejecutar para psi_02 (eventos con dPSI negativo)
resultados_psi02_neg_es <- funcion_principal(archivos_psi02, "psi_02", "negative", lang = "es")
#

# Ejecutar para psi_02 (eventos con dPSI positivo)
resultados_psi02_pos_en <- funcion_principal(archivos_psi02, "psi_02", "positive", lang = "en")

# Ejecutar para psi_02 (eventos con dPSI negativo)
resultados_psi02_neg_en <- funcion_principal(archivos_psi02, "psi_02", "negative", lang = "en")


# # Segundo conjunto de archivos (psi_01)
# archivos_psi01 <- list(
#   A = "Eventos_Splicing_A_novelSSfalse_stringtie_psi_01.csv",
#   B = "Eventos_Splicing_B_novelSSfalse_stringtie_psi_01.csv",
#   D = "Eventos_Splicing_D_novelSSfalse_stringtie_psi_01.csv",
#   E = "Eventos_Splicing_E_novelSSfalse_stringtie_psi_01.csv",
#   F = "Eventos_Splicing_F_novelSSfalse_stringtie_psi_01.csv"
# )
# 
# # Ejecutar para psi_01 (todos los eventos)
# resultados_psi01_all <- funcion_principal(archivos_psi01, "psi_01", "all")
# 
# # Ejecutar para psi_01 (eventos con dPSI positivo)
# resultados_psi01_pos <- funcion_principal(archivos_psi01, "psi_01", "positive")
# 
# # Ejecutar para psi_01 (eventos con dPSI negativo)
# resultados_psi01_neg <- funcion_principal(archivos_psi01, "psi_01", "negative")

# Mostrar resumen de resultados
cat("\n\n--- Resumen de Resultados ---\n\n")

# cat("PSI 0.2 - Todos los eventos:", resultados_psi02_all$estadisticas$total_eventos, "\n")
# cat("PSI 0.2 - Eventos por zona:\n")
# #print(resultados_psi02_all$estadisticas$eventos_por_zona)

cat("\nPSI 0.2 - Eventos positivos:", resultados_psi02_pos_es$estadisticas$total_eventos, "\n")
cat("PSI 0.2 - Eventos positivos por zona:\n")
print(resultados_psi02_pos_es$estadisticas$eventos_por_zona)

cat("\nPSI 0.2 - Eventos negativos:", resultados_psi02_neg_es$estadisticas$total_eventos, "\n")
cat("PSI 0.2 - Eventos negativos por zona:\n")
print(resultados_psi02_neg_es$estadisticas$eventos_por_zona)

# cat("\n\nPSI 0.1 - Todos los eventos:", resultados_psi01_all$estadisticas$total_eventos, "\n")
# cat("PSI 0.1 - Eventos por zona:\n")
# print(resultados_psi01_all$estadisticas$eventos_por_zona)
# 
# cat("\nPSI 0.1 - Eventos positivos:", resultados_psi01_pos$estadisticas$total_eventos, "\n")
# cat("PSI 0.1 - Eventos positivos por zona:\n")
# print(resultados_psi01_pos$estadisticas$eventos_por_zona)
# 
# cat("\nPSI 0.1 - Eventos negativos:", resultados_psi01_neg$estadisticas$total_eventos, "\n")
# cat("PSI 0.1 - Eventos negativos por zona:\n")
# print(resultados_psi01_neg$estadisticas$eventos_por_zona)
# 



