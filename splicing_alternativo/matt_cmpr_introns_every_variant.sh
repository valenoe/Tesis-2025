#!/bin/bash
# Rutas de referencia (ajusta si es necesario)
GTF=/mnt/disco_2/valery/objetivo_1/datos_humano/gffcmp.annotated.corrected_sin_random.ENRIQUECIDO.biotype.gtf
FA=/mnt/disco_2/valery/objetivo_1/datos_humano/GRCh38.p14.genome.fa

# Letras y eventos
LETRAS=("A" "B" "D" "E" "F")
EVENTOS=("RI")

# Carpeta base donde están los archivos originales
BASE=/mnt/disco_3/valery/resultados_tesis/MATT/tablas_para_matt_counts_10

for L in "${LETRAS[@]}"; do
  for E in "${EVENTOS[@]}"; do
    FILE="matt_format_${L}_${E}_analysis8.tsv"
    SRC="${BASE}/${FILE}"
    
    if [[ -f "$SRC" ]]; then
      # Crear carpeta destino
      DEST_DIR="/mnt/disco_3/valery/resultados_tesis/MATT/${E}_${L}"
      mkdir -p "$DEST_DIR"
      
      # Copiar archivo
      cp "$SRC" "$DEST_DIR/"
      
      # Movernos a la carpeta de trabajo
      cd "$DEST_DIR"
      echo ">>> Procesando $FILE en $DEST_DIR"
      
      # 1) Ejecutar def_cats + add_cols
      matt def_cats "$FILE" GROUP \
        'inclusion=FDR[0,0.05] IncLevelDifference[0.2,inf]' \
        'exclusion=FDR[0,0.05] IncLevelDifference[-inf,-0.2]' \
        'background=IncLevelDifference[-0.05,0.05]' \
      | matt add_cols "$FILE" -
      
      # 2) Ejecutar cmpr_introns (cambio principal aquí)
      matt cmpr_introns "$FILE" RI_START RI_END CHROM STRAND GENE_ID \
        "$GTF" "$FA" Hsap 150 GROUP[inclusion,exclusion,background] \
        "analisis_comparativo_${L}_${E}" -notrbts
        
    else
      echo "Archivo no encontrado: $SRC"
    fi
  done
done
