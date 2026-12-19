#!/usr/bin/env bash
# Ejecutar después del QC y elegir exactamente UNA fuente de lecturas.
# Por defecto: sincronizados (sin trimming). Alternativas: trimmomatic, fastp.
set -euo pipefail
cd "$(dirname "$0")/../.."
RUN=resultados/ejecuciones
OUT="$RUN/Entrada_comun"
case "${1:-sincronizados}" in
    trimmomatic) IN="$RUN/Trimmed_Trimmomatic"; TAG="_paired" ;;
    fastp) IN="$RUN/Trimmed_Fastp"; TAG="_paired" ;;
    sincronizados) IN="$RUN/FASTQ_Sincronizados"; TAG="" ;;
    *) echo "Usa trimmomatic, fastp o sincronizados" >&2; exit 1 ;;
esac
mkdir -p "$OUT"
mapfile -t samples < datos/muestras.txt
# Las lecturas simuladas aparecen agrupadas por transcrito. Aleatorizar parejas,
# manteniendo sus IDs juntos, para la inferencia de Salmon.
for i in "${samples[@]}"; do
    python scripts/1_control_calidad/verificar_pares.py \
      "$IN/${i}_R1${TAG}.fastq.gz" "$IN/${i}_R2${TAG}.fastq.gz" \
      --shuffle-to "$OUT/${i}_R1.fastq.gz" "$OUT/${i}_R2.fastq.gz"
done
printf '%s\n' "${1:-sincronizados}" > "$OUT/origen.txt"
