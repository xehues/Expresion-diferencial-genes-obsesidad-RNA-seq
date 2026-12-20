#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/../.."

THREADS="${THREADS:-1}"

QC_DIR="resultados/1_control_calidad"

INPUT_DIR="$QC_DIR/FASTQ_Sincronizados"

mkdir -p "$QC_DIR/Quality/Raw"
mkdir -p "$QC_DIR/Quality/Sincronizados"
mkdir -p "$INPUT_DIR"


# ==============================================================================
# 1. CONTROL DE CALIDAD DE LAS LECTURAS ORIGINALES
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "Control de calidad: $i"

    fastqc \
        "datos/FASTQ/${i}_R1.fastq.gz" \
        "datos/FASTQ/${i}_R2.fastq.gz" \
        --outdir "$QC_DIR/Quality/Raw" \
        -t "$THREADS"

done

multiqc "$QC_DIR/Quality/Raw" \
    -o "$QC_DIR/Quality/MultiQC_Raw" \
    --force


# ==============================================================================
# 2. CORRECCION Y VERIFICACION DE LOS FASTQ
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "Preparando: $i"

    # Eliminamos las copias de lecturas ubicadas en el archivo contrario
    for mate in 1 2; do

        zcat "datos/FASTQ/${i}_R${mate}.fastq.gz" | \
        awk -v mate="$mate" '
            NR%4==1 {
                conservar=($1 ~ ("/" mate "$"))
            }
            conservar
        ' | gzip -c > \
        "$INPUT_DIR/${i}_R${mate}_sync.fastq.gz"

    done

    # Verificamos las parejas y aleatorizamos su orden
    python3 scripts/1_control_calidad/verificar_pares.py \
        "$INPUT_DIR/${i}_R1_sync.fastq.gz" \
        "$INPUT_DIR/${i}_R2_sync.fastq.gz" \
        --shuffle-to \
        "$INPUT_DIR/${i}_R1.fastq.gz" \
        "$INPUT_DIR/${i}_R2.fastq.gz"

done


# ==============================================================================
# 3. CONTROL DE CALIDAD DE LAS LECTURAS SINCRONIZADAS
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    fastqc \
        "$INPUT_DIR/${i}_R1.fastq.gz" \
        "$INPUT_DIR/${i}_R2.fastq.gz" \
        --outdir "$QC_DIR/Quality/Sincronizados" \
        -t "$THREADS"

done

multiqc "$QC_DIR/Quality/Sincronizados" \
    -o "$QC_DIR/Quality/MultiQC_Sincronizados" \
    --force

echo "Control de calidad finalizado."
echo "FASTQ corregidos disponibles en: $INPUT_DIR"
