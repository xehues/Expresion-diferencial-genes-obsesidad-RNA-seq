#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/../.."

RUN_DIR="${RUN_DIR:-resultados/STAR_Salmon_edgeR}"


# ==============================================================================
# 1. CREACION DE LA CARPETA DE RESULTADOS
# ==============================================================================

if [ -d "$RUN_DIR/Quant_STAR_Salmon_solapamiento" ]; then
    echo "Ya existe una cuantificacion. Utiliza otro RUN_DIR."
    exit 1
fi

mkdir -p "$RUN_DIR/Quant_STAR_Salmon_solapamiento"


# ==============================================================================
# 2. CUANTIFICACION CON SALMON
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "Cuantificando: $i"

    # Comprobacion basica del archivo BAM
    samtools quickcheck -v \
        "$RUN_DIR/STAR_solapamiento/$i/Aligned.out.bam"

    salmon quant \
        -t datos/referencias/Referencia.fasta \
        -l A \
        -a "$RUN_DIR/STAR_solapamiento/$i/Aligned.out.bam" \
        --incompatPrior 1.0 \
        -p 2 \
        -o "$RUN_DIR/Quant_STAR_Salmon_solapamiento/$i"

done


# ==============================================================================
# 3. CONSULTA DE LOS RESULTADOS
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "========== $i =========="

    awk -F '\t' 'NR>1 {suma+=$5} END {
        print "Fragmentos cuantificados:", suma
    }' "$RUN_DIR/Quant_STAR_Salmon_solapamiento/$i/quant.sf"

done
