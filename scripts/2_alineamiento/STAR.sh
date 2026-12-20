#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/../.."

RUN_DIR="${RUN_DIR:-resultados/STAR_Salmon_edgeR}"

INPUT_DIR="$RUN_DIR/FASTQ_Sincronizados"

# ==============================================================================
# 1. PREPARACION DE LOS FASTQ
# ==============================================================================

# Evitar sobrescribir alineamientos de ejecuciones anteriores
if [ -d "$RUN_DIR/STAR_solapamiento" ]; then
    echo "Ya existen alineamientos. Utiliza otro RUN_DIR."
    exit 1
fi

mkdir -p "$INPUT_DIR"

# Eliminar las copias de lecturas ubicadas en el archivo contrario
for i in $(cat datos/muestras.txt); do

    echo "Preparando: $i"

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
# 2. GENERACION DEL INDICE STAR
# ==============================================================================

mkdir -p "$RUN_DIR/STAR_index"

STAR \
    --runThreadN 1 \
    --runMode genomeGenerate \
    --genomeDir "$RUN_DIR/STAR_index" \
    --genomeFastaFiles datos/referencias/Referencia.fasta \
    --genomeSAindexNbases 10 \
    --genomeChrBinNbits 12 \
    --outFileNamePrefix "$RUN_DIR/STAR_index/"


# ==============================================================================
# 3. ALINEAMIENTO CON STAR
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "Alineando: $i"

    mkdir -p "$RUN_DIR/STAR_solapamiento/$i"

    STAR \
        --runThreadN 1 \
        --genomeDir "$RUN_DIR/STAR_index" \
        --readFilesIn \
            "$INPUT_DIR/${i}_R1.fastq.gz" \
            "$INPUT_DIR/${i}_R2.fastq.gz" \
        --readFilesCommand zcat \
        --alignIntronMax 1 \
        --outFilterMultimapNmax 100 \
        --winAnchorMultimapNmax 100 \
        --outSAMmultNmax -1 \
        --limitOutSAMoneReadBytes 110000 \
        --alignEndsProtrude 100 ConcordantPair \
        --outSAMtype BAM Unsorted \
        --outFileNamePrefix "$RUN_DIR/STAR_solapamiento/$i/"

done


# ==============================================================================
# 4. CONSULTA DE LOS RESULTADOS
# ==============================================================================

for i in $(cat datos/muestras.txt); do

    echo "========== $i =========="

    grep -E 'Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads unmapped' \
        "$RUN_DIR/STAR_solapamiento/$i/Log.final.out"

done
