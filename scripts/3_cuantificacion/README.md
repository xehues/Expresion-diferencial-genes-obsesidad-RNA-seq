# Cuantificación mediante Salmon a partir de alineamientos STAR

Este directorio contiene el script utilizado para realizar
la cuantificación de transcritos mediante Salmon en modo
alineamiento, utilizando archivos BAM generados previamente
con STAR.

## Script

- `STAR_Salmon.sh`: cuantificación de transcritos a partir
  de alineamientos BAM mediante Salmon.

## Archivos de entrada

El procedimiento utiliza:

- Archivos BAM generados mediante STAR.
- `Referencia.fasta`: secuencias de referencia.
- `datos/muestras.txt`: listado de muestras que se procesarán.

## Procedimiento

1. Se establece el directorio de resultados.
2. Se comprueba la integridad básica de los archivos BAM
   mediante `samtools quickcheck`.
3. Se ejecuta Salmon en modo alineamiento.
4. Se generan las cuantificaciones por transcrito.
5. Se calcula la suma de los fragmentos estimados
   mediante el campo `NumReads` de `quant.sf`.

## Resultados

Los resultados se almacenan en:

`resultados/STAR_Salmon_edgeR/Quant_STAR_Salmon_solapamiento/`

Cada muestra dispone de su correspondiente archivo `quant.sf`.

## Relación con los pipelines

Este procedimiento utiliza alineamientos generados mediante
STAR y cuantificación posterior con Salmon.

Se diferencia del pipeline Salmon + DESeq2, en el que Salmon
procesa directamente los archivos FASTQ mediante mapeo ligero.
