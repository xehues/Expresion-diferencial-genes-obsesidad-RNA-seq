# Pseudoalineamiento y cuantificación mediante Salmon y BBTools

Esta carpeta contiene el script utilizado para realizar
la cuantificación de las muestras Obeso1 y Obeso2 mediante
Salmon, utilizando lecturas previamente sincronizadas
con BBTools cuando ha sido necesario.

Este procedimiento forma parte del pipeline Salmon + DESeq2.

## Script

- **salmon_vBBTools:** realiza la cuantificación de las
  lecturas RNA-seq mediante Salmon, utilizando los archivos
  FASTQ sincronizados cuando corresponde.

## Procedimiento

1. Sincronización de las lecturas paired-end mediante BBTools
   para corregir discrepancias entre R1 y R2.
2. Construcción del índice de Salmon a partir de `Referencia.fasta`.
3. Mapeo ligero y cuantificación de las cinco muestras.
4. Agregación de las abundancias por gen mediante `--geneMap`
   y el archivo `Transcrito_a_Gen.tsv`.
5. Generación de los resultados de cuantificación.

## Resultados

Los resultados se encuentran en:

`resultados/3_cuantificacion/`

Para cada muestra se generan:

- **quant.sf:** cuantificación por transcrito.
- **quant.genes.sf:** cuantificación por gen.

Las tasas de mapeo obtenidas oscilaron entre el 99,85 % y el 100 %.

Estos resultados se utilizan posteriormente para el análisis
de expresión diferencial mediante DESeq2.
