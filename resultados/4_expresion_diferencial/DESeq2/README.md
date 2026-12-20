# Resultados de DESeq2

Este directorio contiene los resultados estadísticos
del análisis de expresión diferencial entre los grupos
Obeso1 y Obeso2.

Las cuantificaciones de expresión se obtuvieron
mediante Salmon y se importaron a R utilizando tximport.

El análisis diferencial se realizó mediante DESeq2.

## Archivos

- Resultados_completos.csv:
  resultados estadísticos de los genes analizados.

- Genes_significativos.csv:
  genes seleccionados según los criterios
  padj < 0.05 y |log2FoldChange| > 1.

- Recuentos_normalizados.csv:
  matriz de expresión génica normalizada.

## Interpretación

Los valores positivos de log2FoldChange indican
mayor expresión en Obeso1.

Los valores negativos indican mayor expresión en Obeso2.
