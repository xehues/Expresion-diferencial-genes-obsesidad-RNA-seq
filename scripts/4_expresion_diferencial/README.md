# Análisis de expresión diferencial

Esta carpeta contiene los scripts utilizados para realizar la normalización, análisis de expresión diferencial y visualizaciónd e los resultados entre los grupos
Obeso1 y Obeso2.

Se han desarrollado dos pipelines bioinformáticos
alternativos, utilizando diferentes herramientas de
mapeo, cuantificación y análisis estadístico.

## Pipeline 1. Salmon + DESeq2

**Script:** `DESeq2.Rmd`

Este pipeline utiliza las cuantificaciones obtenidas
mediante Salmon para identificar genes diferencialmente
expresados entre Obeso1 y Obeso2.

### Procedimiento

1. Pseudoalineamiento y cuantificación mediante Salmon.
2. Importación de las cuantificaciones con tximport.
3. Normalización mediante DESeq2.
4. Análisis estadístico de expresión diferencial.
5. Identificación de genes significativos.
6. Generación de visualizaciones.

### Resultados

Los resultados estadísticos se encuentran en:

`resultados/04_expresion_diferencial/DESeq2/`

Incluyen:

- `Resultados_completos.csv`
- `Genes_significativos.csv`
- `Recuentos_normalizados.csv`

## Pipeline 2. STAR + edgeR

**Script:** `EdgeR.R`

Este pipeline utiliza los recuentos de expresión
obtenidos tras el alineamiento mediante STAR.

### Procedimiento

1. Alineamiento de lecturas mediante STAR.
2. Obtención de recuentos génicos.
3. Normalización mediante edgeR.
4. Análisis estadístico de expresión diferencial.
5. Identificación de genes significativos.
6. Visualización de resultados.

### Resultados

Los resultados estadísticos se encuentran en:

`resultados/04_expresion_diferencial/edgeR/`

Incluyen:

- `Resultados_edgeR.csv`
- `DEGs.csv`
- `Normalizacion.csv`

## Comparación experimental

Ambos pipelines analizan las mismas condiciones:

- **Obeso1:** Abraham Simpson y Homer Simpson.
- **Obeso2:** Marge Simpson, Patty Bouvier y Selma Bouvier.
