# Análisis de enriquecimiento funcional

Esta carpeta contiene el script utilizado para explorar
los procesos biológicos y las rutas metabólicas asociados
a los genes diferencialmente expresados entre Obeso1 y Obeso2.

El análisis puede realizarse a partir de los resultados
de ambos pipelines: Salmon + DESeq2 y STAR + edgeR.

## Script

- **5_enriquecimiento.R:** realiza el análisis de
  enriquecimiento funcional mediante Gene Ontology (GO)
  y Reactome.

## Procedimiento

1. Importación de los resultados de expresión diferencial
   de DESeq2 o edgeR.
2. Conversión de identificadores génicos a ENTREZID.
3. Análisis de sobrerrepresentación (ORA) de los genes
   diferencialmente expresados.
4. Análisis de enriquecimiento de conjuntos génicos (GSEA)
   utilizando los genes ordenados por su estadístico.
5. Identificación de procesos biológicos de GO y rutas
   de Reactome.
6. Generación de tablas y visualizaciones de resultados.

## Herramientas

- clusterProfiler
- org.Hs.eg.db
- ReactomePA
- enrichplot
- ggplot2

## Resultados

El script genera:

- Tablas de enriquecimiento GO y Reactome.
- Resultados de los análisis ORA y GSEA.
- Gráficos dotplot, cnetplot y ridgeplot, cuando existen
  resultados significativos.
- Resumen del enriquecimiento funcional.
- Información metodológica y versiones de R.

Los resultados se guardan en el directorio
`Resultados_enriquecimiento/` del pipeline seleccionado.

## Limitaciones

El análisis tiene carácter exploratorio debido al reducido
número de genes estudiados y al uso de datos simulados.
