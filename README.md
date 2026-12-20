# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq

Repositorio con el código, los datos y los resultados utilizados para realizar
un análisis de expresión diferencial de genes relacionados con la obesidad
mediante RNA-seq.

La actividad se desarrolla a partir de datos simulados y contempla dos
pipelines bioinformáticos alternativos: Salmon + DESeq2 y STAR + edgeR.

| Pipeline | Mapeo / alineamiento | Análisis diferencial |
|---|---|---|
| **Pipeline 1** | Salmon | DESeq2 |
| **Pipeline 2** | STAR | edgeR |

## Objetivos

- Realizar un análisis de calidad y mapeo de lecturas RNA-seq.
- Cuantificar los niveles de expresión génica y normalizar los datos.
- Identificar genes diferencialmente expresados entre grupos de individuos.
- Interpretar los perfiles de expresión en función del fenotipo o condición.
- Representar los resultados en un póster científico.

## Datos

Se proporciona un conjunto de archivos FASTQ que simulan datos de RNA-seq
de ocho personajes del universo de *Los Simpson*.

Cada muestra presenta un perfil de expresión distinto, generado artificialmente
para modelar diferencias relacionadas con la obesidad.

Los personajes se agrupan en tres perfiles metabólicos:

- **Grupo Obeso1:** Abraham Simpson y Homer Simpson.
- **Grupo Obeso2:** Marge Simpson, Patty Bouvier y Selma Bouvier.
- **Grupo Normopeso:** Bart Simpson, Lisa Simpson y Maggie Simpson.

En este proyecto se comparan exclusivamente los grupos Obeso1 y Obeso2.

| Muestra | Condición | Edad | Sexo | Lote |
|---|---|---:|---|---:|
| AbrahamSimpson | Sobrepeso/Obeso1 | 80 | Masculino | 1 |
| HomerSimpson | Sobrepeso/Obeso1 | 40 | Masculino | 1 |
| MargeSimpson | Sobrepeso/Obeso2 | 38 | Femenino | 1 |
| PattyBouvier | Sobrepeso/Obeso2 | 40 | Femenino | 1 |
| SelmaBouvier | Sobrepeso/Obeso2 | 40 | Femenino | 1 |

Para el análisis se utilizan archivos FASTQ paired-end y las correspondientes
secuencias de referencia y anotaciones génicas.

## Pasos

### 1. Control de calidad

Se evalúa la calidad de las lecturas originales mediante FastQC y MultiQC.

Se analizan parámetros como la calidad por base, longitud de las lecturas,
contenido GC, duplicación y presencia de adaptadores.

Durante el procesamiento se detectaron problemas de sincronización entre
lecturas R1 y R2 de algunas muestras, que se corrigieron mediante BBTools.

Posteriormente, se repitió el control de calidad de las lecturas sincronizadas.

### 2. Alineamiento y mapeo

Se utilizan dos estrategias bioinformáticas:

- **STAR:** alineamiento convencional de las lecturas frente a una referencia.
- **Salmon:** pseudoalineamiento de las lecturas frente a un transcriptoma de referencia.

### 3. Cuantificación

Se estima la abundancia de transcritos y genes mediante los procedimientos
correspondientes a cada pipeline.

En el pipeline Salmon + DESeq2 se utiliza Salmon para cuantificar directamente
las lecturas FASTQ. El archivo `Transcrito_a_Gen.tsv` permite relacionar
transcritos y genes, generando los archivos `quant.sf` y `quant.genes.sf`.

En el procedimiento basado en STAR se obtienen archivos BAM con los
alineamientos, que pueden utilizarse para la cuantificación posterior.

También se dispone de un script que utiliza Salmon en modo alineamiento
a partir de estos archivos BAM.

Los recuentos génicos preparados para el análisis diferencial se procesan
posteriormente mediante edgeR.

### 4. Normalización de los datos

Se aplican los procedimientos de normalización correspondientes
a cada herramienta de análisis diferencial:

- **DESeq2:** normalización mediante factores de tamaño.
- **edgeR:** normalización de las bibliotecas mediante el procedimiento
  configurado en el análisis.

### 5. Análisis de expresión diferencial

Se comparan los perfiles de expresión de los grupos Obeso1 y Obeso2
mediante dos pipelines:

- **Pipeline 1:** Salmon + tximport + DESeq2.
- **Pipeline 2:** STAR + edgeR.

Se identifican genes con diferencias de expresión entre ambos grupos,
considerando la magnitud del cambio y su significación estadística.

### 6. Visualización e interpretación biológica

Los resultados se representan mediante diferentes visualizaciones,
entre las que se incluyen:

- Análisis de componentes principales (PCA).
- Volcano plot.
- Heatmap de expresión génica.

Se examinan los genes destacados y su posible relación con procesos
biológicos asociados a la obesidad.

### 7. Análisis de enriquecimiento funcional

Se contempla un análisis complementario de enriquecimiento funcional
a partir de los resultados de ambos pipelines.

Se utilizan dos metodologías:

- **ORA:** análisis de sobrerrepresentación de genes diferencialmente expresados.
- **GSEA:** análisis de enriquecimiento a partir de una lista ordenada de genes.

Se exploran procesos biológicos de Gene Ontology (GO) y rutas de Reactome
mediante herramientas de Bioconductor.

Este análisis tiene carácter exploratorio debido al reducido conjunto
de genes estudiados.

## Resultados

Los resultados obtenidos se encuentran disponibles en el directorio
`resultados/`, organizados según las distintas etapas del análisis.

Se incluyen:

- Informes de control de calidad mediante FastQC y MultiQC.
- Cuantificaciones de expresión mediante Salmon.
- Resultados estadísticos de expresión diferencial obtenidos con DESeq2 y edgeR.
- Tablas de genes diferencialmente expresados y datos de expresión normalizados.
- Visualizaciones de los análisis: PCA, volcano plot y heatmap.

Los principales resultados y su interpretación se sintetizarán
en un póster científico.

## Limitaciones

El análisis utiliza datos simulados y un número reducido de muestras
(dos en Obeso1 y tres en Obeso2).

Además, los grupos presentan diferencias en su composición que pueden
influir en los perfiles de expresión.

Por tanto, los resultados deben interpretarse en el contexto de la
actividad académica y no permiten establecer relaciones causales
con la obesidad.

## Autores

- Alexandra Gabriela Macarie
- Roberto Saiz Fernández
- Sara Alonso López
- Uxue Lahidalga Pérez de San Román
- Xenia Yan Hueso Espinosa
