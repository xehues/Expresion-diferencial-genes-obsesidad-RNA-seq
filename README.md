# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq

Repositorio con el código, los datos y los resultados utilizados para realizar
un análisis de expresión diferencial de genes relacionados con la obesidad
mediante RNA-seq.

La actividad se desarrolla a partir de datos simulados y contempla dos
pipelines bioinformáticos alternativos: Salmon + DESeq2 y STAR + edgeR.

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

| Muestra       | Condition | Edad | Sexo | Lote |
|---------------|----------------|--|---------|-|
|AbrahamSimpson |Sobrepeso/Obeso1|80|Masculino|1|
| HomerSimpson  |Sobrepeso/Obeso1|40|Masculino|1|
| MargeSimpson  |Sobrepeso/Obeso2|38| Femenino|1|
| PattyBouvier  |Sobrepeso/Obeso2|40| Femenino|1|
| SelmaBouvier  |Sobrepeso/Obeso2|40| Femenino|1|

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
- **Salmon:** mapeo ligero de las lecturas frente a un transcriptoma de referencia.

### 3. Cuantificación

Se obtiene la expresión de los genes en cada muestra mediante los
procedimientos correspondientes a cada pipeline.

En el pipeline de Salmon se utiliza el archivo `Transcrito_a_Gen.tsv`
para relacionar transcritos y genes.

Se generan archivos `quant.sf` y `quant.genes.sf` con las estimaciones
de abundancia.

En el pipeline de STAR se obtienen los recuentos génicos necesarios
para el análisis posterior con edgeR.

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

Se contempla el análisis de enriquecimiento funcional como procedimiento
complementario para explorar procesos biológicos y rutas metabólicas
relacionados con los genes diferencialmente expresados.

## Resultados

Los resultados obtenidos se encuentran disponibles en el directorio
`resultados/`, organizados según las distintas etapas del análisis.

Se incluyen:

- Informes de control de calidad.
- Cuantificaciones de expresión mediante Salmon.
- Visualizaciones de los análisis realizados con DESeq2 y edgeR.

Los principales resultados y su interpretación se sintetizarán
en un póster científico.

## Autores

- Alexandra Gabriela Macarie
- Roberto Saiz Fernández
- Sara Alonso López
- Uxue Lahidalga Pérez de San Román
- Xenia Yan Hueso Espinosa

