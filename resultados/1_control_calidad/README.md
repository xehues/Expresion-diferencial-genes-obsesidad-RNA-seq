# Resultados del control de calidad

## Descripción

Este directorio contiene los resultados del control de calidad
de las lecturas RNA-seq correspondientes a las muestras de los
grupos Obeso1 y Obeso2.

El análisis se realizó mediante FastQC y MultiQC, evaluando
la calidad de las secuencias antes de su procesamiento
bioinformático.

## Herramientas utilizadas

- **FastQC:** evaluación individual de la calidad de los archivos FASTQ.
- **MultiQC:** integración de los resultados de FastQC en un informe conjunto.
- **BBTools:** sincronización de las lecturas paired-end cuando se detectaron discrepancias entre R1 y R2.

## Resultados

El control de calidad inicial mostró:

- Lecturas paired-end de 151 nucleótidos.
- Calidad elevada por posición, con valores próximos a Q36.
- Contenido GC homogéneo, aproximadamente del 45-46 %.
- Porcentajes de duplicación reducidos, entre el 0,2 % y el 0,8 %.
- Baja presencia de secuencias compatibles con adaptadores.

Durante la cuantificación se detectaron discrepancias en el
emparejamiento de las lecturas de Marge Simpson, Patty Bouvier
y Selma Bouvier.

Se utilizó BBTools para recuperar las parejas correctamente
identificadas, obteniendo:

| Muestra | Parejas recuperadas | Lecturas sin pareja |
|---|---:|---:|
| MargeSimpson | 1.264 | 152 |
| PattyBouvier | 1.256 | 152 |
| SelmaBouvier | 1.264 | 152 |

El control de calidad posterior confirmó que las lecturas
sincronizadas mantenían una calidad elevada.

## Conclusiones

Los resultados mostraron una calidad adecuada de las lecturas
para continuar con el análisis.

Dada la elevada calidad inicial y la baja presencia de
adaptadores, no se consideró necesario aplicar un filtrado
adicional de calidad.

La sincronización permitió corregir las discrepancias
entre archivos paired-end antes de realizar la cuantificación.

## Archivos

- [MultiQC Report.pdf](MultiQC%20Report.pdf):
  informe conjunto del control de calidad.

## Scripts relacionados

Los scripts utilizados para el control de calidad y
preprocesamiento se encuentran en:

`scripts/1_control_calidad/`
