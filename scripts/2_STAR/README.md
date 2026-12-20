# Alineamiento de lecturas RNA-seq mediante STAR

Esta carpeta contiene el script utilizado para realizar el
alineamiento de las lecturas RNA-seq de las muestras Obeso1
y Obeso2 mediante STAR.

Este procedimiento forma parte del pipeline alternativo
STAR + edgeR.

## Scripts

- **STAR.sh:** realiza el alineamiento de las lecturas
  frente a las secuencias de referencia mediante STAR.

## Procedimiento

1. Preparación de la referencia para el alineamiento.
2. Alineamiento de las lecturas RNA-seq mediante STAR.
3. Generación de los archivos BAM con los alineamientos.
4. Obtención de estadísticas para evaluar el mapeo.

## Resultados

Los archivos BAM generados se utilizan posteriormente
para la cuantificación de la expresión génica.

El procesamiento continúa con el análisis de expresión
diferencial mediante edgeR.
