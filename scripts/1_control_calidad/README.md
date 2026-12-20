# Control de calidad de las lecturas RNA-seq

Esta carpeta contiene los scripts utilizados para evaluar la calidad
de las lecturas RNA-seq y comprobar el correcto emparejamiento
de los archivos FASTQ de las muestras Obeso1 y Obeso2.

## Scripts

- **control_calidad.sh:** ejecuta el control de calidad de las
  lecturas mediante FastQC y MultiQC.

- **verificar_pares.py:** comprueba la correspondencia entre
  las lecturas R1 y R2 de los archivos FASTQ paired-end.

## Procedimiento

1. Evaluación de la calidad de las lecturas originales.
2. Comprobación del emparejamiento de las lecturas R1 y R2.
3. Sincronización de las parejas cuando es necesario mediante BBTools.
4. Verificación de la calidad de las lecturas sincronizadas.

## Resultados

Los informes del control de calidad se encuentran en:

`resultados/1_control_calidad/`

Los resultados mostraron una elevada calidad de las lecturas,
permitiendo continuar con los análisis de mapeo y cuantificación.
