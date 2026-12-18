Ensamblaje/Mapeo???

# 1. Preparamos nuestro entorno de trabajo e instalamos Salmon
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ conda install -c bioconda salmon
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon --version

# 2. Creamos el indice necesario para que Salmon funcione.
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon index -t Referencia.fasta -i salmon_index -k 31

# 3. Creamos las carpetas de resultados (en este caso, crearemos una para el grupo de Obeso1 y otra para el grupo Obeso2)
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Salmon/Obeso1 mkdir -p Salmon/Obeso2

# 4. Cuantificar las muestras. Ejecutamos Salmon para cada uno de los personajes --> COGEMOS LOS DE TRIMMOMATIC PORQUE SI NO DA ERROR YA QUE EN LAS MUESTRAS DE OBESOS 2 NO COINCIDEN EL R1 Y EL R2.

## Cuantificar las muestras del Grupo Obeso1

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon quant -i salmon_index -l A \
-1 Trimmed_Trimmomatic/AbrahamSimpson_R1_paired.fastq.gz \
-2 Trimmed_Trimmomatic/AbrahamSimpson_R2_paired.fastq.gz \
-p 8 --validateMappings \
-o Salmon/Obeso1/AbrahamSimpson

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon quant -i salmon_index -l A \
-1 Trimmed_Trimmomatic/HomerSimpson_R1_paired.fastq.gz \
-2 Trimmed_Trimmomatic/HomerSimpson_R2_paired.fastq.gz \
-p 8 --validateMappings \
-o Salmon/Obeso1/HomerSimpson

## Cuantificar las muestras del Grupo Obeso2
**Si no usamos las de Trimmomatic sale que no se puede porque no coinciden R1 y R2 --> Hay que usar las de trimmomatic?????**

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon quant -i salmon_index -l A \
-1 Trimmed_Trimmomatic/MargeSimpson_R1_paired.fastq.gz \
-2 Trimmed_Trimmomatic/MargeSimpson_R2_paired.fastq.gz \
-p 8 --validateMappings \
-o Salmon/Obeso2/MargeSimpson

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon quant -i salmon_index -l A \
-1 Trimmed_Trimmomatic/PattyBouvier_R1_paired.fastq.gz \
-2 Trimmed_Trimmomatic/PattyBouvier_R2_paired.fastq.gz \
-p 8 --validateMappings \
-o Salmon/Obeso2/PattyBouvier

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ salmon quant -i salmon_index -l A \
-1 Trimmed_Trimmomatic/SelmaBouvier_R1_paired.fastq.gz \
-2 Trimmed_Trimmomatic/SelmaBouvier_R2_paired.fastq.gz \
-p 8 --validateMappings \
-o Salmon/Obeso2/SelmaBouvier

# 5. Consultar las tasas de mapeo
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ grep -i "mapping rate" Salmon/*/*/logs/salmon_quant.log
