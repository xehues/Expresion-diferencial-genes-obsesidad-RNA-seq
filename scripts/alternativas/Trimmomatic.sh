(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ conda activate Act2
conda install -c bioconda trimmomatic

# 1. Comprueba que está instalado:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -version
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -help

# 2. Preparar la carpeta de resultados. No vamos a modificar ni sobrescribir los resultados de Fastp. Crea una carpeta independiente:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Trimmed_Trimmomatic

# 3. Localizar el archivo de adaptadores. Trimmomatic necesita TruSeq3-PE.fa para eliminar adaptadores. Como lo has instalado con Conda, comprueba si está disponible:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ find "$CONDA_PREFIX" -name "TruSeq3-PE.fa"

# Si aparece una ruta, guárdala para utilizarla en el siguiente comando.
# En mi caso: /home/vboxuser/miniconda3/envs/Act2/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa

# 4. Ejecutar Trimmomatic en tus cinco muestras
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ for i in $(cat muestras.txt); do
    trimmomatic PE -threads 4 -phred33 \
    ${i}_R1.fastq.gz ${i}_R2.fastq.gz \
    Trimmed_Trimmomatic/${i}_R1_paired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R1_unpaired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R2_paired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R2_unpaired.fastq.gz \
    ILLUMINACLIP:/home/vboxuser/miniconda3/envs/Act2/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa:2:30:10 \
    LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:50; 
done

# 5. Comprobar que Trimmomatic ha generado los archivos
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ ls Trimmed_Trimmomatic/

# 6. Realizar FastQC de las lecturas filtradas. Primero crea una carpeta para guardar los resultados:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Quality/Trimmomatic
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc Trimmed_Trimmomatic/*fastq.gz --outdir Quality/Trimmomatic/ --threads 4

# 7. Generar el informe MultiQC. Ahora agruparemos todos los resultados de FastQC en un informe:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ multiqc Quality/Trimmomatic/ -o MultiQC_Trimmomatic

