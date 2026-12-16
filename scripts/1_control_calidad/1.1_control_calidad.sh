# 1. Creamos un entorno con los programas que vamos a utilizar
	# -n es para poner el nombre al entorno, por ejemplo "Act2"
	# -c son "contenedores". Todos los programas que vayamos a instalar están almacenados dentro de contenedores. 
		# Bioconda: contender enfocado a parte biológica
		# Forge, defaults, r: son más generalistas
	# Añadimos los programas que vamos a instalar: 
		# Control de Calidad: fastqc y multiqc
		# Filtrado: fastp y trimmomatic
		# Alineamiento: salmon y STAR
		# Cuantificación: salmon
(base) vboxuser@Ubuntu:~/SecyOmicas/Act2$ conda create -n TallerGrupal -c bioconda -c conda-forge -c defaults -c r fastqc trimmomatic fastp multiqc salmon STAR


# 2. Activamos el entorno conda que acabamos de crear

(base) vboxuser@Ubuntu:~/SecyOmicas/Act2$ conda activate Act2
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$


# 3. Creamos las carpetas que necesitaermos de Calidad de las secuencias Crudas, Trimmeado de las secuencias (=Filtrado) y Calidad de las secuencias Filatradas.

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ mkdir -p Quality/Raw Quality/Filtered


# 4. En la carpeta donde tengamos los Fastqc, eliminamos (o apartamos) los fastqc de los individuos que pertenecen a Normopeso (Bart Simpson, Lisa Simpson 
# y Maggie Simpson), ya que en este trabajo solo nos interesan los grupos de Obeso 1 y Obeso 2. 

# 5. Ejecutamos MutliQC para que genere un reporte de la calidad de todas las secuencias:
	# Antes debemos movernos al directorio donde tengamos todos los reportes .HTML generados por FastQC, porque MultiQC "escanea" el directorio en el que 
	# te encuentres buscando los reportes individuales para generar el resumen.

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2/Quality/Raw$ multiqc .


# 6. Realizamos el control de calidad con Trimmomatic:	

# 6.0. Comprobamos que está instalado:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -version
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -help

# 6.1. Preparar la carpeta de resultados. 
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Trimmed_Trimmomatic

# 6.2. Localizar el archivo de adaptadores. Trimmomatic necesita TruSeq3-PE.fa para eliminar adaptadores. Como lo has instalado con Conda, comprueba si está disponible:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ find "$CONDA_PREFIX" -name "TruSeq3-PE.fa"

#Si aparece una ruta, guárdala para utilizarla en el siguiente comando.
#En mi caso: /home/vboxuser/miniconda3/envs/Act2/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa

# 6.3. Ejecutar Trimmomatic en tus cinco muestras
for i in $(cat muestras.txt); do
    trimmomatic PE -threads 4 -phred33 \
    ${i}_R1.fastq.gz ${i}_R2.fastq.gz \
    Trimmed_Trimmomatic/${i}_R1_paired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R1_unpaired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R2_paired.fastq.gz \
    Trimmed_Trimmomatic/${i}_R2_unpaired.fastq.gz \
    ILLUMINACLIP:/home/vboxuser/miniconda3/envs/Act2/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa:2:30:10 \
    LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:50
done

# 6.4. Comprobar que Trimmomatic ha generado los archivos
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ ls Trimmed_Trimmomatic/

# 6.5. Realizar FastQC de las lecturas filtradas. Primero crea una carpeta para guardar los resultados:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Quality/Trimmomatic
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc Trimmed_Trimmomatic/*fastq.gz --outdir Quality/Trimmomatic/ --threads 4

# 7. Generar el informe MultiQC. Ahora agruparemos todos los resultados de FastQC en un informe:

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ multiqc Quality/Filtered/ -o MultiQC_Trimmomatic