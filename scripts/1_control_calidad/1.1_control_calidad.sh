# 1. Creamos un entorno con los programas que vamos a utilizar
	# -n es para poner el nombre al entorno, por ejemplo "Act2"
	# -c son "contenedores". Todos los programas que vayamos a instalar están almacenados dentro de contenedores. 
		# Bioconda: contender enfocado a parte biológica
		# Forge, defaults, r: son más generalistas
	# Añadimos los programas que vamos a instalar: 
		# Control de Calidad: fastqc y multiqc
		# Filtrado: fastp y trimmomatic
		# Alineamiento: salmon
		# Cuantificación: salmon
(base) vboxuser@Ubuntu:~/Act2$ conda create -n TallerGrupal -c bioconda -c conda-forge -c defaults -c r fastqc trimmomatic fastp multiqc salmon


# 2. Activamos el entorno conda que acabamos de crear

(base) vboxuser@Ubuntu:~/Act2$ conda activate TallerGrupal

# 3. Creamos las carpetas que necesitaermos de Calidad de las secuencias Crudas, Trimmeado de las secuencias (=Filtrado) y Calidad de las secuencias Filatradas.

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ mkdir -p Quality/Raw Quality/Filtered

# 4. En la carpeta donde tengamos los Fastqc, eliminamos (o apartamos) los fastqc de los individuos que pertenecen a Normopeso (Bart Simpson, Lisa Simpson 
# y Maggie Simpson), ya que en este trabajo solo nos interesan los grupos de Obeso 1 y Obeso 2. 

# Realizamos el control de calidad con FastQC:
# FastQC, es una herramienta bioinformática para evaluar la calidad de datos crudos de secuenciación masiva
	# *fastq.gz: que use TODO lo que termine con fastq.gz
	#  --outdir Quality/Raw/  Indica la carpeta de destino donde se guardarán los resultados (.html y .zip).
	# -t: cuántos CPU threds se usan. Se asignan 4 hilos para acelerar la ejecución.

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ fastqc *fastq.gz --outdir Quality/Raw/ -t 4


# 5. Ejecutamos MutliQC para que genere un reporte de la calidad de todas las secuencias:

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ multiqc Quality/Raw/ -o Quality/multiqc


# 6. IMPORTANTE: problema de sincronización en las lecturas, que no permite una ejecución exitosa para tres de las muestas
#             Ejemplo de error que se genera con salmon: Incompatible record set sizes: 1328 != 1352
# Sincronización de las lecturas utilizando los identificadores

# Inclusión de bbmap en el entorno actual
conda install -c conda-forge -c bioconda \
  --override-channels bbmap

# Se crea una carpeta para disponer de los archivos emparejados
mkdir -p FASTQ_Sincronizados





CÓDIGO ANTERIOR------------------

# 6. Control de calidad con fastp o Trimmomatic:	

# Atendiendo a los resultados obtenidos con fastqc, se descarta realizar filtrado o aplicacion de herramientas de calidad como fastp o trimmomatic porque
# la calidad detectada en los datos es muy alta y tiene el problema de que son lecturas muy cortas. Realizar eliminaciones en estas secuencias podria ser perjudicial para el analisis


# 6. Realizamos el control de calidad con Trimmomatic:	

# 6.0. Comprobamos que está instalado:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -version
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ trimmomatic -help

# 6.1. Preparamos la carpeta donde van a ir los resultados. 
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Trimmed_Trimmomatic

# 6.2. Localizamos el archivo de adaptadores. Trimmomatic necesita TruSeq3-PE.fa para eliminar adaptadores. Como lo hemos instalado con Conda, tenemos que 
comprobar si está disponible:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ find "$CONDA_PREFIX" -name "TruSeq3-PE.fa"

#Si nos aparece una ruta, debemos guárdala para utilizarla en el siguiente comando.
#En mi caso: /home/vboxuser/miniconda3/envs/Act2/share/trimmomatic-0.40-0/adapters/TruSeq3-PE.fa

# 6.3. Ejecutamos Trimmomatic para nuestras cinco muestras:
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

# 6.4. Comprobamos que Trimmomatic ha generado los archivos.
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ ls Trimmed_Trimmomatic/

# 6.5. Realizamos FastQC de las lecturas filtradas. 
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc Trimmed_Trimmomatic/*fastq.gz --outdir Quality/Filtered/ --threads 4

# 7. Generamos el informe MultiQC. Ahora agruparemos todos los resultados de FastQC en un informe:

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ multiqc Quality/Filtered/ -o MultiQC_Trimmomatic
