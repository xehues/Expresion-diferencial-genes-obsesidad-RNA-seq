# 1. Tener instalado una distribución de conda, ya sea Anaconda o Miniconda como se explica en el vídeo del Foro de discusión "Tema 3. Herramientas para el análisis de datos de secuenciación"


# 2. Creamos un entorno con los programas que vamos a utilizar, como fastqc, fastp, multiqc...
     # se crea un entorno con "create"
     # -n es para poner el nombre al entonro
     # -c son contenedores: todos los programas que vayamos a instalar están almacenados dentro 
     # Hay que tener cuidado con las versiones. Po reso usamos diferentes contenedores para llegar al mejor consenso, instalar todos los paquetes y la última versión posible. 
# A lo mejor hay que cambiar los programas que se instalan 

(base) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ conda create -n Tema4 -c bioconda -c conda-forge -c defaults -c r fastqc fastp multiqc bwa samtools=1.19 unicycler htslib openjdk=17 bandage quast qualimap prokka bakta


# 3. Activamos el entorno conda que acabamos de crear

(base) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ conda activate Tema4
(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$


# 4. En esta primera parte de control de calidad y filtrado, vamos a comenzar creando las carpetas que necesitaremos en un primer momento:
     # Se va a hacer un control de calidad antes y después del filtrado 
     # Trimmed: hacemos el filtrado de los FASTQ 

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ mkdir -p Quality/Raw Quality/Filtered Trimmed


# 5. Realizamos el control de calidad con FastQC:
     # *fastq.gz hace que use TODO lo que acabe con fastq.gz --> habrá que borrar las muestras que no nos interesen

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ fastqc --help

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ fastqc *fastq.gz --outdir Quality/Raw/ -t 32


# 6. Ejecutamos el filtrado de secuencias por calidad y longitud

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ fastp --help

### Mediante un bucle porque son bastantes muestras. Se incluyen todos los nombres de las muestras en un fichero (muestras.txt), un identificador por línea y ejecutar el bucle:

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ for i in $(cat muestras.txt); do fastp --in1 $i*R1* --in2 $i*R2* --out1 Trimmed/$i"_R1_filtered.fastq.gz" --out2 Trimmed/$i"_R2_filtered.fastq.gz" --detect_adapter_for_pe --cut_front --cut_tail --cut_window_size 12 --cut_mean_quality 30 --length_required 35 --json Trimmed/$i.json --html Trimmed/$i.html --thread 32; done


# 7. Ejecutamos de nuevo un segundo control de calidad para corroborar que hemos realizado correctamente el filtrado

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ fastqc Trimmed/*fastq.gz --outdir Quality/Filtered/ --threads 32


# 8. Podemos generar un informe resumen de los pasos que hemos realizado con multiqc:

(Tema4) laura@laura-intel-nox:/media/8TB/UNIR/Tema4$ multiqc .

