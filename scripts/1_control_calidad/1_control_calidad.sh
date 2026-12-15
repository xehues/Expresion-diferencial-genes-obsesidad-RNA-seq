# 1. Creamos un entorno con los programas que vamos a utilizar
	# -n es para poner el nombre al entorno, en mi caso "TallerGrupal
	# -c son "contenedores". Todos los programas que vayamos a instalar están almacenados dentro de contenedores. 
		# Bioconda: contender enfocado a parte biológica
		# Forge, defaults, r: son más generalistas
	# Añadimos los programas que vamos a instalar: 
		# Control de Calidad: fastqc y multiqc
		# Filtrado: fastp y trimmomatic
		# Alineamiento: salmon y STAR
		# Cuantificación: salmon
(base) vboxuser@Ubuntu:~/SecyOmicas/TallerGrupal$ conda create -n TallerGrupal -c bioconda -c conda-forge -c defaults -c r fastqc trimmomatic fastp multiqc salmon STAR


# 2. Activamos el entorno conda que acabamos de crear

(base) vboxuser@Ubuntu:~/SecyOmicas/TallerGrupal$ conda activate TallerGrupal
(TallerGrupal) vboxuser@Ubuntu:~/SecyOmicas/T     allerGrupal$


# 3. Creamos las carpetas que necesitaermos de Calidad de las secuencias Crudas, Trimmeado de las secuencias (=Filtrado) y Calidad de las secuencias Filatradas.

(TallerGrupal) vboxuser@Ubuntu:~/SecyOmicas/TallerGrupal$ mkdir -p Quality/Raw Quality/Filtered Trimmed


# 4. En la carpeta donde tengamos los Fastqc, eliminamos los fastqc de los individuos que pertenecen a Normopeso (Bart Simpson, Lisa Simpson y Maggie Simpson), ya que en este trabajo solo nos interesan los grupos de Obeso 1 y Obeso 2.


# 5. Realizamos el control de calidad con FastQC:	
	# En mi caso los datos y las carpetas donde haré el control de calidad están en directorios diferentes, así que primero me moveré a la carpeta donde tengo los fastqc y luego determinaré el directorio de salida que me interesa.
		# Uso los comandos: cd .. (para ir una carpeta hacia atrás), cd nombre de la carpeta donde quiero ir y ls (para ver qué carpetas y ficheros hay en la ubicación en la que estoy)
	# Con *fastq.gz determino que se lean todos los ficheros que acaben en esa extensión.

(TallerGrupal) vboxuser@Ubuntu:~/SecyOmicas/TallerGrupal$ fastqc --help 
(TallerGrupal) vboxuser@Ubuntu:~/SecyOmicas/mubio03_act2/TallerGrupal_Ficheros/Fastqs$ fastqc *fastq.gz --outdir ~/SecyOmicas/TallerGrupal/Quality/Raw 


# 6. Ejecutamos MutliQC para que genere un reporte de la calidad de todas las secuencias:
	# Antes debemos movernos al directorio donde tengamos todos los reportes .HTML generados por FastQC, porque MultiQC "escanea" el directorio en el que te encuentres buscando los reportes individuales para generar el resumen.

(TallerGrupal) vboxuser@Ubuntu:~/SecyOmicas/TallerGrupal/Quality/Raw$ multiqc .
