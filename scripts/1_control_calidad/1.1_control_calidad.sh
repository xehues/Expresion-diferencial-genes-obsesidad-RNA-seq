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
	# -t: cuántos CPU threds se usan. Se asignan 32 hilos para acelerar la ejecución.

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ fastqc *fastq.gz --outdir Quality/Raw/ -t 32


# 5. Ejecutamos MutliQC para que genere un reporte de la calidad de todas las secuencias:

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ multiqc Quality/Raw/ -o Quality/multiqc


# 6. Control de calidad con fastp o Trimmomatic:	

# Atendiendo a los resultados obtenidos con fastqc, se descarta realizar filtrado o aplicacion de herramientas de calidad como fastp o trimmomatic porque
# la calidad detectada en los datos es muy alta y tiene el problema de que son lecturas muy cortas. Realizar eliminaciones en estas secuencias podria ser perjudicial para el analisis
