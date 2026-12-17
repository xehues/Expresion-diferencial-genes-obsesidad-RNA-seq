# 1. version de salmon - salmon 2.13.0

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ salmon --version

# 2. creacion del indice segun Referencia.fasta
#   salmon index: Llama al subcomando de Salmon encargado de procesar las secuencias de referencia y crear una estructura de datos optimizada para realizar búsquedas 
#   -t Referencia.fasta: Especifica el archivo de entrada en formato FASTA que contiene las secuencias de los transcritos (cDNA o mRNA) del organismo de estudio.
#   -i indice_salmon: Define el nombre de la carpeta de salida donde Salmon guardará todos los archivos que componen el índice generado

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ salmon index -t Referencia.fasta -i indice_salmon

#  comprobacion de que se ha creado correctamente

(TallerGrupal) vboxuser@Ubuntu:~/Act2$ ls -lh indice_salmon/

# 3. Ejecución de salmon quant de la cuantificación directa partiendo de FASQ
#	salmon quant: Es el módulo principal de Salmon que toma las lecturas de RNA-seq y calcula cuántas pertenecen a cada transcrito.
#	-i indice_transcriptoma: Indica la ruta de la carpeta que contiene el índice generado previamente con salmon index
#	-l A: Define el tipo de librería (library type). La A (Automatic) le indica a Salmon que analice las primeras lecturas para deducir automáticamente
#	-1 lecturas_R1.fastq.gz: Ruta al archivo FASTQ comprimido que contiene las lecturas directas (forward / R1) de una muestra paired-end.
#	-2 lecturas_R2.fastq.gz: Ruta al archivo FASTQ comprimido que contiene las lecturas inversas (reverse / R2) correspondientes a los mismos fragmentos de esa muestra.
#	--geneMap Transcrito_a_Gen.tsv: Proporciona a Salmon una tabla de correspondencia de dos columnas (separadas por tabuladores: ID_transcrito y ID_gen) para que sume las estimaciones de todas las #	#	  isoformas pertenecientes a un mismo gen.
#	-o salida/: Especifica el nombre de la carpeta de salida donde se guardarán los resultados de esa muestra (Salmon la creará automáticamente si no existe).

# Como paso previo, se crea la carpeta donde quedaran los resultados de salmon
(TallerGrupal) vboxuser@Ubuntu:~/Act2$ mkdir -p resultados_salmon

# Se prepara un fichero Design_Obesos.csv
(TallerGrupal) vboxuser@Ubuntu:~/Act2$ awk -F',' 'NR==1 || $2=="Sobrepeso/Obeso1" || $2=="Sobrepeso/Obeso2"' Design.csv > Design_Obesos.csv

# Se ejecuta primero para los ficheros que no han necesitado ser sincronizados previamente
(TallerGrupal) vboxuser@Ubuntu:~/Act2$ for muestra in AbrahamSimpson HomerSimpson
do
    echo "Cuantificando: $muestra"

    salmon quant \
      -i indice_salmon \
      -l A \
      -1 "${muestra}_R1.fastq.gz" \
      -2 "${muestra}_R2.fastq.gz" \
      --geneMap Transcrito_a_Gen.tsv \
      -p 4 \
      -o "resultados_salmon/${muestra}"
done

# Se repite para las muestras que han necesitado ser sincronizadas previamente
(TallerGrupal) vboxuser@Ubuntu:~/Act2$ for muestra in MargeSimpson PattyBouvier SelmaBouvier
do
    echo "Cuantificando: $muestra"

    salmon quant \
      -i indice_salmon \
      -l A \
      -1 "FASTQ_Sincronizados/${muestra}_R1.fastq.gz" \
      -2 "FASTQ_Sincronizados/${muestra}_R2.fastq.gz" \
      --geneMap Transcrito_a_Gen.tsv \
      -p 4 \
      -o "resultados_salmon/${muestra}"
done

# 4. Consultar las tasas de mapeo
# resultados_salmon/AbrahamSimpson/logs/salmon_quant.log:mapping rate: 99.8485%
# resultados_salmon/HomerSimpson/logs/salmon_quant.log:mapping rate: 99.9242%
# resultados_salmon/MargeSimpson/logs/salmon_quant.log:mapping rate: 100.0000%
# resultados_salmon/PattyBouvier/logs/salmon_quant.log:mapping rate: 100.0000%
# resultados_salmon/SelmaBouvier/logs/salmon_quant.log:mapping rate: 100.0000%
(TallerGrupal) vboxuser@Ubuntu:~/Act2$ grep -i "mapping rate" resultados_salmon/*/logs/*



