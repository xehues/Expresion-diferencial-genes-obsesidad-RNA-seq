# Alineamiento son STAR
    # obesos1_muestras.txt es un txt con los nombres de AbrahamSimpson y HomerSimpson
    # obesos2_muestras.txt es un txt con los nombres de MargeSimson, PattyBouvier y SelmaBouvier

# 1. Creamos la carpeta donde estará el índice  

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ mkdir STAR_index


# 2. Indexamos la referencia

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ STAR --runMode genomeGenerate --genomeDir STAR_index --genomeFastaFiles Referencia.fasta


# 3. Creamos la carpeta donde estarán los alineamientos de STAR

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ mkdir -p STAR/Obeso1 mkdir -p STAR/Obeso2

# 2. Hacemos el alineamiento de STAR
    # La salida es un BAM unsorted porque Salmon necesita que los alineamientos no estén ordenados por posición o por referencia. Los alineamientos ordenados por coordenadas pueden sesgar su procedimiento de cuantificación.  
	# Para Obesos 1
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ for i in $(cat obesos1_muestras.txt); do 
STAR \
    --genomeDir STAR_index \
    --readFilesIn Trimmed_Trimmomatic/${i}_R1_paired.fastq.gz Trimmed_Trimmomatic/${i}_R2_paired.fastq.gz \
    --readFilesCommand zcat \
    --outFileNamePrefix STAR/Obeso1/${i}sample_ \
    --outSAMtype BAM Unsorted; done
    
   	# Para Obesos 2
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ for i in $(cat obesos2_muestras.txt); do 
STAR \
    --genomeDir STAR_index \
    --readFilesIn Trimmed_Trimmomatic/${i}_R1_paired.fastq.gz Trimmed_Trimmomatic/${i}_R2_paired.fastq.gz \
    --readFilesCommand zcat \
    --outFileNamePrefix STAR/Obeso2/${i}sample_ \
    --outSAMtype BAM Unsorted; done