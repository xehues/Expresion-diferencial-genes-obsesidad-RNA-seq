# 2. Creamos un entorno con los programas que vamos a utilizar, como fastqc, fastp, multiqc...
(base) vboxuser@Ubuntu2026:~$ conda create -n Act2 -c bioconda -c conda-forge -c defaults -c r fastqc fastp multiqc bwa samtools=1.19 unicycler htslib openjdk=17 bandage quast qualimap prokka bakta

# 3. Activamos el entorno conda que acabamos de crear
(base) vboxuser@Ubuntu2026:~$ conda activate Act2

# 4. En esta primera parte de control de calidad y filtrado, vamos a comenzar creando las carpetas que necesitaremos en un primer momento:
(Act2) vboxuser@Ubuntu2026:~$ cd /home/vboxuser/Desktop/Act2
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ mkdir -p Quality/Raw Quality/Filtered Trimmed

# 5. Realizamos el control de calidad con FastQC:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc --help
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc *fastq.gz --outdir Quality/Raw/ -t 32

# 6. Ejecutamos el filtrado de secuencias por calidad y longitud
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastp --help

### O mediante un bucle cuando son muchas, en este caso habría que incluir todos los nombres de las muestras en un fichero, por ejemplo muestras.txt, un identificador por línea y ejecutar el bucle:

(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ ls *fastq.gz | cut -d _ -f 1 | sort -u > muestras.txt
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ for i in $(cat muestras.txt); do fastp --in1 $i*R1* --in2 i*R2*--out1Trimmed/i"_R1_filtered.fastq.gz" --out2 Trimmed/i"R2filtered.fastq.gz"--detectadapterforpe--cutfront--cuttail--cutwindowsize12--cutmeanquality30--lengthrequired35--jsonTrimmed/i.json --html Trimmed/$i.html --thread 32; done

# 7. Ejecutamos de nuevo un segundo control de calidad para corroborar que hemos realizado correctamente el filtrado
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ fastqc Trimmed/*fastq.gz --outdir Quality/Filtered/ --threads 32

# 8. Podemos generar un informe resumen de los pasos que hemos realizado con multiqc:
(Act2) vboxuser@Ubuntu2026:~/Desktop/Act2$ multiqc .
