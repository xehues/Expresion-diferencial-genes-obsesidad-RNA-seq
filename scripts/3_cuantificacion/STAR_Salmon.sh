# Las secuencias alineadas con STAR se cuantifican con SALMON 

# 1. Generamos la carpeta donde guardaremos los datos de cuantificación 

(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ mkdir -p Quant_STAR_Salmon


# 2. Hacemos la cuantificación 
    # Leemos obesos1
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ for i in $(cat obesos1_muestras.txt); do
    salmon quant \
        -t Referencia.fasta \
        -l A \
        -a STAR/Obeso1/${i}sample_Aligned.out.bam \
        -o Quant_STAR_Salmon/${i}; done

    # Leemos obesos2
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ for i in $(cat obesos2_muestras.txt); do

    salmon quant \
        -t Referencia.fasta \
        -l A \
        -a STAR/Obeso2/${i}sample_Aligned.out.bam \
        -o Quant_STAR_Salmon/${i}; done


# 3. Consultamos las estadísticas de todas las muestras
(Act2) vboxuser@Ubuntu:~/SecyOmicas/Act2$ for i in $(cat muestras.txt); do

    echo "========== $i =========="

    cat Quant_STAR_Salmon/${i}/aux_info/meta_info.json; done
