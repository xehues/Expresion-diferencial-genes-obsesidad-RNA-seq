**Herramientas recomendadas**: FastQC, MultiQC, Fastp, Trimmomatic


Sergio recomendó FASTQ. 


También menciona que al ser datos ficticios la calidad de las secuencias será bastante alta, y puede que no se necesite ningún alineaminto posterior. 


Para poder ejecutar este código correctamente, se recomienda tener la siguiente **organización de carpetas**:

Act2

│ 

├── muestras.txt

├── AbrahamSimpson_R1.fastq.gz

├── AbrahamSimpson_R2.fastq.gz

├── HomerSimpson_R1.fastq.gz

├── HomerSimpson_R2.fastq.gz

├── ..._R1.fastq.gz

├── ..._R2.fastq.gz

├── SelmaBouvier_R1.fastq.gz

├── SelmaBouvier_R2.fastq.gz

└── Referencia.fasta

De esta manera se trabaja constantemente con en la carpeta de Act2 sin necesidad de ir cambiando de directorio. 
