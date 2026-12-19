# --------------------------------------------------
# 1. Configuración inicial
# --------------------------------------------------

# Establecemos la carpeta de trabajo
setwd("~/Desktop/Act2")

# Instalamos todo lo necesario
if (!require("BiocManager", quietly = TRUE)) {install.packages("BiocManager")}
if (!requireNamespace("DESeq2", quietly = TRUE)) {BiocManager::install("DESeq2")}
if (!requireNamespace("tximport", quietly = TRUE)) {BiocManager::install("tximport")}
if (!requireNamespace("ggplot2", quietly = TRUE)) {install.packages("ggplot2")}
if (!requireNamespace("EnhancedVolcano", quietly = TRUE)) { BiocManager::install("EnhancedVolcano") }
if (!requireNamespace("pheatmap", quietly = TRUE)) {install.packages("pheatmap")}

# Cargamos las librerías
library(DESeq2)
library(tximport)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)

# --------------------------------------------------
# 2. Importación de los datos
# --------------------------------------------------

# Importamos el diseño experimental
metadata <- read.csv("Design.csv")

# Nosotros hemos editado el archivo "Design.csv" para que solo tenga las muestras que a nosotras nos interesan: Obesos1 y Obesos2

# Establecemos los nombres de las muestras como nombres de fila
rownames(metadata) <- metadata$Sample

# Creamos la variable que identifica los grupos y lo convertimos en factor
metadata$condition <- factor(
  ifelse(metadata$Condition == "Sobrepeso/Obeso1",
         "Obeso1", "Obeso2"),
  levels = c("Obeso1", "Obeso2"))

# Importamos la correspondencia entre transcritos y genes
tx2gene <- read.delim("Transcrito_a_Gen.tsv", header = FALSE, sep = "\t", col.names = c("TXNAME", "GENEID"))

# Indicamos la ubicación de los archivos quant.sf obtenidos de Salmon
files <- file.path("Salmon", metadata$condition, metadata$Sample, "quant.sf")

# Esto asigna a cada archivo el nombre de su muestra.
names(files) <- metadata$Sample

# Comprobamos que existen los cinco archivos
files
file.exists(files)

# --------------------------------------------------
# 3. Importar y obtener la matriz de expresión
# --------------------------------------------------

# Importamos las cuantificaciones de Salmon y agregamos los transcritos a nivel de gen.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

# --------------------------------------------------
# 4. Crear el objeto DESeq2
# --------------------------------------------------

# Comprobamos que las muestras coinciden y están en el mismo orden
stopifnot(identical(colnames(txi$counts), rownames(metadata)))

# Creamos el objeto DESeq2 a partir de las cuantificaciones de Salmon
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ condition)

# Filtramos los genes de baja expresión
dds <- dds[rowSums(counts(dds) > 10) >= 3, ]

# --------------------------------------------------
# 5. Normalización y análisis de expresión diferencial
# --------------------------------------------------

# Ejecutamos el análisis diferencial
dds <- DESeq(dds)

# Comparamos Obeso2 frente a Obeso1
res <- results(dds, contrast = c("condition", "Obeso2", "Obeso1"), alpha = 0,05)

# Ordenamos los resultados según el p-valor ajustado
res <- res[order(res$padj), ]

# Convertimos los resultados en un data frame
res_df <- as.data.frame(res)

# Añadimos los identificadores de los genes
res_df$Gene <- rownames(res_df)

# --------------------------------------------------
# # 6. Identificación de genes diferencialmente expresados
# --------------------------------------------------

# Ordenamos los resultados
res_ordered <- res_df[
  order(res_df$padj, -abs(res_df$log2FoldChange)),]

# Seleccionamos los genes significativos
# Criterios: padj < 0.05 y |log2FoldChange| > 1

res_sig <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    abs(res_df$log2FoldChange) > 1,]

# Guardamos los resultados completos
write.csv(res_df,
  "Resultados_completos.csv",
  row.names = FALSE)

# Guardamos los genes significativos
write.csv(res_sig,
  "Genes_significativos.csv",
  row.names = FALSE)

# Número de genes sobreexpresados e infraexpresados
n_up <- sum(res_sig$log2FoldChange > 0)
n_down <- sum(res_sig$log2FoldChange < 0)

cat(
  "DEGs totales:", nrow(res_sig),
  "| Sobreexpresados:", n_up,
  "| Infraexpresados:", n_down,
  "\n")

# -------------------------------------------------
# 7. Análisis de componentes principales (PCA)
# --------------------------------------------------

# Transformamos los recuentos para su visualización
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)

# Obtenemos los datos del PCA
pca <- plotPCA( vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca, "percentVar"), 1)

# Representamos el PCA con los porcentajes en los ejes
ggplot(pca, aes(PC1, PC2, colour = condition, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(vjust = -1, show.legend = FALSE) +
  scale_colour_manual(values = c("Obeso1" = "#F8766D", "Obeso2" = "#00BFC4")) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_minimal() +
  ggtitle("PCA: Obeso1 frente a Obeso2")

# -------------------------------------------------
# 8. Volcano Plot
# --------------------------------------------------

# Representamos los genes diferencialmente expresados
EnhancedVolcano(
  res_df, 
  lab = res_df$Gene, 
  x = "log2FoldChange", y = "padj", 
  title = "Obeso2 frente a Obeso1", 
  pCutoff = 0.05, FCcutoff = 1 )

# -------------------------------------------------
# 9. Heatmap de genes significativos
# --------------------------------------------------

# Seleccionamos los genes significativos
genes <- intersect(
  res_sig$Gene,
  rownames(vsd))

# Extraemos los valores transformados de expresión
mat <- assay(vsd)[genes, , drop = FALSE]

# Estandarizamos la expresión de cada gen
mat <- t(scale(t(mat)))

# Eliminamos los genes con valores no definidos
mat <- mat[complete.cases(mat), , drop = FALSE]

# Creamos la anotación de los grupos experimentales
annotation_col <- data.frame( Grupo = metadata[colnames(mat), "condition"], row.names = colnames(mat) )

# Comprobamos el número de genes representados
cat("Genes representados en el heatmap:",
  nrow(mat),
  "\n")

# Representamos el heatmap
pheatmap(
  mat, 
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  annotation_col = annotation_col, 
  main = "Genes diferencialmente expresados")
