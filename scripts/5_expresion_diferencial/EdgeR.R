# ==============================================================================
# OBTENCIÓN Y PROCESAMIENTO DE DATOS
# ==============================================================================

# 1. Limpiamos el entorno 
rm(list=ls())

# 2. Instalamos las librerías necesarias si no las tienes descargadas
#if (!require("BiocManager", quietly = TRUE)) {install.packages("BiocManager")}
#if (!requireNamespace("edgeR", quietly = TRUE)) {BiocManager::install("edgeR")}
#if (!requireNamespace("tximport", quietly = TRUE)) {BiocManager::install("tximport")}
#if (!requireNamespace("ggplot2", quietly = TRUE)) {install.packages("ggplot2")}
#if (!requireNamespace("EnhancedVolcano", quietly = TRUE)) { BiocManager::install("EnhancedVolcano") }
#if (!requireNamespace("pheatmap", quietly = TRUE)) {install.packages("pheatmap")}

# 3. Cargamos las librerías necesarias
library(tximport)
library(edgeR)
library(ggplot2)


# 4.TABLA que relaciona los identificadores de transcritos RefSeq: Transcrito_a_Gen.tsv
tx2gene  <- read.delim( 
  "D:/UNIR/1rQuatri/SecyOmicas/Actividades_SecyOmicas/Act2_SecyOmicas/TallerGrupal_Ficheros/Transcrito_a_Gen.tsv",
  header = FALSE, sep = "\t", col.names = c("TXNAME", "GENEID")
)
head(tx2gene)

# 5. NECESARIO PARA LA MATRIZ DE CONTEOS----------------------------------------
  # 5.1. Creamos una lista con los nombres de las muestras
samples <- c(
  "AbrahamSimpson", "HomerSimpson", "MargeSimpson", "PattyBouvier",
  "SelmaBouvier"
)

  # 5.2. Creamos una lista con los paths a todos los "quant.sf" 
files <- file.path(
  "D:/UNIR/1rQuatri/SecyOmicas/Actividades_SecyOmicas/Act2_SecyOmicas/Quant_STAR_Salmon",
  samples,
  "quant.sf"
)
files

  # 5.3.Le asignamos nombre a cada path
names(files) <- samples

  # 5.4. Importamos con tximport para obtener recuentos a nivel de gen  
    # countsFromAbundance = "no" porque vamos a conservar los recuentos estimados
    # originales y corregir las diferencias de longitud mediante un offset en edgeR.
txi <- tximport(
  files,
  type = "salmon", # software usado para el conteo
  tx2gene = tx2gene, # data.frame que une el ID  del transcrito con el ID  del gen
  countsFromAbundance = "no"
)

  # 5.5. Generamos un objeto DGEList a partir de la lista txi
dge <- DGEListFromTximport(txi)
dge$counts # contiene la misma info que "counts" en Tema.6 RNA-seq.R

# 6. NECESARIO PARA OBTENER LOS METADATOS---------------------------------------
  # 6.1. Definimos el path al .csv de lDiseño experimental
design <- read.csv("D:/UNIR/1rQuatri/SecyOmicas/Actividades_SecyOmicas/Act2_SecyOmicas/TallerGrupal_Ficheros/Design.csv")
design

  # 6.2. Filtramos para quitar las muestras de "normopesos"
design <- design[design$Sample %in% samples,]
design

  # 6.3. Cambiamos el nombre de las filas
rownames(design) <- design$Sample
design

  # 6.4. Nos quedamos solo con la condición (Obeso1, Obeso2) 
design <- design[, c("Condition"), drop=FALSE]
design

  # 6.5. Modificamos los nombres de las condiciones
design$Condition[design$Condition == 'Sobrepeso/Obeso1'] <- 'Obeso1'
design$Condition[design$Condition == 'Sobrepeso/Obeso2'] <- 'Obeso2'
design 

  # 6.6. Formateamos los valores de las condiciones para convertirlos en factor (tipo Clase)
design$Condition <- factor(design$Condition, levels = c("Obeso2", "Obeso1"))
design$Condition

  # 6.7. Nos aseguramos de que el orden coincide entre dge y design
design <- design[colnames(dge$counts), ,drop = FALSE]
design


# 7. EXPLORACION DESCRIPTIVA----------------------------------------------------
# Una vez que hemos formateado todo el conjunto de datos, vamos a hacer una 
# exploración descriptiva de la información del proyecto

  # 7.1. Miramos el número de genes y meustras que tenemos, y la distribución de
  #      las condiciones
cat("Genes en la matriz:", nrow(dge$counts), "\n")    # 37
cat("Muestras en la matriz:", ncol(dge$counts), "\n") # 5
print(table(design$Condition)) 

  # 7.2. Genes detectados (conteo > 0) por muestra
cat("Genes con 0 conteos en todas las muestras:", sum(rowSums(dge$counts) == 0), "\n")
colSums(dge$counts > 0)

  # 7.3. Cuántos conteos tenemos por muestra
lib <- data.frame(millones = colSums(dge$counts) / 1e6,
                  condition = design$Condition)
lib
  
  # 7.4. Plot del tamaño de la librería
ggplot(lib, aes(x = colnames(dge$counts), y = millones, fill = condition)) +
  geom_col() +
  labs(y = "Millones de conteos", title = "Tamaño de librería por muestra") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# ==============================================================================
# COMPROBAR SI REALMENTE ES NECESARIA LA NORMALIZACION
# ==============================================================================

# 1. Comprobamos si las muestras tienen distinta profundidad de secuenciacion 
dge$samples[, "lib.size", drop = FALSE] # Rango de 86-116

    # - Si todas las muestras tienen tamaños de biblioteca similares, hay poca
    #   diferencia en profundidad de secuenciación.

    # - Si algunas tienen muchas más lecturas que otras, existe una diferencia
    #   de profundidad que debe tenerse en cuenta.


# ==============================================================================
# NORMALIZACION
# ==============================================================================
# 1. Creamos matriz de diseño
design_matrix <- model.matrix(~Condition, data = design)
design_matrix

# 2. Filtramos: no lo hago porque no nos interesa filtrar aún mas los 37 genes (que ya son pocos)
#keep <- filterByExpr(dge,design=design_matrix)
#dge <- dge[keep, , keep.lib.sizes = FALSE ]

# 3. Normalizamos con TMM: normLibSizes() calcula los factores de normalización que 
# corrigen las diferencias de composición entre bibliotecas.
dge$samples
dge <- normLibSizes(dge, method = "TMM")

  # Consultamos los factores obtenidos
dge$samples

# 4. Comprobamos el resultado de la normalización
    # comparamos los tamaños de biblioteca originales con los tamaños efectivos
    # después de aplicar TMM:
normalizacion <- data.frame(
  Muestra = rownames(dge$samples),
  Tamano_biblioteca = dge$samples$lib.size,
  Factor_TMM = dge$samples$norm.factors,
  Tamano_efectivo = dge$samples$lib.size *
    dge$samples$norm.factors
)
normalizacion

# 5. Lo podemos comprpobar representándolo gráficamente:
ggplot(normalizacion, aes(x = Muestra, y = Tamano_efectivo,
                          fill = Muestra)) +
  geom_col() +
  labs(
    title = "Tamaño efectivo de las bibliotecas tras normalización TMM",
    x = "Muestra",
    y = "Tamaño efectivo"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )


# ==============================================================================
# EXPRESION DIFERENCIAL CON EDGER
# ==============================================================================
# 1. Estimamos la dispersión de todas las muestras
dge <- estimateDisp(dge, design_matrix)

# 2. Ajustamos el modeloa los "counts" para cada gen
fit <- glmQLFit(dge, design_matrix, robust = TRUE)

# 3. Comparamos Obeso2 frente a Obeso1
qlf <- glmQLFTest(fit, coef = "ConditionObeso1")

# 4. Obtenemos los resultados
res <- topTags(qlf, n = Inf)$table
res 

  # Le añadimos una columna de genes 
res$Gene <- rownames(res)
res

# Podemos guardar los resultados en un csv
#write.csv(results, "Resultados_edgeR.csv")

# Explicación de los resultados ------------------------------------------------
  # logFC	Cambio de expresión entre Obeso1 y Obeso2 en escala logarítmica de base 2.
      # - logFC > 0: el gen tiene mayor expresión en Obeso1.
      # - logFC < 0: el gen tiene mayor expresión en Obeso2.
      # - logFC = 0: no existe diferencia de expresión estimada.
  # logCPM	Expresión media del gen en logaritmo de cuentas por millón (CPM).
      # - Valores altos: genes con mayor expresión.
      # - Valores bajos: genes con menor expresión.
  # F	Estadístico de la prueba de expresión diferencial quasi-likelihood F-test.
      # - Valores elevados de F indican mayor evidencia contra la hipótesis de ausencia de diferencias.
      # - Valores pequeños indican menor evidencia de diferencias.
  # PValue	Valor p: probabilidad de observar un resultado tan extremo como el obtenido si no existiera diferencia real de expresión.
      # - PValue < 0.05: resultado estadísticamente significativo sin corregir por comparaciones múltiples.
      # - PValue ≥ 0.05: no alcanza ese umbral.
  # FDR	Valor p ajustado por comparaciones múltiples mediante el método de Benjamini-Hochberg. Seria EQUIVALENTE PadJ de DeSEQ
      # - FDR < 0.05: evidencia estadística significativa después de corregir las comparaciones múltiples.
      # - FDR ≥ 0.05: no se considera estadísticamente significativo con ese umbral.

# 5. SELECCIÓN DE DEGS-------------------------------------------------------------
  # 5.2. Convertimos los resultados en un data.frame
res_df <- as.data.frame(res)

  # 5.2. Seleccionamos los genes diferencialmente expresados (DEGs), en base a un umbral 
  #      FDR < 0.05 y logFC > 1
res_sig <- res_df[which(res$FDR < 0.05 & abs(res$logFC) > 1), ]

  # 5.3. Calculamos el número de genes sobreexpresados e infraexpresados
n_up   <- sum(res_sig$logFC > 0)
n_down <- sum(res_sig$logFC < 0)
cat("DEGs totales:", nrow(res_sig), "| sobreexpresados:", n_up, "| infraexpresados:", n_down, "\n")
res_sig

  # Podemos guardar los DEGs en un csv
#write.csv(DEGs, "DEGs.csv")

# 6. Calculamos los top 10 genes por FDR (desempate por |logFC|)
res_ordered <- res_df[order(res_df$FDR, -abs(res_df$logFC)), ]
topN <- head(res_ordered, 10)
topN[, c("logFC", "FDR")]
cat("Gen con menor FDR:", topN$etiqueta[1], "| log2FC =", topN$logFC[1],"\n")
cat("De los", 10, "top, sobreexpresados:", sum(topN$logFC > 0), "\n")


# ==============================================================================
# VISUALIZACIÓN DE LOS RESULTADOS
# ==============================================================================
# 1. MA plot
plotMD(qlf, 
       status = decideTests(qlf),
       main = "MA plot: Obeso1 vs Obeso2",
       xlab = "Expresión media (log2 CPM)",
       ylab = "log2FC (Obeso1 / Obeso2)"
      ) 

# 2. VOLCANO PLOT---------------------------------------------------------------
  # 2.1. Cargamos las librerías necesarias 
library(EnhancedVolcano)

  # 2.2. Hacemos el Volcano plot de los resultados comparando el log2foldchange
  #      con el FDR. 
EnhancedVolcano(res_df, lab=res_df$Gene, x='logFC', y='FDR')

  # 2.3. Podemos repetir el proceso con los DEGs
EnhancedVolcano(res_sig, lab=res_sig$Gene, x='logFC', y='FDR')

# 3. HEATMAP------------------------------------------------------------------
  # 3.1. Cargamos la libreria
library(pheatmap)

  # 3.2. Obtenemos la expresión normalizada en log2CPM
logCPM <- cpm(dge, log = TRUE, prior.count = 2)
logCPM
dim(logCPM) # 37 x 5 

  # 3.3. Obtenemos los identificadores de los genes
deg_ids <- intersect(rownames(res_sig), rownames(logCPM))
deg_ids

  # 3.4. Extraer la expresión de los DEGs
mat_deg <- logCPM[deg_ids, , drop = FALSE]
mat_deg

  # 3.5. Estandarizamos/escalamos cada gen (media 0 y desviación estándar 1)
mat_deg <- t(scale(t(mat_deg)))
mat_deg

  # 3.6. Eliminamos los genes sin variabilidad
mat_deg <- mat_deg[complete.cases(mat_deg), , drop = FALSE]
mat_deg

  # 3.7. Preparamos las anotaciones
annotation_col <- data.frame(Condition = design$Condition)
annotation_col

  # 3.8. Hacemos que las filas sean las muestras
rownames(annotation_col) <- rownames(design)
annotation_col

  # 3.9. Nos aseguramos de mantener el orden
annotation_col <- annotation_col[colnames(mat_deg), , drop = FALSE]
annotation_col

  # 3.10. Generación del plot
pheatmap(mat_deg, show_rownames = TRUE,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         annotation_col = annotation_col,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "Heatmap de los DEGs")
