
# ==============================================================================
# 1. LIBRERIAS Y RUTAS
# ==============================================================================

library(tximport)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(pheatmap)

run <- Sys.getenv("RUN_DIR", "resultados/STAR_Salmon_edgeR")

out <- file.path(run, "Resultados_edgeR")
dir.create(out, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# 2. IMPORTACION DE LOS DATOS
# ==============================================================================

# Tabla que relaciona los identificadores de los transcritos con los genes
tx2gene <- read.delim(
  "datos/referencias/Transcrito_a_Gen.tsv",
  header = FALSE,
  sep = "\t",
  col.names = c("TXNAME", "GENEID")
)

# Obtenemos los nombres de las muestras
samples <- scan(
  "datos/muestras.txt",
  what = character(),
  quiet = TRUE
)

# Rutas de los archivos de cuantificación de Salmon
files <- file.path(
  run,
  "Quant_STAR_Salmon_solapamiento",
  samples,
  "quant.sf"
)

names(files) <- samples

# Comprobamos que existen todos los archivos
stopifnot(all(file.exists(files)))

# Importamos los recuentos originales a nivel de gen
txi <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)

cat("Genes:", nrow(txi$counts), "\n")
cat("Muestras:", ncol(txi$counts), "\n")

# Consultamos el número de fragmentos por muestra
print(colSums(txi$counts))

# Guardamos la matriz original de recuentos
write.csv(
  txi$counts,
  file.path(out, "Recuentos_originales.csv")
)

write.csv(
  txi$length,
  file.path(out, "Longitudes_efectivas.csv")
)

write.csv(
  txi$abundance,
  file.path(out, "Abundancia_TPM.csv")
)

write.csv(
  data.frame(
    Muestra = names(files),
    Archivo = files,
    MD5 = unname(tools::md5sum(files))
  ),
  file.path(out, "Archivos_importados.csv"),
  row.names = FALSE
)


# ==============================================================================
# 3. DISEÑO EXPERIMENTAL
# ==============================================================================

# Importamos los metadatos de las muestras
design <- read.csv(
  "datos/referencias/Design_Obesos.csv"
)

# Conservamos únicamente las muestras del análisis
design <- design[design$Sample %in% samples, ]

rownames(design) <- design$Sample

# Ordenamos las muestras y conservamos la condición experimental
design <- design[samples, "Condition", drop = FALSE]

# Simplificamos los nombres de los grupos
design$Condition <- sub(
  "Sobrepeso/",
  "",
  design$Condition
)

# Establecemos Obeso2 como grupo de referencia
design$Condition <- factor(
  design$Condition,
  levels = c("Obeso2", "Obeso1")
)

# Comprobamos las condiciones y el orden de las muestras
stopifnot(!anyNA(design$Condition))
stopifnot(identical(rownames(design), colnames(txi$counts)))

# Creamos la matriz de diseño
design_matrix <- model.matrix(
  ~ Condition,
  data = design
)

print(design)
print(design_matrix)


# ==============================================================================
# 4. CREACION DEL OBJETO DGELIST
# ==============================================================================

# Utilizamos los recuentos originales y corregimos las diferencias
# de longitud de los transcritos mediante offsets

if ("DGEListFromTximport" %in% getNamespaceExports("edgeR")) {

  dge <- DGEListFromTximport(
    txi,
    group = design$Condition
  )

  metodo <- "Recuentos originales con corrección por longitud mediante offsets"

} else {

  # Alternativa para versiones anteriores de edgeR
  txi_ajustado <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    countsFromAbundance = "lengthScaledTPM"
  )

  dge <- DGEList(
    counts = txi_ajustado$counts,
    group = design$Condition
  )

  metodo <- "Recuentos ajustados mediante lengthScaledTPM"
}

cat("Método:", metodo, "\n")


# ==============================================================================
# 5. FILTRADO Y NORMALIZACION TMM
# ==============================================================================

# Eliminamos los genes con expresión insuficiente para el análisis
keep <- filterByExpr(
  dge,
  design = design_matrix
)

cat("Genes antes del filtrado:", nrow(dge), "\n")
cat("Genes conservados:", sum(keep), "\n")

# Guardamos el resultado del filtrado
write.csv(
  data.frame(
    Gene = rownames(dge),
    Conservado = keep
  ),
  file.path(out, "Genes_filtrados.csv"),
  row.names = FALSE
)

stopifnot(any(keep))

dge <- dge[keep, , keep.lib.sizes = FALSE]

# Calculamos los factores de normalización TMM
# Compatibilidad con distintas versiones de edgeR

if ("normLibSizes" %in% getNamespaceExports("edgeR")) {

  dge <- normLibSizes(
    dge,
    method = "TMM"
  )

} else {

  dge <- calcNormFactors(
    dge,
    method = "TMM"
  )

}

# Consultamos los tamaños originales y efectivos de las bibliotecas
normalizacion <- data.frame(
  Muestra = rownames(dge$samples),
  Condition = design$Condition,
  Tamano_biblioteca = dge$samples$lib.size,
  Factor_TMM = dge$samples$norm.factors,
  Tamano_efectivo = dge$samples$lib.size *
    dge$samples$norm.factors
)

print(normalizacion)

# Guardamos los factores de normalización
write.csv(
  normalizacion,
  file.path(out, "Factores_normalizacion.csv"),
  row.names = FALSE
)

# Guardamos la matriz de expresión normalizada
write.csv(
  cpm(dge, log = FALSE),
  file.path(out, "Expresion_normalizada_CPM.csv")
)


# ==============================================================================
# 6. EXPRESION DIFERENCIAL
# ==============================================================================

# Estimamos la dispersión de los recuentos
dge <- estimateDisp(
  dge,
  design_matrix
)

# Ajustamos el modelo lineal generalizado
fit <- glmQLFit(
  dge,
  design_matrix,
  robust = TRUE
)

# Comparamos Obeso1 frente a Obeso2
qlf <- glmQLFTest(
  fit,
  coef = "ConditionObeso1"
)

# Obtenemos los resultados de todos los genes
res <- topTags(qlf, n = Inf)$table

res$Gene <- rownames(res)

res_df <- as.data.frame(res)

# Seleccionamos los genes que superan ambos umbrales:
# FDR < 0.05 y |log2FC| > 1

res_sig <- res_df[
  which(res_df$FDR < 0.05 & abs(res_df$logFC) > 1),
]

# Interpretación:
# logFC positivo: mayor expresión en Obeso1
# logFC negativo: mayor expresión en Obeso2

n_up <- sum(res_sig$logFC > 0)

n_down <- sum(res_sig$logFC < 0)

cat(
  "Genes con FDR < 0.05:",
  sum(res_df$FDR < 0.05, na.rm = TRUE),
  "\n"
)

cat("DEGs totales:", nrow(res_sig), "\n")
cat("Sobreexpresados en Obeso1:", n_up, "\n")
cat("Sobreexpresados en Obeso2:", n_down, "\n")

print(res_sig)

# Guardamos los resultados completos
write.csv(
  res_df,
  file.path(out, "Resultados_completos.csv"),
  row.names = FALSE
)

# Guardamos los genes seleccionados
write.csv(
  res_sig,
  file.path(out, "Genes_significativos.csv"),
  row.names = FALSE
)


# ==============================================================================
# 7. CLASIFICACION DE LOS GENES
# ==============================================================================

# Clasificamos los genes según la significación estadística
# y la magnitud del cambio de expresión

res_df$Estado <- "No supera ambos umbrales"

res_df$Estado[
  res_df$FDR < 0.05 & res_df$logFC > 1
] <- "Mayor expresión en Obeso1"

res_df$Estado[
  res_df$FDR < 0.05 & res_df$logFC < -1
] <- "Mayor expresión en Obeso2"

# Colores utilizados en las visualizaciones
colores <- c(
  "No supera ambos umbrales" = "grey65",
  "Mayor expresión en Obeso1" = "#D73027",
  "Mayor expresión en Obeso2" = "#2166AC"
)


# ==============================================================================
# 8. VOLCANO PLOT
# ==============================================================================

volcano <- ggplot(
  res_df,
  aes(
    x = logFC,
    y = -log10(pmax(FDR, 1e-300)),
    colour = Estado
  )
) +

  geom_point(size = 3) +

  # Umbrales de log2FC
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +

  # Umbral de FDR
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  # Etiquetamos los genes que superan ambos umbrales
  geom_text_repel(
    data = subset(
      res_df,
      Estado != "No supera ambos umbrales"
    ),
    aes(label = Gene),
    show.legend = FALSE,
    max.overlaps = Inf
  ) +

  scale_colour_manual(values = colores) +

  labs(
    title = "Expresión diferencial mediante edgeR",
    subtitle = "Obeso1 frente a Obeso2",
    x = "log2 Fold Change (Obeso1 / Obeso2)",
    y = "-log10(FDR)",
    colour = "Expresión diferencial",
    caption = "Umbrales: FDR < 0.05 y |log2FC| > 1"
  ) +

  theme_minimal()

ggsave(
  file.path(out, "Volcano_edgeR.png"),
  volcano,
  width = 9,
  height = 6,
  dpi = 300
)


# ==============================================================================
# 9. MA PLOT
# ==============================================================================

ma <- ggplot(
  res_df,
  aes(
    x = logCPM,
    y = logFC,
    colour = Estado
  )
) +

  geom_point(size = 3) +

  # Línea que indica ausencia de cambio de expresión
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  # Umbrales del cambio de expresión
  geom_hline(
    yintercept = c(-1, 1),
    linetype = "dotted"
  ) +

  # Etiquetamos los genes seleccionados
  geom_text_repel(
    data = subset(
      res_df,
      Estado != "No supera ambos umbrales"
    ),
    aes(label = Gene),
    colour = "black",
    show.legend = FALSE,
    max.overlaps = Inf
  ) +

  scale_colour_manual(values = colores) +

  labs(
    title = "MA plot: Obeso1 frente a Obeso2",
    x = "Expresión media (log2 CPM)",
    y = "log2 Fold Change (Obeso1 / Obeso2)",
    colour = "Expresión diferencial",
    caption = "Umbrales: FDR < 0.05 y |log2FC| > 1"
  ) +

  theme_minimal()

ggsave(
  file.path(out, "MA_edgeR.png"),
  ma,
  width = 9,
  height = 6,
  dpi = 300
)


# ==============================================================================
# 10. TAMAÑO DE LAS BIBLIOTECAS
# ==============================================================================

# Calculamos el número de fragmentos cuantificados por muestra
lib <- data.frame(
  Muestra = samples,
  Fragmentos = colSums(txi$counts),
  Condition = design$Condition
)

grafico_lib <- ggplot(
  lib,
  aes(
    x = Muestra,
    y = Fragmentos,
    fill = Condition
  )
) +

  geom_col() +

  # Mostramos los valores encima de cada barra
  geom_text(
    aes(label = round(Fragmentos)),
    vjust = -0.5
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1))
  ) +

  scale_fill_manual(
    values = c(
      "Obeso1" = "#D73027",
      "Obeso2" = "#2166AC"
    )
  ) +

  labs(
    title = "Fragmentos cuantificados por Salmon",
    x = "Personaje",
    y = "Fragmentos estimados",
    fill = "Grupo metabólico"
  ) +

  theme_minimal() +

  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(out, "Tamano_bibliotecas.png"),
  grafico_lib,
  width = 9,
  height = 6,
  dpi = 300
)


# ==============================================================================
# 11. HEATMAP
# ==============================================================================

# Obtenemos la expresión normalizada en log2CPM
logCPM <- cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

# Identificadores de los genes seleccionados
deg_ids <- intersect(
  res_sig$Gene,
  rownames(logCPM)
)

# Comprobamos si existen genes seleccionados
if (length(deg_ids) > 0) {

  # Extraemos sus niveles de expresión normalizada
  mat_deg <- logCPM[deg_ids, , drop = FALSE]

  # Estandarizamos cada gen mediante Z-score
  # Media = 0 y desviación estándar = 1
  mat_deg <- t(scale(t(mat_deg)))

  # Eliminamos genes sin variabilidad
  mat_deg <- mat_deg[
    complete.cases(mat_deg),
    ,
    drop = FALSE
  ]

  # Preparamos las anotaciones correspondientes a cada muestra
  annotation_col <- design

  colnames(annotation_col) <- "Grupo metabólico"

  annotation_col <- annotation_col[
    colnames(mat_deg),
    ,
    drop = FALSE
  ]

  # Generamos el heatmap
  if (nrow(mat_deg) > 0) {

    pheatmap(
      mat_deg,

      show_rownames = TRUE,
      show_colnames = TRUE,

      cluster_rows = nrow(mat_deg) > 1,
      cluster_cols = TRUE,

      annotation_col = annotation_col,

      annotation_colors = list(
        "Grupo metabólico" = c(
          "Obeso1" = "#D73027",
          "Obeso2" = "#2166AC"
        )
      ),

      color = colorRampPalette(
        c("#2166AC", "white", "#D73027")
      )(100),

      legend = TRUE,
      annotation_legend = TRUE,

      angle_col = "45",

      main = "Heatmap de DEGs: expresión estandarizada (Z-score)",

      filename = file.path(
        out,
        "Heatmap_edgeR.png"
      ),

      width = 9,
      height = 7
    )

  } else {

    cat("No hay DEGs con variabilidad suficiente para generar el heatmap.\n")

  }

} else {

  cat("No hay DEGs para generar el heatmap.\n")

}


# ==============================================================================
# 12. INFORMACION DE METODOLOGIA Y VERSIONES
# ==============================================================================

# Guardamos la metodología utilizada en el análisis
writeLines(
  c(
    metodo,
    "Contraste: Obeso1 frente a Obeso2",
    "Normalización: TMM",
    "Filtrado: filterByExpr",
    "Prueba estadística: quasi-likelihood F-test",
    "Ajuste del modelo: glmQLFit, robust = TRUE",
    "Corrección por comparaciones múltiples: Benjamini-Hochberg",
    "Umbral: FDR < 0.05 y |logFC| > 1"
  ),
  file.path(out, "Metodologia.txt")
)

# Guardamos las versiones de R y de los paquetes utilizados
writeLines(
  capture.output(sessionInfo()),
  file.path(out, "Versiones_R.txt")
)

cat("Análisis finalizado.\n")

cat("Resultados guardados en:", out, "\n")
