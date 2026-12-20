# ==============================================================================
# 1. LIBRERIAS Y RUTAS
# ==============================================================================

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(enrichplot)
library(ggplot2)

pipeline <- match.arg(
  Sys.getenv("PIPELINE", "edgeR"),
  c("edgeR", "DESeq2")
)

if (pipeline == "edgeR") {

  run <- Sys.getenv(
    "RUN_DIR",
    "resultados/STAR_Salmon_edgeR"
  )

  input <- file.path(run, "Resultados_edgeR")

} else {

  run <- Sys.getenv(
    "RUN_DIR_DESEQ2",
    "resultados/Salmon_DESeq2"
  )

  input <- file.path(run, "Resultados_DESeq2")

}

out <- file.path(run, "Resultados_enriquecimiento")

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)


# ==============================================================================
# 2. IMPORTACION DE LOS RESULTADOS DE EDGER
# ==============================================================================

res_df <- read.csv(
  file.path(input, "Resultados_completos.csv")
)

res_sig <- read.csv(
  file.path(input, "Genes_significativos.csv")
)

if (pipeline == "edgeR") {

  stopifnot(
    all(
      c("Gene", "logFC", "FDR", "F") %in%
        colnames(res_df)
    )
  )

} else {

  stopifnot(
    all(
      c("Gene", "log2FoldChange", "padj", "stat") %in%
        colnames(res_df)
    )
  )

  # Adaptamos las columnas de DESeq2
  # para utilizar el mismo código posterior

  res_df$logFC <- res_df$log2FoldChange

  res_df$FDR <- res_df$padj

}

stopifnot("Gene" %in% colnames(res_sig))

res <- res_df


# ==============================================================================
# 3. CONVERSION DE LOS GENES A ENTREZID
# ==============================================================================

# Identificamos los genes analizados y los DEGs

genes <- unique(res_df$Gene[
  is.finite(res_df$FDR) & is.finite(res_df$logFC)
])

deg_genes <- unique(res_sig$Gene)

# Transformamos los identificadores de SYMBOL a ENTREZID

map <- bitr(
  genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Creamos un conjunto de datos con los símbolos y
# los resultados de significación estadística

genes_df <- unique(
  data.frame(
    symbol = res_df$Gene,
    log2FC = res_df$logFC,
    FDR = res_df$FDR,
    stringsAsFactors = FALSE
  )
)

# Universo: genes analizados con identificador ENTREZID

universe_entrez <- unique(map$ENTREZID)

# Genes diferencialmente expresados con identificador ENTREZID

deg_entrez <- unique(
  map$ENTREZID[map$SYMBOL %in% deg_genes]
)

# Identificamos los genes que no se han podido convertir

genes_no_mapeados <- setdiff(
  genes,
  map$SYMBOL
)

degs_no_mapeados <- setdiff(
  deg_genes,
  map$SYMBOL
)

# Comprobaciones

cat("Genes totales:", nrow(res), "\n")

cat(
  "Genes con FDR < 0.05:",
  sum(res$FDR < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Genes con FDR < 0.05 y |logFC| > 1:",
  sum(
    res$FDR < 0.05 & abs(res$logFC) > 1,
    na.rm = TRUE
  ),
  "\n"
)

cat("Genes del universo:", length(universe_entrez), "\n")
cat("DEGs mapeados:", length(deg_entrez), "\n")

cat(
  "Genes no mapeados:",
  paste(genes_no_mapeados, collapse = ", "),
  "\n"
)

cat(
  "DEGs no mapeados:",
  paste(degs_no_mapeados, collapse = ", "),
  "\n"
)

# Guardamos la correspondencia de identificadores

write.csv(
  map,
  file.path(out, "Correspondencia_ENTREZID.csv"),
  row.names = FALSE
)

write.csv(
  genes_df,
  file.path(out, "Genes_analizados.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Gene = genes_no_mapeados),
  file.path(out, "Genes_no_mapeados.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Gene = degs_no_mapeados),
  file.path(out, "DEGs_no_mapeados.csv"),
  row.names = FALSE
)


# ==============================================================================
# 4. FUNCIONES AUXILIARES
# ==============================================================================

# Guardar los resultados incluso cuando no se encuentran términos

guardar_resultados <- function(resultado, nombre, ora = FALSE) {

  if (is.null(resultado)) {

    tabla <- data.frame(
      ID = character(),
      Description = character(),
      pvalue = numeric(),
      p.adjust = numeric()
    )

  } else {

    tabla <- as.data.frame(resultado)

    if (nrow(tabla) > 0) {
      stopifnot(
        all(c("pvalue", "p.adjust") %in% names(tabla))
      )

      # Seleccionar únicamente términos signficativos

      keep <- !is.na(tabla$pvalue) &
        !is.na(tabla$p.adjust) &
        tabla$pvalue < 0.05 &
        tabla$p.adjust < 0.05

      # Aplicar el criterio de qvalue en ORA
      # cuando existen valores estimables

      if (ora &&
          "qvalue" %in% names(tabla) &&
          any(is.finite(tabla$qvalue))) {

        keep <- keep &
          !is.na(tabla$qvalue) &
          tabla$qvalue < 0.05
          }
      tabla <- tabla[keep, , drop = FALSE]
    }

  }

  write.csv(
    tabla,
    file.path(out, nombre),
    row.names = FALSE
  )

  cat(
    nombre, ":",
    nrow(tabla),
    "términos significativos\n"
  )

  return(tabla)
}


# Guardar las figuras con una resolución de 300 dpi

guardar_grafico <- function(grafico, nombre) {

  tryCatch(

    ggsave(
      file.path(out, nombre),
      plot = grafico,
      width = 10,
      height = 8,
      dpi = 300,
      bg = "white"
    ),

    error = function(e) {

      warning(
        "No se pudo generar ", nombre,
        ": ", conditionMessage(e)
      )

    }
  )
}


# ==============================================================================
# 5. ORA CON GENE ONTOLOGY
# ==============================================================================

# Análisis de sobrerrepresentación de procesos biológicos

ego_bp <- NULL

if (length(deg_entrez) > 0) {

  ego_bp <- enrichGO(
    gene = deg_entrez,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    minGSSize = 1,
    maxGSSize = 100,
    readable = TRUE
  )

}

# Guardamos los resultados del análisis

ego_df <- guardar_resultados(
  ego_bp,
  "ORA_GO_Resultados.csv",
  ora = TRUE
)

# Generamos las figuras únicamente si existen resultados

if (nrow(ego_df) > 0) {
  ego_bp@result <- ego_bp@result[
  ego_bp@result$ID %in% ego_df$ID,
  ,
  drop = FALSE
]
  
  print(head(ego_df))

  # Dot plot

  guardar_grafico(

    dotplot(
      ego_bp,
      color = "p.adjust",
      showCategory = 10
    ) +
      ggtitle("Enriquecimiento GO: procesos biológicos") +
      labs(subtitle = "ORA - Obeso1 frente a Obeso2") +
      theme(axis.text.y = element_text(size = 8)),

    "ORA_GO_Dotplot.png"

  )

  # Gráfico de nodos
  # Los identificadores ya son legibles gracias a readable = TRUE

  ego_bp_symbol <- ego_bp

  guardar_grafico(

    cnetplot(
      ego_bp_symbol,
      showCategory = 6
    ) +
      ggtitle("Red de genes y procesos biológicos: GO"),

    "ORA_GO_Cnetplot.png"

  )

} else {

  cat("No se encontraron términos GO significativos.\n")

}


# ==============================================================================
# 6. ORA CON REACTOME
# ==============================================================================

e_reactome <- NULL

if (length(deg_entrez) > 0) {

  e_reactome <- enrichPathway(
    gene = deg_entrez,
    organism = "human",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    universe = universe_entrez,
    minGSSize = 1,
    maxGSSize = 100,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

}

# Guardamos los resultados

e_reactome_df <- guardar_resultados(
  e_reactome,
  "ORA_Reactome_Resultados.csv",
  ora = TRUE
)

if (nrow(e_reactome_df) > 0) {

  e_reactome@result <- e_reactome@result[
  e_reactome@result$ID %in% e_reactome_df$ID,
  ,
  drop = FALSE
]
  
  print(head(e_reactome_df))

  # Dot plot

  guardar_grafico(

    dotplot(
      e_reactome,
      color = "p.adjust",
      showCategory = 10
    ) +
      ggtitle("Enriquecimiento de rutas Reactome") +
      labs(subtitle = "ORA - Obeso1 frente a Obeso2") +
      theme(axis.text.y = element_text(size = 8)),

    "ORA_Reactome_Dotplot.png"

  )

  # Gráfico de nodos

  e_reactome_symbol <- e_reactome

  guardar_grafico(

    cnetplot(
      e_reactome_symbol,
      showCategory = 6
    ) +
      ggtitle("Red de genes y rutas Reactome"),

    "ORA_Reactome_Cnetplot.png"

  )

} else {

  cat("No se encontraron rutas Reactome significativas.\n")

}


# ==============================================================================
# 7. PREPARACION DEL ANALISIS GSEA
# ==============================================================================

# GSEA utiliza una lista ordenada de todos los genes analizados.
# No se limita a los DEGs.

# Calculamos un estadístico con dirección a partir
# del estadístico F y el signo del logFC.

if (pipeline == "edgeR") {

  res_df$stat <- sign(res_df$logFC) * sqrt(res_df$F)

}

# Asociamos cada estadístico con su identificador ENTREZID

gl <- merge(
  res_df[, c("Gene", "stat")],
  map,
  by.x = "Gene",
  by.y = "SYMBOL"
)

# Eliminamos los estadísticos no válidos

gl <- gl[
  is.finite(gl$stat),
]

# Ordenamos por magnitud absoluta del estadístico

gl <- gl[
  order(-abs(gl$stat), gl$Gene, gl$ENTREZID),
]

# Si existen identificadores ENTREZID duplicados,
# conservamos el de mayor magnitud absoluta del estadístico

gl <- gl[
  !duplicated(gl$ENTREZID),
]

# Creamos la lista ordenada de genes

geneList <- sort(
  setNames(gl$stat, gl$ENTREZID),
  decreasing = TRUE
)

cat(
  "Genes incluidos en GSEA:",
  length(geneList),
  "\n"
)

# Guardamos la lista utilizada en GSEA

write.csv(
  data.frame(
    ENTREZID = names(geneList),
    stat = as.numeric(geneList)
  ),
  file.path(out, "GSEA_Lista_genes.csv"),
  row.names = FALSE
)


# ==============================================================================
# 8. GSEA CON GENE ONTOLOGY
# ==============================================================================

gsea_go <- NULL

# Fijamos una semilla para facilitar la reproducibilidad

set.seed(42)

if (length(geneList) >= 2 && any(geneList != 0)) {

  gsea_go <- gseGO(
    geneList = geneList,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    minGSSize = 1,
    maxGSSize = 100,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    eps = 0,
    verbose = FALSE
  )

}

# Guardamos los resultados

gsea_go_df <- guardar_resultados(
  gsea_go,
  "GSEA_GO_Resultados.csv"
)

if (nrow(gsea_go_df) > 0) {
  gsea_go@result <- gsea_go@result[
  gsea_go@result$ID %in% gsea_go_df$ID,
  ,
  drop = FALSE
]

  print(head(gsea_go_df))

  # Dot plot

  guardar_grafico(

    dotplot(
      gsea_go,
      showCategory = 10
    ) +
      ggtitle("GSEA: procesos biológicos de Gene Ontology") +
      labs(subtitle = "Obeso1 frente a Obeso2") +
      theme(axis.text.y = element_text(size = 8)),

    "GSEA_GO_Dotplot.png"

  )

  # Ridge plot

  guardar_grafico(

    ridgeplot(
      gsea_go,
      showCategory = 6
    ) +
      ggtitle("Distribución de los estadísticos: GSEA GO") +
      theme(axis.text.y = element_text(size = 8)),

    "GSEA_GO_Ridgeplot.png"

  )

} else {

  cat("No se encontraron términos GO significativos mediante GSEA.\n")

}


# ==============================================================================
# 9. GSEA CON REACTOME
# ==============================================================================

gsea_reactome <- NULL

set.seed(42)

if (length(geneList) >= 2 && any(geneList != 0)) {

  gsea_reactome <- gsePathway(
    geneList = geneList,
    organism = "human",
    minGSSize = 1,
    maxGSSize = 100,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose = FALSE
  )

}

# Guardamos los resultados

gsea_reactome_df <- guardar_resultados(
  gsea_reactome,
  "GSEA_Reactome_Resultados.csv"
)

if (nrow(gsea_reactome_df) > 0) {
  gsea_reactome@result <- gsea_reactome@result[
  gsea_reactome@result$ID %in% gsea_reactome_df$ID,
  ,
  drop = FALSE
]

  print(head(gsea_reactome_df))

  # Dot plot

  guardar_grafico(

    dotplot(
      gsea_reactome,
      showCategory = 10
    ) +
      ggtitle("GSEA: rutas metabólicas y biológicas de Reactome") +
      labs(subtitle = "Obeso1 frente a Obeso2") +
      theme(axis.text.y = element_text(size = 8)),

    "GSEA_Reactome_Dotplot.png"

  )

  # Ridge plot

  guardar_grafico(

    ridgeplot(
      gsea_reactome,
      showCategory = 6
    ) +
      ggtitle("Distribución de los estadísticos: GSEA Reactome") +
      theme(axis.text.y = element_text(size = 8)),

    "GSEA_Reactome_Ridgeplot.png"

  )

} else {

  cat("No se encontraron rutas Reactome significativas mediante GSEA.\n")

}


# ==============================================================================
# 10. RESUMEN DE LOS RESULTADOS
# ==============================================================================

resumen <- data.frame(
  Analisis = c(
    "ORA GO",
    "ORA Reactome",
    "GSEA GO",
    "GSEA Reactome"
  ),
  Terminos_significativos = c(
    nrow(ego_df),
    nrow(e_reactome_df),
    nrow(gsea_go_df),
    nrow(gsea_reactome_df)
  )
)

print(resumen)

write.csv(
  resumen,
  file.path(out, "Resumen_enriquecimiento.csv"),
  row.names = FALSE
)


# ==============================================================================
# 11. METODOLOGIA Y VERSIONES
# ==============================================================================

writeLines(
  c(
    paste(
      "Análisis de enriquecimiento funcional a partir de ",
      pipeline
    ),
    "Contraste: Obeso1 frente a Obeso2",
    "Organismo: Homo sapiens",
    "Bases de datos: Gene Ontology y Reactome",
    "Métodos: ORA y GSEA",
    "Corrección por comparaciones múltiples: Benjamini-Hochberg",
    "Umbral de significación: 0.05",
    "Tamaño mínimo de conjuntos génicos: 1",
    if (pipeline == "edgeR") {
      "Estadístico GSEA: sign(logFC) * sqrt(F)"
    } else {
      "Estadístico GSEA: estadístico de Wald de DESeq2"
    },
    "Semilla GSEA: 42",
    "Limitación: panel reducido de genes candidatos",
    "Interpretación exploratoria"
  ),
  file.path(out, "Metodologia.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "Versiones_R.txt")
)

cat("\nAnálisis de enriquecimiento finalizado.\n")

cat("Resultados guardados en:", out, "\n")
