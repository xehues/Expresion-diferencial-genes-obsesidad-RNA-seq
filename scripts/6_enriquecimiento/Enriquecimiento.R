# ==============================================================================
# ANÁLISIS DE ENRIQUECIMIENTO
# ==============================================================================
# 1. Instalamos los paquetes que podamos necesitar.
pkgs_bioc <- c("clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot")
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p)
  library(p, character.only = TRUE)
}

# 2. Cambiamos los nombres de los genes a ENTREZID

  # 2.1. Datos que habría que importar
  # results y res_df: resultados (con el ID de los Genes) y dataframe de los resultados
  # DEGs: lista de los nombres de los genes diferencialmente expresados

  # 2.2.Transformamos los nombres de los genes del tipo SYMBOL al tipo ENTREZ
genes <- rownames(results)
deg_genes <- rownames(DEGs)

map <- bitr(genes, # lista de genes
     fromType = "SYMBOL", # tipo de la entrada (ej: PCSK1)
     toType = "ENTREZID", # tipo de la salida 
     OrgDb = org.Hs.eg.db) # Este BD de anotacion de humano mapea las entradas de ENTREZ 
length(map$SYMBOL) # 36 genes --> falta KIAA1109

  # 2.3.Creamos un conjunto de datos con símbolos únicos y los resultados de significancia
genes_df <- unique(data.frame(symbol = genes,
                              log2FC = res_df$logFC,
                              FDR = res_df$FDR,
                              stringsAsFactors = FALSE))
genes_df

  # 2.4. Ahora vamos a ver, del total de genes de nuestro estudio, cuáles de los 
  #      diferencialmente expresados están bien mapeados con la base de datos
universe_entrez <- unique(map$ENTREZID)
length(universe_entrez) # 36
deg_entrez  <- unique(map$ENTREZID[map$SYMBOL  %in% deg_genes])
length(deg_entrez) # 7

# Comprobaciones
cat("Genes totales:", nrow(results), "\n")
cat("Genes con FDR < 0.05:", sum(results$FDR < 0.05), "\n")
cat("Genes con FDR < 0.05 y |logFC| > 1:",
    sum(results$FDR < 0.05 & abs(results$logFC) > 1), "\n")
intersect(deg_entrez, universe_entrez) # miramos si los DEGs se encuentran dentro de los genes

# 3. USANDO LA BASE DE DATOS GENE ONTOLOTY--------------------------------------
  # 3.1. Realizamos el ORA (overrepresentation gene analysis) con GO 
  #      (Biological Process). En este punto es importante ver que si 
  #      no hay ningún término significativo, el análisis devolverá un NULL y 
  #      las líneas siguientes dará error. En ese caso, habrá que revisar los 
  #      umbrales de los DEGs o trabajar con el conjunto completo de genes
ego_bp <- enrichGO(gene = deg_entrez, universe = universe_entrez,
                   OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "BP", # BP (proceso biológico), MF (función molecular), CC (componente celular)
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.6, qvalueCutoff = 0.6, # tuve que subir mucho los cutoff values para que saliera algo
                   minGSSize = 1, # minimal size of genes annotated by Ontology term for testing, lo hice mucho mas pequeño
                   maxGSSize = 100,
                   readable = TRUE)
ego_bp
ego_df <- as.data.frame(ego_bp)
nrow(ego_df) # nº de términos significativos
head(ego_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal

  # 3.2. Hacemos un Dot Plot de los resultados de enriquecimiento
dotplot(ego_bp, color = "p.adjust", showCategory = 10) + ggtitle("GO:BP enrichment (ORA)") + theme(axis.text.y=element_text(size=8))

  # 3.3. Generamos un gráfico de nodos
ego_bp_symbol <- setReadable(ego_bp, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(ego_bp_symbol, showCategory = 6)


# 4. USANDO LA BASE DE DATOS REACTOME ------------------------------------------
  # 4.1. Realizamos el ORA con Reactome 
e_reactome <- enrichPathway(gene = deg_entrez,
                            organism = "human",
                            pvalueCutoff = 0.6,
                            pAdjustMethod = "BH",
                            universe = universe_entrez,
                            minGSSize = 1,
                            qvalueCutoff = 0.6)
e_reactome
e_reactome_df <- as.data.frame(e_reactome)
nrow(e_reactome_df) # nº de términos significativos
head(e_reactome_df[, c("ID", "Description", "GeneRatio", "Count", "p.adjust")]) # el primero es el principal

  # 4.2. Dot Plot
dotplot(e_reactome, showCategory = 10) + ggtitle("Reactome enrichment (ORA)") + theme(axis.text.y=element_text(size=6))

  # 4.3. Plot con nodos
e_reactome_symbol <- setReadable(e_reactome, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
cnetplot(e_reactome_symbol, showCategory = 6)


# ==============================================================================
# GSEA (Gene set enrichment analysis)
# ==============================================================================
# En los GSEA no se necesita un umbral de DEGs, ya que usa todos los genes ordenados. 
# Por lo tanto, vamos a ordenarlos por 'stat' (log2GC dividido por su error), 
# que penaliza los genes con pocos conteos

# 1. Con EdgeR tenemos el FC y F. Caclulamos 'stat' como: sign(res_df$logFC) * sqrt(res_df$F)
#    También generamos una columna "Gene.Id"
res_df$Gene.ID <- rownames(res_df)
res_df$stat <- sign(res_df$logFC) * sqrt(res_df$F) 
res_df

# 2. Generamos la lista de genes, que tendrá el nombre del gen (en SYMBOL), 
#    stat, y el ID en ENTREZ
gl <- merge(res_df[, c("Gene.ID", "stat")], map, 
            by.x = "Gene.ID", # res_df tenia en Gene.ID los IDs del gen, y luego stat
            by.y = "SYMBOL")  # Map tenia en SYMBOL los IDs del gen y luego ENTREZID
gl
gl <- gl[!is.na(gl$stat), ] # se quitan los que tentgan stat 0/NA
gl <- gl[!duplicated(gl$ENTREZID), ] # Eliminamos duplicados por ENTREZID (manteniendo el valor de mayor |log2FC|)
gl
geneList <- sort(setNames(gl$stat, gl$ENTREZID), decreasing = TRUE) # Matriz que ordena los genes por valor de  stat
geneList

# 3. Se hace el GSEA con Gene Ongoloty 
gsea_go <- gseGO(geneList = geneList, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                 ont = "BP", minGSSize = 1, # lo hice mas pequeño 
                 maxGSSize = 100,
                 pAdjustMethod = "BH", pvalueCutoff = 0.7, # lo aumenté mucho
                 eps = 0, verbose = FALSE)

    # NES > 0 enriquecimiento en genes sobreexpresados, 
    # NES < 0 enriqucimiento en genes infraexpresados
head(gsea_go@result[, c("Description", "NES", "p.adjust")], 20) 

  # 3.1. Dot plot del GSEA con GO
dotplot(gsea_go, showCategory = 10) +
  ggtitle("GSEA GO:BP") +
  theme(axis.text.y = element_text(size = 6))

  # 3.2. Ridge Plotd el GSEA con GO
ridgeplot(gsea_go, showCategory = 6) + ggtitle("GSEA GO:BP") + theme(axis.text.y = element_text(size = 8))

# Cómo interpretar un gráfico ridge:--------------------------------------------
  # Cada cresta corresponde a un conjunto de genes (término o ruta) que es significativo 
  # en el análisis GSEA. 
  # - El eje X es la métrica que utilizamos para ordenar los genes, el estadístico 
  #   de 'stat'. 
  # - La forma de la cresta es la distribución (densidad) de esa métrica en los 
  #   genes que componen el conjunto. 
  #     - Una cresta desplazada a la derecha (valores positivos) indica que sus
  #       genes tienden a estar sobreexpresados en la condición de interés (NES > 0). 
  #     - Si está a la izquierda, tienden a estar infraexpresados (NES < 0). 
  #     - Una cresta centrada en 0 indica que no hay desplazamiento.
  # - La altura indica dónde se concentran los genes, no significa más expresión, 
  #   ni más importante

# 4. Se hace el GSEA con Reactome----------------------------------------------- 
gsea_reactome <- gsePathway(
  geneList = geneList,
  organism = "human",
  minGSSize = 1,
  pvalueCutoff = 0.7,
  pAdjustMethod = "BH"
)

gsea_reactome

  # 4.1. Dot plot del GSEA con Reactome
dotplot(gsea_reactome, showCategory = 10) +
  ggtitle("GSEA Reactome") +
  theme(axis.text.y = element_text(size = 8))

  # 4.2. Dot plot del GSEA con Reactome
ridgeplot(gsea_reactome, showCategory = 6) + ggtitle("GSEA Reactome") + theme(axis.text.y = element_text(size = 8))
