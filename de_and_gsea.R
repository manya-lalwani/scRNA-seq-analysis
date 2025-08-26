##### Imports

library(Seurat)
library(dplyr)
library(openxlsx)
library(msigdbr)
library(fgsea)
library(tibble)
library(ggplot2)
library(presto)
library(scCustomize)

##### DEG summary

get_de_summary <- function(object, method) {
  Idents(object) <- "clusters.2"
  clusters <- as.numeric(levels(Idents(object)))
    
  Idents(object) <- "celltype.exp"
  results_df <- data.frame(
    cluster = integer(),
    top_control = character(),
    top_mutant = character(),
    stringsAsFactors = FALSE
  )
  for (cl in clusters) {
    markers <- FindMarkers(object, # mutant vs control for each cluster separately
                           ident.1 = paste("ctr", cl, sep = ""),
                           ident.2 = paste("mut", cl, sep = ""),
                           min.pct = 0.05, logfc.threshold = 0.1, only.pos = F, verbose = FALSE)
    genes <- markers %>%
      mutate(gene = rownames(.),
             pi = sign(avg_log2FC) * -log10(p_val)) %>%
      relocate(gene, .before = 1) %>%
      arrange(desc(abs(pi)))
    
    top_mutant <- genes %>%
      filter(pi < 0) %>%
      slice_min(pi, n = 50) %>%
      pull(gene) %>%
      paste(collapse = ", ")
    
    top_control <- genes %>%
      filter(pi > 0) %>%
      slice_max(pi, n = 50) %>%
      pull(gene) %>%
      paste(collapse = ", ")
    
    results_df <- rbind(results_df, data.frame(
      cluster = cl,
      top_control = top_control,
      top_mutant = top_mutant,
      stringsAsFactors = FALSE
    ))
    
  }
  write.xlsx(results_df, file = "results/de_and_gsea/de_summary_ctrl_vs_mut.xlsx")
}

##### DEG detailed

get_de_detailed <- function(object, method) {
  Idents(object) <- "clusters.2"
  clusters <- as.numeric(levels(Idents(object)))
  
  Idents(object) <- "celltype.exp"
  results_df <- data.frame(
    cluster = integer(),
    top_control = character(),
    top_mutant = character(),
    stringsAsFactors = FALSE
  )
  for (cl in clusters) {
    markers <- FindMarkers(object, # mutant vs control for each cluster separately
                           ident.1 = paste("ctr", cl, sep = ""),
                           ident.2 = paste("mut", cl, sep = ""),
                           min.pct = 0.05, logfc.threshold = 0.1, only.pos = F, verbose = FALSE)
    genes <- markers %>%
      mutate(gene = rownames(.),
             pi = sign(avg_log2FC) * -log10(p_val)) %>%
      relocate(gene, .before = 1) %>%
      arrange(desc(abs(pi)))
    
    write.xlsx(genes, file = paste0("results/de_and_gsea/cluster", cl, "_DE_detailed.xlsx"))
  }
}

##### GSEA

get_gsea_data <- function(collection, subcollection = NULL) {
  if (is.null(subcollection)) {
    m_df <- msigdbr(species = "Mus musculus", collection = collection, db_species = "MM")
  } else {
    m_df <- msigdbr(species = "Mus musculus", collection = collection, subcollection = subcollection, db_species = "MM")
  }
  fgsea_sets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
  return(fgsea_sets)
}

run_gsea <- function(object, method, collection, subcollection) {
  
  Idents(object) <- "clusters.2"
  clusters <- as.numeric(levels(Idents(object)))
  
  Idents(object) <- "celltype.exp"
  top_markers_list <- list()
  for (cl in clusters) {
    markers <- FindMarkers(object,
                           ident.1 = paste("mut", cl, sep = ""),
                           ident.2 = paste("ctr", cl, sep = ""),
                           min.pct = 0.05, logfc.threshold = 0.1, only.pos = F, verbose = FALSE)
    markers <- markers %>%
      mutate(stat = sign(avg_log2FC) * -log10(p_val)) %>%
      arrange(desc(abs(stat)))
    
    gene_list <- markers$stat
    names(gene_list) <- rownames(markers)
    
    gene_list <- gene_list[!duplicated(names(gene_list))]
    gene_list <- gene_list[!is.na(gene_list)]
    
    fgseaRes<- fgsea(fgsea_sets, stats = gene_list)
    
    fgseaResTidy <- fgseaRes %>%
      as_tibble() %>%
      arrange(desc(NES))
    
    
    fgseaResTidy %>% 
      dplyr::select(-leadingEdge, -ES) %>% 
      arrange(padj) %>% 
      head()
    
    jpeg(paste("results/de_and_gsea/Mut_Cluster", cl, collection, subcollection, ".jpeg", sep="_"), width = 800, height = 350)
    
    print(ggplot(fgseaResTidy %>% filter(padj < 0.008) %>% head(n= 20), aes(reorder(pathway, NES), NES)) +
            geom_col(aes(fill= NES < 7.5)) +
            coord_flip() +
            labs(x="Pathway", y="Normalized Enrichment Score",
                 title=paste("UP in Mut Cluster", cl, collection, subcollection)) + 
            theme_minimal())
    
    dev.off()
  }
}

