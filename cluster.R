##### Imports 
library(ggplot2)

##### Merge control and mutant

merge_ctrl_mut <- function(ctrl_mut_list) {
  ctrl <- ctrl_mut_list[[1]]
  mut <- ctrl_mut_list[[2]]
  
  ctrl$Genotype <- "ctr"
  mut$Genotype <- "mut"
  
  full <- merge(ctrl, y = mut)
  return(full)
}

run_dimensionality_reduction <- function(object) {
  DefaultAssay(object) <- "RNA"
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
  print("Transforming...")
  object <- SCTransform(
    object,
    assay = 'RNA',
    new.assay.name = 'SCT',
    verbose = TRUE
  )
  object <- ScaleData(object)
  object <- RunPCA(object, verbose = FALSE)
  return(object)
}

decide_num_pcs <- function(object) {
  pca_dimplot <- DimPlot(object, reduction = "pca") + NoLegend()
  ggsave(filename = "results/cluster/pca_dimplot.png", plot = pca_dimplot, width = 7, height = 7)
  png("results/cluster/pca_heatmap.png", width = 7000, height = 7000)
  DimHeatmap(object, dims = 1:15, cells = 500, balanced = TRUE)
  dev.off()
  pca_elbowplot <- ElbowPlot(object)
  ggsave(filename = "results/cluster/pca_elbowplot.png", plot = pca_elbowplot, width = 7, height = 7)
  
  invisible(readline(prompt = "Examine the Elbow Plot in results/cluster. Press [Enter] when ready..."))
  num_pcs <- readline(prompt = "Input number of PCs to use: ")
  num_pcs <- as.integer(num_pcs)
  print(paste0("Using ", num_pcs, " PCs."))
  add_to_log(paste0("Using ", num_pcs, " PCs."), log_file, type = "info")
  
  return(num_pcs)
}

cluster <- function(object, method, num_pcs) {
  if (method == "CCA") {
    object <- IntegrateLayers(object = object, method = CCAIntegration, 
                              orig.reduction = "pca", new.reduction = "integrated.cca",
                              normalization.method = "SCT", verbose = F) 
    object <- FindNeighbors(object, reduction = "integrated.cca", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 0.5, cluster.name = "clusters", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.cluster", verbose = FALSE)
  } else if (method == "harmony") {
    object <- IntegrateLayers(object = object, method = HarmonyIntegration, 
                              orig.reduction = "pca", new.reduction = "integrated.harmony",
                              normalization.method = "SCT", verbose = F) 
    object <- FindNeighbors(object, reduction = "integrated.harmony", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 0.5, cluster.name = "clusters", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.harmony", dims = 1:30, reduction.name = "umap.cluster", verbose = FALSE)
  } else if (method == "RPCA") {
    object <- IntegrateLayers(object = object, method = RPCAIntegration, 
                              orig.reduction = "pca", new.reduction = "integrated.rpca",
                              normalization.method = "SCT", verbose = F) 
    object <- FindNeighbors(object, reduction = "integrated.rpca", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 0.5, cluster.name = "clusters", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.rpca", dims = 1:30, reduction.name = "umap.cluster", verbose = FALSE)
  } else {
    stop(paste("Method is not supported:", method))
  } 
  
  p <- DimPlot(object, 
                   pt.size = 1, 
                   label.size = 3, 
                   reduction = "umap.cluster",
                   group.by = "clusters",
                   combine = TRUE, 
                   label = TRUE) +
    ggtitle("Clustering")
  ggsave("results/cluster/clusters.png", p, width = 7, height = 7)
  
  p.split <- DimPlot(object, 
                   pt.size = 1, 
                   label.size = 3, 
                   reduction = "umap.cluster",
                   split.by = "Genotype",
                   group.by = "clusters",
                   combine = TRUE, 
                   label = TRUE) +
    ggtitle("Clustering")
  ggsave("results/cluster/clusters_ctrl_mut.png", p.split, width = 14, height = 7)
    
  print(p)
  return(object)
}

subset_clusters <- function(object) {

  p <- DimPlot(object, 
                   pt.size = 1, 
                   label.size = 3, 
                   reduction = "umap.cluster",
                   group.by = "clusters",
                   combine = TRUE, 
                   label = TRUE) +
    ggtitle("Clustering")
  print(p)
  
  clusters_to_use <- readline(prompt = "Input cluster numbers to use downstream as list (ex. 1,2,5) or [enter] to use all clusters: ")
  
  if (nzchar(clusters_to_use)) {
    clusters_vector <- as.numeric(strsplit(gsub(" ", "", clusters_to_use), ",")[[1]])
    add_to_log(paste0("Using cluster ", clusters_vector), log_file, type = "info")
  } else {
    clusters_vector <- NULL
  }
  
  if (!is.null(clusters_vector)) {
    cluster_col <- "clusters"
    object <- subset(full, cells = rownames(full@meta.data)[full@meta.data[[cluster_col]] %in% clusters_vector])
  }
  
  return(object)
}

recluster <- function(object, method, num_pcs, sex.markers) {
  object[["RNA"]] <- JoinLayers(object[["RNA"]])
  object <- AddModuleScore(object, features = list(sex.markers), name = "Sex.Score", ctrl = 5, assay = "SCT")
  
  DefaultAssay(object) <- "RNA"
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
  print("Transforming...")
  object <- SCTransform(
    object,
    assay = 'RNA',
    new.assay.name = 'SCT',
    vars.to.regress = c("percent.mt", "nFeature_RNA", "nCount_RNA", "Sex.Score1"),
    verbose = FALSE
  )
  
  if (method == "CCA") {
    object <- FindNeighbors(object, reduction = "integrated.cca", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 1.3, cluster.name = "clusters.2", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.cluster.2", verbose = FALSE)
  } else if (method == "Harmony") {
    object <- FindNeighbors(object, reduction = "integrated.harmony", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 0.5, cluster.name = "clusters.2", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.harmony", dims = 1:30, reduction.name = "umap.cluster.2", verbose = FALSE)
  } else if (method == "RPCA") {
    object <- FindNeighbors(object, reduction = "integrated.rpca", dims = 1:num_pcs)
    object <- FindClusters(object, resolution = 0.5, cluster.name = "clusters.2", verbose = FALSE)
    object <- RunUMAP(object, reduction = "integrated.rpca", dims = 1:30, reduction.name = "umap.cluster.2", verbose = FALSE)
  } else {
    stop(paste("Method is not supported:", method))
  } 

  p.2 <- DimPlot(object, 
                     pt.size = 1, 
                     label.size = 3, 
                     reduction = "umap.cluster.2",
                     group.by = "clusters.2",
                     combine = TRUE, 
                     label = TRUE) +
    ggtitle("Clustering 2")
  ggsave("results/cluster/clusters_2.png", p.2, width = 7, height = 7)
  print(p.2)
  return(object)
}

add_cell_type_annotations <- function(object, method) {
  
  new_cluster_ids_input <- readline(prompt = "Input cluster names from 0 to highest cluster number as list (ex. NK,T,Lymph) or [enter] to skip: ")
  if (nzchar(new_cluster_ids_input)) {
    new_cluster_ids <- as.character(unlist(strsplit(new_cluster_ids_input, ",")))
    names(new_cluster_ids) <- 0:(length(new_cluster_ids)-1)
    
    object$clusters.2.named <- plyr::mapvalues(
      x = as.character(object$clusters.2),
      from = names(new_cluster_ids),
      to = new_cluster_ids
    )
    object$celltype.exp <- paste0(object$Genotype, object$clusters.2)
    object$clusters.2.named <- factor(object$clusters.2.named)
    
    p.2.named <- DimPlot(object, 
                             pt.size = 1, 
                             label.size = 4, 
                             reduction = "umap.cluster.2",
                             group.by = "clusters.2.named",
                             combine = TRUE,
                             label = TRUE) +
      ggtitle("Clustering")
    ggsave("results/cluster/clusters_2_named.png", p.2.named, width = 7, height = 7)
    print(p.2.named)
    } else {
    object$clusters.2.named <- object$clusters.2
    object$celltype.exp <- paste0(object$Genotype, object$clusters.2)
    }
  return(object)
}

