##### Imports
library(DoubletFinder)
library(Seurat)
source("workflow/utilities.R")

log_file <- "results/log.txt"

##### Read in data

read_data <- function(control_data_path, mutant_data_path, min.cells, min.features) {
  ctrl.data <- Read10X(data.dir = control_data_path)
  mut.data <- Read10X(data.dir = mutant_data_path)
  ctrl <- CreateSeuratObject(counts = ctrl.data, min.cells = min.cells, min.features = min.features)
  mut <- CreateSeuratObject(counts = mut.data, min.cells = min.cells, min.features = min.features)
  return(list(ctrl, mut))
}

remove_dead_cells_and_doublets <- function(ctrl_mut_list, nFeature_RNA_min, nFeature_RNA_max, percent_mt_min) {
  ctrl <- ctrl_mut_list[[1]]
  mut <- ctrl_mut_list[[2]]
  
  ctrl[["percent.mt"]] <- PercentageFeatureSet(ctrl, pattern = "^mt-")
  mut[["percent.mt"]] <- PercentageFeatureSet(mut, pattern = "^mt-")
  
  png("results/quality_control/ctrl_before_qc.png", width = 800, height = 1000)
  print(VlnPlot(ctrl, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  dev.off()
  png("results/quality_control/mut_before_qc.png", width = 800, height = 1000)
  print(VlnPlot(mut, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
  dev.off()
  
  ctrl <- subset(ctrl, subset = nFeature_RNA > nFeature_RNA_min & nFeature_RNA < nFeature_RNA_max & percent.mt < percent_mt_min)
  mut <- subset(mut, subset = nFeature_RNA > nFeature_RNA_min & nFeature_RNA < nFeature_RNA_max & percent.mt < percent_mt_min)
  
  return(list(ctrl, mut))
}

doublet_finder <- function(ctrl_mut_list) {
  pdf(NULL)
  par(mar = c(0, 0, 0, 0))
  return_list <- c()
  for (object in ctrl_mut_list) {
    add_to_log(paste("Transforming..."), log_file, type = "info")
    object <- SCTransform(
      object,
      assay = 'RNA',
      new.assay.name = 'SCT',
      verbose = FALSE
    )
    
    add_to_log("Running PCA", log_file, type = "info")
    object <- RunPCA(object, verbose = FALSE)
    
    sink(log_file, append = TRUE)
    stdv <- object[["pca"]]@stdev
    sum.stdv <- sum(object[["pca"]]@stdev)
    percent.stdv <- (stdv / sum.stdv) * 100
    cumulative <- cumsum(percent.stdv)
    co1 <- which(cumulative > 90 & percent.stdv < 5)[1]
    co2 <- sort(which((percent.stdv[1:length(percent.stdv) - 1] - 
                         percent.stdv[2:length(percent.stdv)]) > 0.1), 
                decreasing = T)[1] + 1
    min.pc <- min(co1, co2)
    print(paste0("Min PC: ", min.pc))
    
    sweep.list <- paramSweep(object, PCs = 1:min.pc, sct = T)
    sweep.stats <- summarizeSweep(sweep.list)
    bcmvn <- find.pK(sweep.stats)
    bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
    optimal.pk <- bcmvn.max$pK
    optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]
    
    annotations <- object@meta.data$seurat_clusters
    homotypic.prop <- modelHomotypic(annotations) 
    nExp.poi <- round(optimal.pk * nrow(object@meta.data))
    nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))
    
    print("## INFO: Running doubletFinder...")
    object <- doubletFinder(seu = object, 
                          PCs = 1:min.pc, 
                          pK = optimal.pk,
                          nExp = nExp.poi.adj,
                          sct = TRUE)
    
    metadata <- object@meta.data
    df_colname <- names(Filter(function(col) "Singlet" %in% col, metadata))
    if (length(df_colname) != 1) {
      stop("Expected exactly one DoubletFinder classification column with 'Singlet', but found: ", length(df_colname))
    }
    colnames(metadata)[which(colnames(metadata) == df_colname)] <- "doublet_finder"
    object@meta.data <- metadata
    
    print("Discarding doublets")
    object <- subset(object, doublet_finder == "Singlet")
    return_list[[length(return_list) + 1]] <- object
    print("Finished.")
    
    sink()
  }
  print("## INFO: Saving QC objects...")
  saveRDS(return_list[[1]], "results/quality_control/qc_ctrl.RDS")
  saveRDS(return_list[[2]], "results/quality_control/qc_mut.RDS")
  print("Finished.")
  dev.off()
  
  return(return_list)
}





