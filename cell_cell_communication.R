##### Imports
library(dplyr)
library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(pals)
library(patchwork)
library(ggpubr)
library(gridExtra)
library(CellChat)
library(ggalluvial)
library(ComplexHeatmap)
library(BiocNeighbors)

##### Run cellchat

run_cellchat <- function(object, name) {
  Idents(object) <- "celltype.exp"
  cellchat_obj <- createCellChat(object = object, group.by = "ident", assay = "SCT")
  
  cellchatDB <- CellChatDB.mouse 
  cellchat_obj@DB <- cellchatDB
  cellchat_obj <- subsetData(cellchat_obj) 
  
  cellchat_obj <- identifyOverExpressedGenes(cellchat_obj)
  cellchat_obj <- identifyOverExpressedInteractions(cellchat_obj)
  cellchat_obj <- projectData(cellchat_obj, PPI.mouse)
  
  cellchat_obj <- computeCommunProb(cellchat_obj, nboot = 5, raw.use = FALSE)
  cellchat_obj <- filterCommunication(cellchat_obj, min.cells = 10)
  cellchat_obj <- computeCommunProbPathway(cellchat_obj)
  cellchat_obj <- aggregateNet(cellchat_obj)
  cellchat_obj <- netAnalysis_computeCentrality(cellchat_obj, slot.name = "netP")
  
  saveRDS(cellchat_obj, paste0("results/cell_cell_communication/", name, ".RDS"))
  return(cellchat_obj)
}

visualize_cellchat <- function(cellchat_obj, name) {
  par(mar = c(0, 0, 0, 0))
  groupSize <- as.numeric(table(cellchat_obj@idents))
  num_interactions <- netVisual_circle(cellchat_obj@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
  interaction_strength <- netVisual_circle(cellchat_obj@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

  png(paste0("results/cell_cell_communication/", name, "_num_interactions.png"), width = 1000, height = 1000)
  netVisual_circle(cellchat_obj@net$count, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE, title.name = "Number of interactions")
  dev.off()
  
  png(paste0("results/cell_cell_communication/", name, "_interaction_strength.png"), width = 1000, height = 1000)
  netVisual_circle(cellchat_obj@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
  dev.off()
  
  add_to_log("Significant Pathways:", log_file, type = "subtitle")
  add_to_log(paste(cellchat_obj@netP$pathways, collapse = ", "), log_file)

  output_dir = "results/cell_cell_communication"
  for (pathway in cellchat_obj@netP$pathways) {
    signaling_file <- file.path(output_dir, paste0(name, "_signaling_", pathway, ".png"))

    png(signaling_file, width = 1000, height = 500, res = 150)
    netAnalysis_signalingRole_network(cellchat_obj, signaling = pathway, width = 8, height = 2.5, font.size = 10)
    dev.off()
  }
}






