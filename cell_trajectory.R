##### Imports
library(Seurat)
library(tidyverse)
library(dynwrap)
library(dyno)
library(dplyr)
library(patchwork)

##### Check docker installation

check_docker <- function() {
  text <- "If you haven't downloaded Docker, download it from https://www.docker.com/products/docker-desktop/ and add C:/Users to file sharing settings in the desktop app."
  add_to_log(text, log_file, type = "subtitle")
  print(text)
  dynwrap::test_docker_installation(detailed = TRUE)
}

##### Split control and mutant

split_data <- function(ctrl_mut_data) {
  ctrl <- subset(ctrl_mut_data, Genotype == "ctr")
  mut <- subset(ctrl_mut_data, Genotype == "mut")
  return(list(ctrl, mut))
}

##### Run cell trajectory

run_cell_trajectory <- function(object, dynverse_method, name) {
  vf <- object@assays$SCT@var.features
  vf_filtered <- vf[
    vf %in% rownames(object@assays$SCT@counts) &
      vf %in% rownames(object@assays$SCT@scale.data)
  ]
  object_T <- wrap_expression(
    counts = t(as.matrix(object@assays$SCT@counts[vf_filtered, ])),
    expression = t(as.matrix(object@assays$SCT@scale.data[vf_filtered, ]))
  )

  object_T <- add_grouping(
    object_T,
    object$clusters.2
  )
  
  starting_cluster <- readline(prompt = "Cluster Number to use as root for trajectory: ")
  starting_cluster <- as.integer(starting_cluster)
  starting_cell_id <- colnames(ctrl)[which(ctrl$clusters.2 == starting_cluster)[1]]
  
  object_T <- add_prior_information(
    object_T,
    starting_cell_id
  )
  
  model <- infer_trajectory(object_T, dynverse_method, verbose = T)
  
  model <- model %>% add_dimred(dimred = as.matrix(object@reductions$umap.cluster.2@cell.embeddings),
                                expression_source = object_T$expression)
  
  p <- plot_dimred(
    model, 
    expression_source = object_T$expression, 
    grouping = object_T$grouping,
    label_milestones = T
  ) + ggtitle(paste("Model:", dynverse_method))
  ggsave(paste0("results/cell_trajectory/", name, ".png"), p, width = 7, height = 7)
}