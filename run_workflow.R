##### User Settings #####
## path
working_dir <- "C:/Users/mlalw/OneDrive/Desktop/UCLA_BIG/workflow_trial"
control_data_path <- "C:/Users/mlalw/OneDrive/Desktop/UCLA_BIG/reference_data/LAMINS-CTRL"
mutant_data_path <- "C:/Users/mlalw/OneDrive/Desktop/UCLA_BIG/reference_data/LAMINS-MUT"
## QC
min.cells <- 3
min.features <- 1000
nFeature_RNA_min <- 200
nFeature_RNA_max <- 8000
percent_mt_min <- 10
sex.markers <- c("Uty", "Ddx3y", "Kdm5d", "Eif2s3y")
## Clustering (CCA, Harmony, RPCA)
method <- "RPCA"
## GSEA (see msigdbr for options, subcollection can be NULL)
collection <- "M3"
subcollection <- NULL
## Cell trajectory (see dynverse for options)
dynverse_method <- "slingshot"

##### Internal Settings #####
setwd(working_dir)
options(future.globals.maxSize = 11000 * 1024^2)

##### Imports #####
source(file.path("workflow", "utilities.R"))
source(file.path("workflow", "quality_control.R"))
source(file.path("workflow", "cluster.R"))
source(file.path("workflow", "de_and_gsea.R"))
source(file.path("workflow", "cell_trajectory.R"))
source(file.path("workflow", "cell_cell_communication.R"))

##### Make results directory and log #####
dir.create("results")
file.create("results/log.txt")
log_file <- "results/log.txt"

log_con <- file(log_file, open = "wt")
sink(log_con)                 
sink(log_con, type = "message")   
on.exit({
  sink(type = "message")
  sink()
  close(log_con)
})

add_to_log("Settings", log_file, type = "title")
add_to_log(c(paste("Working dir:", working_dir), paste("Control data:", control_data_path), paste("Mutant data:", mutant_data_path)), log_file, type = "info")

##### Conduct Quality Control #####
add_to_log("Quality Control", log_file, type = "title")
dir.create("results/quality_control")

add_to_log(c(paste("Min cells:", min.cells), paste("Min features", min.features), paste("nFeature_RNA:", nFeature_RNA_min, "-", nFeature_RNA_max), paste("Percent MT min:", percent_mt_min)), log_file, type = "info")

add_to_log("Read in Data...", log_file, type = "subtitle")
ctrl_mut_list <- read_data(control_data_path, mutant_data_path, min.cells, min.features)
add_to_log("Finished.", log_file)

add_to_log("Remove Dead Cells and Doublets...", log_file, type = "subtitle")
ctrl_mut_list <- remove_dead_cells_and_doublets(ctrl_mut_list, nFeature_RNA_min, nFeature_RNA_max, percent_mt_min)
add_to_log("Finished.", log_file)

# very slow (not a bug but turning off for testing)
# add_to_log("Remove Doublets using Doublet Finder...", log_file, type = "subtitle")
# ctrl_mut_list <- doublet_finder(ctrl_mut_list)
# add_to_log("Finished.", log_file)

add_to_log("Saving", log_file, type = "subtitle")
dir.create("results/checkpoints")
save_ctrl_mut(ctrl_mut_list, "qc")

##### Cluster and Annotate #####
add_to_log("Cluster and Annotate", log_file, type = "title")
dir.create("results/cluster")

add_to_log("Merging ctrl and mut", log_file, type = "info")
full <- merge_ctrl_mut(ctrl_mut_list)

add_to_log("Running PCA", log_file, type = "subtitle")
full <- run_dimensionality_reduction(full)
num_pcs <- decide_num_pcs(full)

add_to_log("Clustering...", log_file, type = "subtitle")
full <- cluster(full, method, num_pcs)

add_to_log("Subsetting clusters...", log_file, type = "info")
subset <- subset_clusters(full, method)

add_to_log("Cleaning and reclustering...", log_file, type = "subtitle")
subset <- recluster(subset, method, num_pcs, sex.markers)

add_to_log("Adding cell type annotations and saving checkpoint...", log_file, type = "info")
ctrl_mut_data <- add_cell_type_annotations(subset, method)
save_object(ctrl_mut_data, "annotated")

##### Differential Expression and GSEA #####
add_to_log("Getting Differentially Expressed Genes", log_file, type = "title")
dir.create("results/de_and_gsea")
get_de_summary(ctrl_mut_data, method)
get_de_detailed(ctrl_mut_data, method)

add_to_log("Performing GSEA with DEGs", log_file, type = "title")
fgsea_sets <- get_gsea_data(collection = collection, subcollection = subcollection)
run_gsea(ctrl_mut_data, method, collection, subcollection)

##### Cell Trajectory Analysis #####
add_to_log("Cell trajectory analysis", log_file, type = "title")
dir.create("results/cell_trajectory")
check_docker()
ctrl_mut_list <- split_data(ctrl_mut_data)
ctrl <- ctrl_mut_list[[1]]
mut <- ctrl_mut_list[[2]]
run_cell_trajectory(ctrl, dynverse_method, "ctrl")
run_cell_trajectory(mut, dynverse_method, "mut")

##### Cell-cell Communication Analysis #####
add_to_log("Cell-cell communication analysis", log_file, type = "title")
dir.create("results/cell_cell_communication")
ctrl_cellchat <- run_cellchat(ctrl, "ctrl")
mut_cellchat <- run_cellchat(mut, "mut")

visualize_cellchat(ctrl_cellchat, "ctrl")
visualize_cellchat(mut_cellchat, "mut")







