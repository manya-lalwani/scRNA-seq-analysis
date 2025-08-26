##### Imports #####


##### Logging function #####

add_to_log <- function(text, file_path, type = "none") {
  if (type == "info") {
    text <- paste0("## INFO: ", text)
  } else if (type == "subtitle") {
    text <- paste0("##### ", text)
  } else if (type == "title") {
    text <- paste0("\n####### ", text, " #######")
  }
  
  file_conn <- file(file_path, "a")
  writeLines(text, file_conn)
  close(file_conn)
}

save_ctrl_mut <- function(ctrl_mut_list, name) {
  ctrl <- ctrl_mut_list[[1]]
  mut <- ctrl_mut_list[[2]]
  
  saveRDS(ctrl, paste0("results/checkpoints/", name, "_ctrl.RDS"))
  saveRDS(mut, paste0("results/checkpoints/", name, "_mut.RDS"))
}

save_object <- function(object, name) {
  saveRDS(object, paste0("results/checkpoints/", name, ".RDS"))
}











