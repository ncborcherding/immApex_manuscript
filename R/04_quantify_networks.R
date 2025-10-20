
step04_quantify_networks <- function(cfg) {
  
  # Define the types of networks to process
  network_types <- c("Subjects", "Runs")
  
  for (type in network_types) {
    log_message(paste("--- Quantifying", type, "level networks ---"))
    
    # Define input and output directories based on the type
    network_dir <- file.path(cfg$paths$processed_dir, "Networks", type)
    metrics_dir <- file.path(cfg$paths$processed_dir, "Metrics", type)
    
    # Create the output directory if it doesn't already exist
    if (!dir.exists(metrics_dir)) {
      log_message(paste("Creating directory:", metrics_dir))
      dir.create(metrics_dir, recursive = TRUE)
    }
    
    # Get a list of all network files to be processed
    network_files <- list.files(network_dir, 
                                pattern = "_CloneNetwork\\.rds$", 
                                full.names = TRUE)
    
    if (length(network_files) == 0) {
      log_message(paste("No network files found in", network_dir))
      next # Skip to the next type if no files are found
    }
    
    # Loop through each network file to calculate and save metrics
    for (file_path in network_files) {
      
      # Construct a clean name for the output file
      base_name <- tools::file_path_sans_ext(basename(file_path))
      output_filename <- paste0(gsub("_CloneNetwork", "", base_name), "_NetworkMetrics.rds")
      output_path <- file.path(metrics_dir, output_filename)
      
      # Skip the file if its metrics have already been calculated
      if (file.exists(output_path)) {
        log_message(paste("Skipping", basename(file_path), "-> Metrics file already exists."))
        next
      }
      
      # Read the network edgelist from the RDS file
      edgelist <- readRDS(file_path)
      
      # Ensure the edgelist is not empty before proceeding
      if (is.null(edgelist) || nrow(edgelist) == 0) {
        log_message(paste("Skipping", basename(file_path), "-> Edgelist is empty."))
        next
      }
      
      # Calculate the network metrics using the provided function
      log_message(paste("Calculating metrics for", basename(file_path)))
      network_metrics <- calculate_network_metrics(edges = edgelist, 
                                                   directed = FALSE) # Assuming undirected graphs
      
      # Save the calculated metrics to the new directory
      log_message(paste("Saving metrics to", output_filename))
      saveRDS(network_metrics, output_path)
      
      # Clean up memory before the next iteration
      rm(edgelist, network_metrics)
      gc()
    }
  }
  
  log_message("--- Network quantification complete. ---")
}
