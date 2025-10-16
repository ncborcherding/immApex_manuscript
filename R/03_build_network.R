
step03_build_network <- function(cfg, in1) {
  
  samples <- unique(in1$meta$sample_id)
  
  already_done <- stringr::str_split(list.files(file.path(cfg$paths$processed_dir, "Networks", "Subjects")), 
                                     "_", simplify = TRUE)[,1]
  if(length(already_done) > 1) {
    samples <- samples[-which(samples %in% already_done)]
  }
  
  for(ind in samples) {
    sub.meta <- in1$meta[in1$meta$sample_id == ind,]
    sub.idx <- grep(paste0(sub.meta$file_name, collapse = "|"), names(in1$rep_lis))
    sub.repertoires <- in1$rep_list[sub.idx]
    
    # Full Sample Sequence Dictionary
    log_message("Making Overall Sample TCR Dictionary...")
    rep_df <- clean_and_join(sub.meta, sub.repertoires, cfg)
    clone_summary <- make_clone_summary(rep_df)
    saveRDS(clone_summary, file.path(cfg$paths$processed_dir, "Processed", "Subjects", paste0(ind, "_CloneSummary.rds")))
    
    #Full Sample Network
    log_message("Calculating Overall Sample Networks...")
    sample.network <- immApex::buildNetwork(input.data = clone_summary, 
                                            seq_col = "aminoAcid", 
                                            v_col = "v", 
                                            filter.v = TRUE, 
                                            ids = clone_summary$aminoAcid,
                                            threshold = cfg$network$similarity_threshold)
    saveRDS(sample.network, file.path(cfg$paths$processed_dir, "Networks", "Subjects", paste0(ind, "_CloneNetwork.rds")))
    rm(sample.network)
    
    # Individual Runs
    log_message("Calculating Individual Run Networks...")
    runs <- unique(sub.meta$file_name)
    for(run in runs) {
       run.repertoire <- sub.repertoires[[grep(run, names(sub.repertoires))]]
       run.network <- immApex::buildNetwork(input.data = run.repertoire, 
                                               seq_col = "aminoAcid", 
                                               v_col = "v", 
                                               filter.v = TRUE, 
                                               ids = run.repertoire$aminoAcid,
                                               threshold = cfg$network$similarity_threshold)
       saveRDS(run.network, file.path(cfg$paths$processed_dir, "Networks", "Runs", paste0(run, "_CloneNetwork.rds")))
       
    }
  }
  rm(run.network)
  rm(clone_summary)
}