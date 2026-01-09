# ==============================================================================
# PARALLEL PROCESSING AND MEMORY MANAGEMENT UTILITIES
# ==============================================================================
#
# Provides efficient parallel processing wrappers and memory management
# for TCR network analysis pipeline
#
# ==============================================================================

suppressPackageStartupMessages({
  library(future)
  library(future.apply)
  library(parallel)
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================

#' Configure parallel processing backend
#' @param n_workers Number of workers (default: detectCores() - 1)
#' @param backend Backend type: "multisession", "multicore", or "sequential"
#' @param memory_limit Memory limit per worker in MB (default: 4000)
#' @return Invisible NULL
configure_parallel <- function(
    n_workers = NULL,
    backend = "multisession",
    memory_limit = 4000
) {

  # Determine number of workers
  if(is.null(n_workers)) {
    n_workers <- max(1, parallel::detectCores() - 1)
  }
  n_workers <- min(n_workers, parallel::detectCores())

  # Set memory limit option
  options(future.globals.maxSize = memory_limit * 1024^2)

  # Configure backend
  if(backend == "sequential" || n_workers == 1) {
    future::plan(future::sequential)
    message("Parallel processing: sequential (1 worker)")
  } else if(backend == "multicore" && .Platform$OS.type == "unix") {
    future::plan(future::multicore, workers = n_workers)
    message(sprintf("Parallel processing: multicore (%d workers)", n_workers))
  } else {
    future::plan(future::multisession, workers = n_workers)
    message(sprintf("Parallel processing: multisession (%d workers)", n_workers))
  }

  invisible(NULL)
}


#' Reset to sequential processing
reset_parallel <- function() {
  future::plan(future::sequential)
  gc()
  invisible(NULL)
}


# ==============================================================================
# PARALLEL PROCESSING WRAPPERS
# ==============================================================================

#' Parallel lapply with progress reporting
#' @param X List or vector to iterate over
#' @param FUN Function to apply
#' @param ... Additional arguments to FUN
#' @param .progress Show progress bar
#' @return List of results
parallel_lapply <- function(X, FUN, ..., .progress = TRUE) {

  if(.progress) {
    # Use progressr for progress reporting
    if(requireNamespace("progressr", quietly = TRUE)) {
      progressr::with_progress({
        p <- progressr::progressor(along = X)
        future.apply::future_lapply(X, function(x, ...) {
          result <- FUN(x, ...)
          p()
          result
        }, ..., future.seed = TRUE)
      })
    } else {
      future.apply::future_lapply(X, FUN, ..., future.seed = TRUE)
    }
  } else {
    future.apply::future_lapply(X, FUN, ..., future.seed = TRUE)
  }
}


#' Parallel map with row-binding of results
#' @param .x List or vector to iterate over
#' @param .f Function to apply (should return a dataframe/tibble)
#' @param ... Additional arguments to .f
#' @param .progress Show progress bar
#' @return Combined dataframe
parallel_map_dfr <- function(.x, .f, ..., .progress = TRUE) {

  results <- parallel_lapply(.x, .f, ..., .progress = .progress)

  # Combine results
  dplyr::bind_rows(results)
}


#' Process items in batches with parallel execution
#' @param items Vector/list of items to process
#' @param batch_size Number of items per batch
#' @param process_fn Function to apply to each item
#' @param combine_fn Function to combine batch results (default: c)
#' @param ... Additional arguments to process_fn
#' @return Combined results
batch_parallel_process <- function(
    items,
    batch_size = 50,
    process_fn,
    combine_fn = c,
    ...
) {

  n_items <- length(items)
  n_batches <- ceiling(n_items / batch_size)

  message(sprintf("Processing %d items in %d batches...", n_items, n_batches))

  all_results <- list()

  for(batch_idx in seq_len(n_batches)) {
    # Get batch indices
    start_idx <- (batch_idx - 1) * batch_size + 1
    end_idx <- min(batch_idx * batch_size, n_items)

    batch_items <- items[start_idx:end_idx]

    message(sprintf("  Batch %d/%d: items %d-%d", batch_idx, n_batches, start_idx, end_idx))

    # Process batch in parallel
    batch_results <- parallel_lapply(batch_items, process_fn, ..., .progress = FALSE)

    # Combine batch results
    all_results[[batch_idx]] <- batch_results

    # Periodic garbage collection
    if(batch_idx %% 5 == 0) {
      gc()
    }
  }

  # Combine all batches
  final_results <- do.call(combine_fn, unlist(all_results, recursive = FALSE))

  gc()
  return(final_results)
}


# ==============================================================================
# MEMORY MANAGEMENT
# ==============================================================================

#' Report current memory usage
#' @return Invisible memory info
report_memory <- function() {
  mem <- gc(verbose = FALSE)
  used_mb <- sum(mem[, 2])
  message(sprintf("Memory in use: %.1f MB", used_mb))
  invisible(mem)
}


#' Clean up memory with aggressive garbage collection
#' @param n_cycles Number of gc cycles (default: 3)
clean_memory <- function(n_cycles = 3) {
  for(i in seq_len(n_cycles)) {
    gc(verbose = FALSE, reset = TRUE)
  }
  invisible(NULL)
}


#' Process large list with memory cleanup between batches
#' @param items List of items
#' @param process_fn Processing function
#' @param batch_size Items per batch
#' @param save_fn Optional function to save intermediate results
#' @param ... Additional arguments to process_fn
#' @return Combined results or path to saved results
process_with_cleanup <- function(
    items,
    process_fn,
    batch_size = 100,
    save_fn = NULL,
    ...
) {

  n_items <- length(items)
  n_batches <- ceiling(n_items / batch_size)

  results <- list()

  for(batch_idx in seq_len(n_batches)) {
    start_idx <- (batch_idx - 1) * batch_size + 1
    end_idx <- min(batch_idx * batch_size, n_items)

    batch_items <- items[start_idx:end_idx]

    # Process batch
    batch_results <- lapply(batch_items, process_fn, ...)

    # Save intermediate if function provided
    if(!is.null(save_fn)) {
      save_fn(batch_results, batch_idx)
    } else {
      results[[batch_idx]] <- batch_results
    }

    # Clean up
    rm(batch_items, batch_results)
    clean_memory()

    message(sprintf("Completed batch %d/%d", batch_idx, n_batches))
  }

  if(is.null(save_fn)) {
    return(unlist(results, recursive = FALSE))
  } else {
    return(invisible(NULL))
  }
}


# ==============================================================================
# CHECKPOINTING
# ==============================================================================

#' Save checkpoint during long-running analysis
#' @param data Data to checkpoint
#' @param checkpoint_dir Directory for checkpoints
#' @param name Checkpoint name
#' @param metadata Optional metadata to include
save_checkpoint <- function(data, checkpoint_dir, name, metadata = NULL) {

  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

  checkpoint <- list(
    data = data,
    metadata = metadata,
    timestamp = Sys.time(),
    session_info = sessionInfo()
  )

  path <- file.path(checkpoint_dir, paste0(name, "_checkpoint.rds"))
  saveRDS(checkpoint, path)

  message(sprintf("Checkpoint saved: %s", path))
  invisible(path)
}


#' Load checkpoint
#' @param checkpoint_dir Directory with checkpoints
#' @param name Checkpoint name
#' @return Checkpoint data or NULL if not found
load_checkpoint <- function(checkpoint_dir, name) {

  path <- file.path(checkpoint_dir, paste0(name, "_checkpoint.rds"))

  if(!file.exists(path)) {
    message(sprintf("No checkpoint found: %s", name))
    return(NULL)
  }

  checkpoint <- readRDS(path)
  message(sprintf("Loaded checkpoint from %s", checkpoint$timestamp))

  return(checkpoint$data)
}


#' Check if checkpoint exists
#' @param checkpoint_dir Directory with checkpoints
#' @param name Checkpoint name
#' @return Logical
checkpoint_exists <- function(checkpoint_dir, name) {
  path <- file.path(checkpoint_dir, paste0(name, "_checkpoint.rds"))
  file.exists(path)
}


# ==============================================================================
# FILE I/O OPTIMIZATION
# ==============================================================================

#' Read multiple RDS files in parallel
#' @param file_paths Vector of file paths
#' @return List of loaded objects
parallel_read_rds <- function(file_paths) {

  parallel_lapply(file_paths, function(f) {
    if(file.exists(f)) {
      readRDS(f)
    } else {
      NULL
    }
  }, .progress = TRUE)
}


#' Write multiple objects to RDS files in parallel
#' @param objects List of objects to save
#' @param file_paths Vector of output file paths
parallel_write_rds <- function(objects, file_paths) {

  if(length(objects) != length(file_paths)) {
    stop("objects and file_paths must have same length")
  }

  parallel_lapply(seq_along(objects), function(i) {
    saveRDS(objects[[i]], file_paths[[i]])
    NULL
  }, .progress = TRUE)

  invisible(NULL)
}


# ==============================================================================
# CHUNKED DATA PROCESSING
# ==============================================================================

#' Split data into chunks for processing
#' @param data Dataframe to split
#' @param n_chunks Number of chunks
#' @param by_column Optional column to group by (ensures same groups stay together)
#' @return List of dataframe chunks
split_into_chunks <- function(data, n_chunks, by_column = NULL) {

  if(!is.null(by_column) && by_column %in% colnames(data)) {
    # Split by grouping column
    groups <- unique(data[[by_column]])
    group_assignments <- rep(seq_len(n_chunks), length.out = length(groups))

    chunks <- lapply(seq_len(n_chunks), function(i) {
      chunk_groups <- groups[group_assignments == i]
      data[data[[by_column]] %in% chunk_groups, ]
    })
  } else {
    # Simple row-based splitting
    chunk_size <- ceiling(nrow(data) / n_chunks)
    chunks <- lapply(seq_len(n_chunks), function(i) {
      start_row <- (i - 1) * chunk_size + 1
      end_row <- min(i * chunk_size, nrow(data))
      data[start_row:end_row, ]
    })
  }

  return(chunks)
}


#' Process dataframe chunks in parallel and combine
#' @param data Dataframe to process
#' @param process_fn Function to apply to each chunk
#' @param n_chunks Number of chunks
#' @param by_column Column to group by when splitting
#' @param ... Additional arguments to process_fn
#' @return Combined processed dataframe
parallel_process_chunks <- function(
    data,
    process_fn,
    n_chunks = NULL,
    by_column = NULL,
    ...
) {

  if(is.null(n_chunks)) {
    n_chunks <- max(1, future::nbrOfWorkers())
  }

  chunks <- split_into_chunks(data, n_chunks, by_column)

  message(sprintf("Processing %d rows in %d chunks...", nrow(data), length(chunks)))

  processed_chunks <- parallel_lapply(chunks, process_fn, ...)

  # Combine results
  dplyr::bind_rows(processed_chunks)
}
