#' Tune Louvain Clustering Resolution
#'
#' This function helps find an optimal resolution parameter for Louvain clustering
#' by testing a range of values on random subgraphs of the network. It measures
#' the modularity for each resolution across multiple bootstrap samples.
#'
#' @param g An igraph graph object. The full network from which to sample.
#' @param resolutions A numeric vector of resolution values to test.
#' @param sample_frac The fraction of vertices to include in each random subgraph.
#'   Defaults to 0.1 (10%).
#' @param n_boots The number of bootstrap samples to run for each resolution value.
#'   Defaults to 10.
#'
#' @return A tibble with the mean and standard deviation of modularity for each
#'   tested resolution value, sorted by the mean modularity in descending order.
#'
tune_cluster_resolution <- function(g, resolutions, sample_frac = 0.1, n_boots = 10) {

  # Ensure the graph is not empty
  if (igraph::vcount(g) == 0) {
    stop("Input graph 'g' is empty.")
  }

  # Calculate the size of the subgraph to sample
  sample_size <- floor(igraph::vcount(g) * sample_frac)
  if (sample_size < 2) {
    stop("Sample fraction is too small to create a meaningful subgraph.")
  }

  # Function to perform one bootstrap iteration for a given resolution
  run_one_boot <- function(resolution) {
    # Create a random subgraph
    sampled_nodes <- sample(igraph::V(g), sample_size)
    subgraph <- igraph::induced_subgraph(g, sampled_nodes)

    # Perform clustering and calculate modularity
    comm <- igraph::cluster_louvain(subgraph, resolution = resolution)
    modularity_score <- igraph::modularity(comm)

    return(modularity_score)
  }

  # Use purrr to iterate over resolutions and bootsraps cleanly
  tuning_results <- purrr::map_dfr(resolutions, function(res) {

    # Replicate the bootstrap process for the current resolution
    modularity_scores <- replicate(n_boots, run_one_boot(res))

    # Summarise the results for the current resolution
    tibble::tibble(
      resolution = res,
      mean_modularity = mean(modularity_scores, na.rm = TRUE),
      sd_modularity = sd(modularity_scores, na.rm = TRUE)
    )
  })

  # Return the results sorted by the best mean modularity
  tuning_results %>%
    dplyr::arrange(dplyr::desc(mean_modularity))
}
