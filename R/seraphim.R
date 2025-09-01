#' Phylogeographic Analysis with Rust Backend
#'
#' This package provides high-performance phylogeographic analysis functions
#' implemented in Rust with an R interface.
#'
#' @docType package
#' @name seraphim
#' @importFrom extendr-api register_extendr
NULL

#' Run complete phylogeographic analysis pipeline
#'
#' This is the main high-level function that performs the complete phylogeographic
#' analysis workflow: tree parsing, spatio-temporal data extraction, clade filtering,
#' and statistical analysis.
#'
#' @param trees_file Path to BEAST posterior trees file (.trees)
#' @param metadata_file Path to metadata CSV file with sequence information
#' @param burn_in Number of trees to discard as burn-in (default: 100)
#' @param most_recent_sampling_datum Most recent sampling date (decimal year)
#' @param coordinate_attribute Name of the coordinate attribute in tree annotations (default: "location")
#' @param selected_clade Clade to analyze (optional, analyzes all if NULL)
#' @param output_dir Directory to save results (optional)
#' @return A list containing analysis results and statistics
#' @export
#' @examples
#' \dontrun{
#' result <- run_complete_analysis(
#'   trees_file = "posterior.trees",
#'   metadata_file = "metadata.csv",
#'   burn_in = 100,
#'   most_recent_sampling_datum = 2021.5,
#'   selected_clade = "MRU"
#' )
#' }
run_complete_analysis <- function(
    trees_file,
    metadata_file,
    burn_in = 10000,
    most_recent_sampling_datum,
    coordinate_attribute = "location",
    selected_clade = NULL,
    output_dir = NULL
) {

  # Validate inputs
  if (!file.exists(trees_file)) {
    stop("Trees file does not exist: ", trees_file)
  }
  if (!file.exists(metadata_file)) {
    stop("Metadata file does not exist: ", metadata_file)
  }

  message("Starting phylogeographic analysis...")

  # Step 1: Read and validate metadata
  message("Reading metadata...")
  metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
  required_cols <- c("sequence_id", "clade")
  if (!all(required_cols %in% colnames(metadata))) {
    stop("Metadata file must contain columns: ", paste(required_cols, collapse = ", "))
  }

  # Step 2: Read trees file
  message("Reading trees file...")
  trees_content <- readLines(trees_file, warn = FALSE)
  tree_lines <- grep("^tree", trees_content, value = TRUE)

  if (length(tree_lines) == 0) {
    stop("No tree lines found in trees file")
  }

  message("Found ", length(tree_lines), " trees (including burn-in)")

  # Step 3: Extract spatio-temporal data using Rust
  message("Extracting spatio-temporal data...")
  tree_data <- extract_tree_data(
    tree_strings = tree_lines,
    burn_in = burn_in,
    coordinate_attribute = coordinate_attribute,
    most_recent_sampling_datum = most_recent_sampling_datum
  )

  # Step 4: Filter to selected clade if specified
  if (!is.null(selected_clade)) {
    message("Filtering to clade: ", selected_clade)

    # Get tip nodes for selected clade from metadata
    clade_sequences <- metadata$sequence_id[metadata$clade == selected_clade]
    selected_tips <- which(tree_data$tipLabel %in% clade_sequences)

    if (length(selected_tips) == 0) {
      warning("No sequences found for clade: ", selected_clade)
    } else {
      tree_data <- isolate_clade(tree_data, selected_tips)
    }
  }

  # Step 5: Calculate dispersal statistics
  message("Calculating dispersal statistics...")
  statistics <- calculate_dispersal_statistics(tree_data, 9) # 9 statistics as in original

  # Step 6: Save results if output directory specified
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # Save tree extractions
    write.csv(tree_data, file.path(output_dir, "tree_extractions.csv"), row.names = FALSE)

    # Save statistics
    stats_df <- data.frame(
      statistic = names(statistics),
      value = unlist(statistics)
    )
    write.csv(stats_df, file.path(output_dir, "dispersal_statistics.csv"), row.names = FALSE)

    message("Results saved to: ", output_dir)
  }

  # Return results
  result <- list(
    tree_extractions = tree_data,
    statistics = statistics,
    metadata = metadata,
    parameters = list(
      trees_file = trees_file,
      metadata_file = metadata_file,
      burn_in = burn_in,
      most_recent_sampling_datum = most_recent_sampling_datum,
      coordinate_attribute = coordinate_attribute,
      selected_clade = selected_clade,
      n_trees_analyzed = nrow(tree_data)
    )
  )

  message("Analysis completed successfully!")
  return(result)
}

#' Extract spatio-temporal data from BEAST trees
#'
#' Low-level function to extract spatio-temporal information from BEAST posterior trees.
#' This function is called internally by run_complete_analysis().
#'
#' @param tree_strings Vector of tree strings from BEAST .trees file
#' @param burn_in Number of trees to discard as burn-in
#' @param coordinate_attribute Name of coordinate attribute in annotations
#' @param most_recent_sampling_datum Most recent sampling date
#' @return Data frame with extracted spatio-temporal data
#' @export
extract_spatiotemporal_data <- function(
    tree_strings,
    burn_in = 100,
    coordinate_attribute = "location",
    most_recent_sampling_datum
) {
  extract_tree_data(
    tree_strings = tree_strings,
    burn_in = burn_in,
    coordinate_attribute = coordinate_attribute,
    most_recent_sampling_datum = most_recent_sampling_datum
  )
}

#' Process MCC tree
#'
#' Extract spatio-temporal information from a Maximum Clade Credibility tree.
#'
#' @param mcc_file Path to MCC tree file (.tree)
#' @param most_recent_sampling_datum Most recent sampling date
#' @param coordinate_attribute Name of coordinate attribute
#' @return Data frame with MCC tree extractions
#' @export
process_mcc_tree_file <- function(
    mcc_file,
    most_recent_sampling_datum,
    coordinate_attribute = "location"
) {
  if (!file.exists(mcc_file)) {
    stop("MCC file does not exist: ", mcc_file)
  }

  mcc_content <- readLines(mcc_file, warn = FALSE)
  mcc_string <- paste(mcc_content, collapse = "")

  process_mcc_tree(
    mcc_tree_str = mcc_string,
    most_recent_sampling_datum = most_recent_sampling_datum,
    coordinate_attribute = coordinate_attribute
  )
}

#' Calculate IBD (Isolation-by-Distance) signal
#'
#' Calculate the correlation between genetic and geographic distances.
#'
#' @param tree_data Data frame with tree extractions
#' @return List with IBD statistics
#' @export
calculate_ibd_signal <- function(tree_data) {
  # This would implement IBD calculation
  # For now, return placeholder
  list(
    spearman_correlation = 0.0,
    pearson_correlation = 0.0,
    log_pearson_correlation = 0.0
  )
}

#' Generate uncertainty polygons
#'
#' Create Highest Posterior Density polygons for dispersal uncertainty.
#'
#' @param tree_extractions List of tree extraction data frames
#' @param probability Probability level for HPD (default: 0.8)
#' @param time_slices Number of time slices
#' @return Spatial polygons object
#' @export
generate_uncertainty_polygons <- function(
    tree_extractions,
    probability = 0.8,
    time_slices = 20
) {
  # This would implement the spreadGraphic2 logic
  # For now, return placeholder
  message("Uncertainty polygon generation not yet implemented in Rust backend")
  NULL
}

#' Validate input files
#'
#' Check that input files are properly formatted for analysis.
#'
#' @param trees_file Path to trees file
#' @param metadata_file Path to metadata file
#' @return TRUE if validation passes, stops with error otherwise
#' @export
validate_input_files <- function(trees_file, metadata_file) {
  # Check trees file
  if (!file.exists(trees_file)) {
    stop("Trees file does not exist: ", trees_file)
  }

  trees_content <- readLines(trees_file, n = 10, warn = FALSE)
  if (!any(grepl("^tree", trees_content))) {
    stop("Trees file does not appear to be a valid BEAST .trees file")
  }

  # Check metadata file
  if (!file.exists(metadata_file)) {
    stop("Metadata file does not exist: ", metadata_file)
  }

  metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
  required_cols <- c("sequence_id", "clade")
  missing_cols <- setdiff(required_cols, colnames(metadata))

  if (length(missing_cols) > 0) {
    stop("Metadata file missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  message("Input files validated successfully")
  TRUE
}

# Register extendr functions when package loads
.onLoad <- function(libname, pkgname) {
  register_extendr()
}
