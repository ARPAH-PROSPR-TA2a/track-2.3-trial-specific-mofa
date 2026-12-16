# MOFA integrative factor interpretation pipeline
#
# Purpose:
#   Given a MOFA/MOFA2 results object or an exported feature-weights file,
#   extract per-factor feature loadings from
#   each available omics view, run view-specific enrichment analyses, and render
#   a factor-by-factor PDF report with top features, enriched terms, and a
#   cautious biological interpretation.
#
# Configuration:
#   User-configurable run settings are specified in the companion parameter file
#   mofa_factors_interpretation_parameters.R, which must be located in the same
#   directory as this script. To keep things simple, the settings specified in the
#	parameters file are only a subset of the full set of arguments accepted by method 
#	run_mofa_integrative_interpretation.
#
# Execution:
#   After editing mofa_factors_interpretation_parameters.R, run this script either
#   from an R session with chdir = TRUE and local = TRUE:
#
#     source("path_to_mofa_code/mofa_factor_interpretation.R",
#            chdir = TRUE, local = TRUE)
#
#   or from a command prompt with Rscript.exe by sourcing the script with the
#   same working-directory behavior:
#
#     Rscript.exe -e "source('path_to_mofa_code/mofa_factor_interpretation.R',
#                       local = TRUE, chdir = TRUE)"
#
#   In both cases, chdir = TRUE temporarily sets the working directory to the
#   directory containing this script, allowing the companion parameter file to
#   be sourced by name.
#
# Supported MOFA view names:
#   proteomics     features are UniProt IDs
#   methylation    features are Illumina CpG IDs
#   metabolomics   features are Metabolon metabolite names/descriptions
#   expression     features are Entrez IDs or gene symbols
#
# Core design:
#   1. Extract MOFA weights/loadings.
#   2. Select high-loading features for outputs and for metabolomics ORA.
#   3. Run view-appropriate enrichment:
#        - proteomics: UniProt -> Entrez -> signed ranked GO fgsea per factor/view/ontology
#        - expression: Entrez or symbol -> Entrez -> signed ranked GO fgsea
#          per factor/view/ontology
#        - methylation: CpG -> Entrez mapping via missMethyl, followed by signed
#          ranked GO fgsea per factor/view/ontology
#        - metabolomics: positive/negative Metabolon SUPER_PATHWAY / SUB_PATHWAY /
#          classification ORA
#   4. Render a report.
#
# Notes:
#   - The script is intentionally conservative. It produces plausible biological
#     summaries, but it does not claim causality.
#   - You should review the generated interpretations manually.
#   - For methylation, the current analysis-function default array type is "EPIC".
#   - The default base_pdf report engine does not require Pandoc or LaTeX.
#   - Enrichment tasks can be parallelized with n_cores > 1.
#   - The optional rmarkdown_pdf report engine requires Pandoc plus a LaTeX
#     installation. The lightweight TinyTeX distribution is usually the easiest
#     option from R:
#       install.packages("tinytex")
#       tinytex::install_tinytex()

suppressPackageStartupMessages({
			library(dplyr)
			library(tidyr)
			library(purrr)
			library(stringr)
			library(readr)
			library(tibble)
			library(rlang)
		})

# -----------------------------------------------------------------------------
# Optional package helpers
# -----------------------------------------------------------------------------

#' Require an R package namespace for a specific analysis step.
#'
#' This helper checks whether a package is installed and stops with a clear
#' message if the package is missing. It is used to make optional dependencies
#' fail only when the corresponding analysis step is requested.
#'
#' @param pkg Character string naming the package namespace to check.
#' @param purpose Optional character string describing why the package is needed.
#'
#' @return Invisibly returns `TRUE` when the package is available; otherwise stops.
require_namespace <- function(pkg, purpose = NULL) {
	# Check optional dependencies at the point where they are needed.
	if (!requireNamespace(pkg, quietly = TRUE)) {
		msg <- paste0("Package '", pkg, "' is required")
		if (!is.null(purpose)) msg <- paste0(msg, " for ", purpose)
		msg <- paste0(msg, ". Please install it before running this step.")
		stop(msg, call. = FALSE)
	}
	invisible(TRUE)
}

#' Test whether an R package namespace is available.
#'
#' This lightweight helper is used for optional analysis branches where a missing
#' package should skip the branch rather than stop the full pipeline.
#'
#' @param pkg Character string naming the package namespace to check.
#'
#' @return Logical value indicating whether the package can be loaded.
is_pkg_available <- function(pkg) {
	# Return a simple TRUE/FALSE value without stopping the pipeline.
	requireNamespace(pkg, quietly = TRUE)
}

#' Normalize a requested CPU count.
#'
#' Converts a user-supplied CPU count to a valid positive integer and caps it at
#' the number of detected logical CPUs when that information is available.
#'
#' @param n_cores Requested number of worker processes.
#'
#' @return Integer number of cores to use.
normalize_n_cores <- function(n_cores = 1L) {
	# Convert invalid or missing requests to a conservative single-core default.
	if (length(n_cores) == 0 || is.na(n_cores)) return(1L)
	n_cores <- max(1L, as.integer(n_cores[1]))
	
	# Cap the request at the number of available logical CPUs when detectable.
	detected <- parallel::detectCores(logical = TRUE)
	if (!is.na(detected)) n_cores <- min(n_cores, detected)
	
	n_cores
}

#' Apply a function in parallel and row-bind tibble results.
#'
#' This helper centralizes task-level parallelization for enrichment jobs. It
#' uses `future.apply` with a multisession backend when available, falls back to
#' `parallel::mclapply()` on Unix-like systems, and otherwise runs serially.
#'
#' @param x Vector or list of task identifiers.
#' @param .f Function applied to each element of `x`.
#' @param n_cores Number of worker processes to use. Use `1` for serial execution.
#'
#' @return A tibble created by row-binding the per-task results.
parallel_map_dfr <- function(x, .f, n_cores = 1L) {
	# Normalize the CPU request so downstream backends receive a valid value.
	n_cores <- normalize_n_cores(n_cores)
	
	# Preserve original serial behavior unless parallel execution is requested.
	if (n_cores <= 1L || length(x) <= 1L) {
		return(purrr::map_dfr(x, .f))
	}
	
	# Prefer future.apply for cross-platform parallel workers when installed.
	if (is_pkg_available("future.apply") && is_pkg_available("future")) {
		old_plan <- future::plan()
		on.exit(future::plan(old_plan), add = TRUE)
		
		# multisession works on Windows, macOS, and Linux.
		future::plan(future::multisession, workers = n_cores)
		
		out <- future.apply::future_lapply(
			x,
			.f,
			future.seed = TRUE,
			future.packages = c("dplyr", "tidyr", "purrr", "stringr", "readr", "tibble", "rlang")
		)
		return(dplyr::bind_rows(out))
	}
	
	# On Unix-like systems, forking is available without extra packages.
	if (.Platform$OS.type != "windows") {
		out <- parallel::mclapply(x, .f, mc.cores = n_cores)
		return(dplyr::bind_rows(out))
	}
	
	# Windows without future.apply cannot fork, so fall back gracefully.
	warning(
		"Parallel execution on Windows requires the 'future.apply' and 'future' packages. ",
		"Falling back to serial execution.",
		call. = FALSE
	)
	purrr::map_dfr(x, .f)
}

# -----------------------------------------------------------------------------
# Input validation
# -----------------------------------------------------------------------------

#' Validate and filter MOFA view names.
#'
#' Compares the available MOFA view names with the set supported by this script
#' and returns only the supported views. Unsupported views are ignored with a warning.
#'
#' @param views Character vector of view names extracted from, or supplied for, a MOFA object.
#'
#' @return Character vector containing supported view names.
validate_views <- function(views) {
	# Define the set of omics views handled by the downstream pipeline.
	supported <- c("proteomics", "methylation", "metabolomics", "expression")
	unsupported <- setdiff(unique(views), supported)
	if (length(unsupported) > 0) {
		warning(
				"Unsupported MOFA view(s) found and ignored: ",
				paste(unsupported, collapse = ", "),
				call. = FALSE
		)
	}
	intersect(unique(views), supported)
}

#' Validate requested Gene Ontology namespaces.
#'
#' Normalizes one or more requested GO ontology codes and verifies that every
#' value is one of Biological Process (`"BP"`), Molecular Function (`"MF"`),
#' or Cellular Component (`"CC"`). Duplicate ontology codes are removed while
#' preserving their first-occurrence order.
#'
#' @param go_ontology Character vector containing one or more of `"BP"`, `"MF"`,
#'   and `"CC"`.
#'
#' @return Character vector of unique, validated GO ontology codes.
validate_go_ontologies <- function(go_ontology) {
	# Normalize case and surrounding whitespace so values such as "bp" are accepted.
	go_ontology <- unique(toupper(trimws(as.character(go_ontology))))
	go_ontology <- go_ontology[!is.na(go_ontology) & nzchar(go_ontology)]

	if (length(go_ontology) == 0) {
		stop("At least one GO ontology must be specified.", call. = FALSE)
	}

	supported <- c("BP", "MF", "CC")
	unsupported <- setdiff(go_ontology, supported)
	if (length(unsupported) > 0) {
		stop(
				"Unsupported GO ontology value(s): ",
				paste(unsupported, collapse = ", "),
				". Supported values are BP, MF, and CC.",
				call. = FALSE
		)
	}

	go_ontology
}

# -----------------------------------------------------------------------------
# MOFA loading extraction
# -----------------------------------------------------------------------------

#' Extract feature loadings from a fitted MOFA object.
#'
# Read an exported weights file into a named list of feature-by-factor matrices.
# The Excel export has one worksheet per view and feature IDs in the first column.
read_feature_weights <- function(path) {
	ext <- tolower(tools::file_ext(path))
	if (ext == "rds") {
		weights <- readRDS(path)
	} else if (ext == "xlsx") {
		require_namespace("xlsx", "reading feature weights")
		wb <- xlsx::loadWorkbook(path)
		sheets <- names(xlsx::getSheets(wb))
		if (length(sheets) == 0L) stop("The weights workbook contains no worksheets.", call. = FALSE)
		weights <- setNames(lapply(sheets, function(view) {
			d <- xlsx::read.xlsx(path, sheetName = view, header = TRUE,
					check.names = FALSE, stringsAsFactors = FALSE)
			if (ncol(d) < 2L || nrow(d) == 0L) {
				stop("Worksheet '", view, "' must contain feature IDs and factor weights.", call. = FALSE)
			}
			ids <- as.character(d[[1L]])
			d <- d[-1L]
			# A matrix preserves names even when there is a single factor.
			m <- as.matrix(d)
			rownames(m) <- ids
			m
		}), sheets)
	} else {
		stop("Feature weights must be an .rds or .xlsx file.", call. = FALSE)
	}
	if (!is.list(weights) || is.data.frame(weights) || length(weights) == 0L ||
			is.null(names(weights)) || anyNA(names(weights)) ||
			any(!nzchar(names(weights))) || anyDuplicated(names(weights))) {
		stop("Feature weights must be a non-empty list with unique, non-empty view names.", call. = FALSE)
	}
	for (view in names(weights)) {
		m <- weights[[view]]
		if (!(is.matrix(m) || is.data.frame(m)) || nrow(m) == 0L || ncol(m) == 0L) {
			stop("View '", view, "' must contain a non-empty feature-by-factor matrix.", call. = FALSE)
		}
		ids <- rownames(m)
		factor_names <- colnames(m)
		if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
			stop("View '", view, "' has missing or duplicate feature IDs.", call. = FALSE)
		}
		if (is.null(factor_names) || anyNA(factor_names) ||
				any(!nzchar(trimws(factor_names))) || anyDuplicated(factor_names)) {
			stop("View '", view, "' has missing or duplicate factor names.", call. = FALSE)
		}
		m <- as.matrix(m)
		if (!(is.numeric(m) || is.character(m))) {
			stop("View '", view, "' contains unsupported weight values.", call. = FALSE)
		}
		values <- suppressWarnings(as.numeric(m))
		if (any(is.na(values) & !is.na(m) & nzchar(trimws(as.character(m)))) ||
				any(is.infinite(values))) {
			stop("View '", view, "' contains non-numeric or infinite weights.", call. = FALSE)
		}
		weights[[view]] <- matrix(values, nrow = nrow(m), ncol = ncol(m),
				dimnames = dimnames(m))
	}
	structure(weights, class = c("MofaFeatureWeights", "list"))
}

#' Extract feature loadings from a MOFA object or exported weights.
#'
#' @param mofa_obj A fitted MOFA object or weights from `read_feature_weights()`.
#' @param views Character vector of view names to extract.
#' @param factors Factor names or indices; use `"all"` for all factors.
#' @return Tibble with columns `view`, `factor`, `feature`, and `value`.
extract_mofa_loadings <- function(mofa_obj,
		views = c("proteomics", "methylation", "metabolomics", "expression"),
		factors = "all") {
	if (inherits(mofa_obj, "MofaFeatureWeights")) {
		missing_views <- setdiff(views, names(mofa_obj))
		if (length(missing_views)) stop("Requested view(s) not found: ",
				paste(missing_views, collapse = ", "), call. = FALSE)
		views <- validate_views(views)
		if (!length(views)) stop("No supported views were selected.", call. = FALSE)
		available_factors <- unique(unlist(lapply(mofa_obj[views], colnames), use.names = FALSE))
		if (length(factors) == 1L && identical(factors, "all")) {
			selected_factors <- available_factors
		} else if (is.numeric(factors)) {
			if (anyNA(factors) || any(!is.finite(factors)) ||
					any(factors != floor(factors)) || any(factors < 1L | factors > length(available_factors))) {
				stop("Factor indices must identify available factors.", call. = FALSE)
			}
			selected_factors <- available_factors[factors]
		} else {
			selected_factors <- as.character(factors)
			missing_factors <- setdiff(selected_factors, available_factors)
			if (length(missing_factors)) stop("Requested factor(s) not found: ",
					paste(missing_factors, collapse = ", "), call. = FALSE)
		}
		if (!length(selected_factors)) stop("No factors were selected.", call. = FALSE)
		return(purrr::map_dfr(views, function(view) {
			m <- mofa_obj[[view]]
			present <- intersect(selected_factors, colnames(m))
			purrr::map_dfr(present, function(factor_name) {
				# Extract before constructing the tibble: its factor column is
				# recycled to one value per feature during tibble evaluation.
				weights <- as.numeric(m[, factor_name, drop = TRUE])
				tibble(view = view, factor = factor_name, feature = rownames(m), value = weights)
			})
		}) %>% filter(!is.na(value)))
	}
	# Loadings are the core inputs used by all downstream feature selection steps.
	require_namespace("MOFA2", "extracting MOFA feature loadings")
	
	# MOFA2::get_weights generally supports as.data.frame = TRUE.
	w <- MOFA2::get_weights(
			object = mofa_obj,
			views = views,
			factors = factors,
			as.data.frame = TRUE
	)
	
	w <- as_tibble(w)
	
	# Make this robust to small naming differences across MOFA2 versions.
	nm <- names(w)
	if (!"view" %in% nm && "View" %in% nm) w <- rename(w, view = View)
	if (!"factor" %in% nm && "Factor" %in% nm) w <- rename(w, factor = Factor)
	if (!"feature" %in% nm && "Feature" %in% nm) w <- rename(w, feature = Feature)
	if (!"value" %in% nm && "weight" %in% nm) w <- rename(w, value = weight)
	if (!"value" %in% nm && "Weight" %in% nm) w <- rename(w, value = Weight)
	
	needed <- c("view", "factor", "feature", "value")
	missing_cols <- setdiff(needed, names(w))
	if (length(missing_cols) > 0) {
		stop(
				"Could not find required loading columns: ",
				paste(missing_cols, collapse = ", "),
				". Inspect MOFA2::get_weights(..., as.data.frame = TRUE) output.",
				call. = FALSE
		)
	}
	
	valid_views <- validate_views(w$view)
	
	w %>%
			filter(view %in% valid_views) %>%
			mutate(
					view = as.character(view),
					factor = as.character(factor),
					feature = as.character(feature),
					value = as.numeric(value)
			) %>%
			filter(!is.na(value))
}

# -----------------------------------------------------------------------------
# Feature selection from factor loadings
# -----------------------------------------------------------------------------

#' Select high-loading features for each factor, view, and direction.
#'
#' Identifies the positive and negative features most strongly associated with
#' each MOFA factor. The selection can be based on top absolute loading rank,
#' loading z-score, or absolute-loading quantile.
#'
#' @param loadings Tibble produced by `extract_mofa_loadings()`.
#' @param selection_mode Selection rule: `"top_n"`, `"zscore"`, or `"quantile"`.
#' @param top_n Number of features selected per direction when using `"top_n"`.
#' @param z_cutoff Absolute z-score threshold when using `"zscore"`.
#' @param quantile_cutoff Absolute-loading quantile when using `"quantile"`.
#' @param min_features Minimum number of features required to retain a group.
#'
#' @return Tibble of selected feature loadings.
select_factor_features <- function(loadings,
		selection_mode = c("top_n", "zscore", "quantile"),
		top_n = 100,
		z_cutoff = 2.5,
		quantile_cutoff = 0.95,
		min_features = 5) {
	# Select features separately for positive and negative loading directions.
	selection_mode <- match.arg(selection_mode)
	
	loadings <- loadings %>%
			group_by(view, factor) %>%
			mutate(
					abs_value = abs(value),
					z_value = ifelse(sd(value, na.rm = TRUE) > 0,
							(value - mean(value, na.rm = TRUE)) / sd(value, na.rm = TRUE),
							NA_real_),
					direction = case_when(
							value > 0 ~ "positive",
							value < 0 ~ "negative",
							TRUE ~ "zero"
					)
			) %>%
			ungroup() %>%
			filter(direction %in% c("positive", "negative"))
	
	if (selection_mode == "top_n") {
		selected <- loadings %>%
				group_by(view, factor, direction) %>%
				arrange(desc(abs(value)), .by_group = TRUE) %>%
				slice_head(n = top_n) %>%
				ungroup()
	} else if (selection_mode == "zscore") {
		selected <- loadings %>%
				filter(abs(z_value) >= z_cutoff)
	} else {
		selected <- loadings %>%
				group_by(view, factor) %>%
				mutate(abs_threshold = stats::quantile(abs_value, probs = quantile_cutoff, na.rm = TRUE)) %>%
				ungroup() %>%
				filter(abs_value >= abs_threshold)
	}
	
	selected %>%
			group_by(view, factor, direction) %>%
			filter(n() >= min_features) %>%
			ungroup()
}

# -----------------------------------------------------------------------------
# Identifier mapping
# -----------------------------------------------------------------------------

#' Map UniProt protein identifiers to Entrez gene identifiers.
#'
#' Uses a Bioconductor organism annotation package through `AnnotationDbi` to
#' convert UniProt IDs from the proteomics view into Entrez IDs suitable for
#' gene-set enrichment.
#'
#' @param uniprot_ids Character vector of UniProt identifiers.
#' @param OrgDb Character string naming the organism annotation package.
#'
#' @return Tibble with `feature`, `ENTREZID`, and `SYMBOL`.
map_uniprot_to_entrez <- function(uniprot_ids,
		OrgDb = "org.Hs.eg.db") {
	# Convert proteomics identifiers into a gene namespace used by enrichment tools.
	require_namespace("AnnotationDbi", "UniProt-to-gene mapping")
	require_namespace(OrgDb, "organism annotation mapping")
	
	db <- getExportedValue(OrgDb, OrgDb)
	
	ids <- unique(na.omit(as.character(uniprot_ids)))
	if (length(ids) == 0) return(tibble(feature = character(), ENTREZID = character(), SYMBOL = character()))
	
	# AnnotationDbi rejects a query when none of the supplied keys are known.
	# Check against the installed database rather than guessing by ID format.
	known_ids <- AnnotationDbi::keys(db, keytype = "UNIPROT")
	valid_ids <- intersect(ids, known_ids)
	if (!length(valid_ids)) {
		warning("Proteomics enrichment will be skipped: none of the ", length(ids),
				" feature identifiers are recognized as UNIPROT keys by ", OrgDb,
				". Examples: ", paste(head(ids, 5L), collapse = ", "),
				". Other eligible views will still be analyzed. Map assay identifiers ",
				"(e.g. SOMAmer IDs) to UniProt accessions before fitting the model.",
				call. = FALSE)
		return(tibble(feature = character(), ENTREZID = character(), SYMBOL = character()))
	}
	if (length(valid_ids) < length(ids)) {
		warning("Proteomics view: ", length(valid_ids), " of ", length(ids),
				" feature identifiers were recognized as UNIPROT keys by ", OrgDb,
				"; unrecognized examples: ", paste(head(setdiff(ids, valid_ids), 5L), collapse = ", "),
				call. = FALSE)
	}
	suppressMessages({
				mapped <- AnnotationDbi::select(
						db,
						keys = valid_ids,
						keytype = "UNIPROT",
						columns = c("ENTREZID", "SYMBOL")
				)
			})
	
	mapped %>%
			as_tibble() %>%
			rename(feature = UNIPROT) %>%
			distinct(feature, ENTREZID, SYMBOL) %>%
			filter(!is.na(ENTREZID))
}

#' Map expression feature identifiers to Entrez gene identifiers.
#'
#' Converts expression features supplied as Entrez IDs or gene symbols to Entrez
#' identifiers. In `"auto"` mode, mostly numeric IDs are treated as Entrez IDs
#' and other IDs are treated as symbols.
#'
#' @param expression_ids Character vector of expression feature identifiers.
#' @param expression_id_type Identifier type: `"auto"`, `"ENTREZID"`, or `"SYMBOL"`.
#' @param OrgDb Character string naming the organism annotation package.
#'
#' @return Tibble with `feature`, `ENTREZID`, and `SYMBOL`.
map_expression_to_entrez <- function(expression_ids,
		expression_id_type = c("auto", "ENTREZID", "SYMBOL"),
		OrgDb = "org.Hs.eg.db") {
	# Normalize expression identifiers into Entrez IDs for enrichment analysis.
	expression_id_type <- match.arg(expression_id_type)
	
	require_namespace("AnnotationDbi", "expression identifier mapping")
	require_namespace(OrgDb, "organism annotation mapping")
	
	db <- getExportedValue(OrgDb, OrgDb)
	
	ids <- unique(na.omit(as.character(expression_ids)))
	if (length(ids) == 0) return(tibble(feature = character(), ENTREZID = character(), SYMBOL = character()))
	
	if (expression_id_type == "auto") {
		numeric_fraction <- mean(str_detect(ids, "^[0-9]+$"))
		expression_id_type <- ifelse(numeric_fraction > 0.8, "ENTREZID", "SYMBOL")
	}
	
	if (expression_id_type == "ENTREZID") {
		suppressMessages({
					mapped <- AnnotationDbi::select(
							db,
							keys = ids,
							keytype = "ENTREZID",
							columns = c("ENTREZID", "SYMBOL")
					)
				})
		mapped <- mapped %>% rename(feature = ENTREZID)
	} else {
		suppressMessages({
					mapped <- AnnotationDbi::select(
							db,
							keys = ids,
							keytype = "SYMBOL",
							columns = c("ENTREZID", "SYMBOL")
					)
				})
		mapped <- mapped %>% rename(feature = SYMBOL)
	}
	
	mapped %>%
			as_tibble() %>%
			distinct(feature, ENTREZID, SYMBOL) %>%
			filter(!is.na(ENTREZID))
}

# -----------------------------------------------------------------------------
# Gene-set enrichment for expression/proteomics
# -----------------------------------------------------------------------------

#' Run Gene Ontology enrichment for a selected gene set.
#'
#' Performs over-representation analysis with `clusterProfiler::enrichGO()` using
#' a user-supplied background universe from the same MOFA view.
#'
#' @param selected_entrez Entrez IDs selected for a factor/view/direction group.
#' @param background_entrez Entrez IDs defining the tested background universe.
#' @param ontology GO ontology to test, usually `"BP"`, `"MF"`, or `"CC"`.
#' @param OrgDb Character string naming the organism annotation package.
#' @param p_adjust_method Multiple-testing correction method.
#' @param qvalue_cutoff q-value cutoff passed to `enrichGO()`.
#' @param min_gene_set_size Minimum gene-set size to test.
#' @param max_gene_set_size Maximum gene-set size to test.
#'
#' @return Tibble of GO enrichment results, or an empty tibble.
run_go_enrichment <- function(selected_entrez,
		background_entrez,
		ontology = "BP",
		OrgDb = "org.Hs.eg.db",
		p_adjust_method = "BH",
		qvalue_cutoff = 0.25,
		min_gene_set_size = 10,
		max_gene_set_size = 500) {
	# Run enrichment only after intersecting selected genes with the background universe.
	require_namespace("clusterProfiler", "GO enrichment")
	require_namespace(OrgDb, "GO enrichment")
	
	db <- getExportedValue(OrgDb, OrgDb)
	selected_entrez <- unique(na.omit(as.character(selected_entrez)))
	background_entrez <- unique(na.omit(as.character(background_entrez)))
	selected_entrez <- intersect(selected_entrez, background_entrez)
		
	ego <- tryCatch({
				clusterProfiler::enrichGO(
						gene = selected_entrez,
						universe = background_entrez,
						OrgDb = db,
						keyType = "ENTREZID",
						ont = ontology,
						pAdjustMethod = p_adjust_method,
						qvalueCutoff = qvalue_cutoff,
						minGSSize = min_gene_set_size,
						maxGSSize = max_gene_set_size,
						readable = TRUE
				)
			}, error = function(e) NULL)
	
	if (is.null(ego)) return(tibble())
	
	as.data.frame(ego) %>%
			as_tibble() %>%
			mutate(database = paste0("GO_", ontology))
}

#' Run Reactome pathway enrichment for a selected gene set.
#'
#' Performs Reactome over-representation analysis when `ReactomePA` is installed.
#' If the package is unavailable or enrichment fails, an empty tibble is returned.
#'
#' @param selected_entrez Entrez IDs selected for a factor/view/direction group.
#' @param background_entrez Entrez IDs defining the tested background universe.
#' @param organism Organism name passed to `ReactomePA::enrichPathway()`.
#' @param p_adjust_method Multiple-testing correction method.
#' @param qvalue_cutoff q-value cutoff passed to `enrichPathway()`.
#' @param min_gene_set_size Minimum pathway size to test.
#' @param max_gene_set_size Maximum pathway size to test.
#'
#' @return Tibble of Reactome enrichment results, or an empty tibble.
run_reactome_enrichment <- function(selected_entrez,
		background_entrez,
		organism = "human",
		p_adjust_method = "BH",
		qvalue_cutoff = 0.25,
		min_gene_set_size = 10,
		max_gene_set_size = 500) {
	# Reactome enrichment is optional and skipped if ReactomePA is unavailable.
	if (!is_pkg_available("ReactomePA")) return(tibble())
	
	selected_entrez <- unique(na.omit(as.character(selected_entrez)))
	background_entrez <- unique(na.omit(as.character(background_entrez)))
	selected_entrez <- intersect(selected_entrez, background_entrez)
		
	er <- tryCatch({
				ReactomePA::enrichPathway(
						gene = selected_entrez,
						universe = background_entrez,
						organism = organism,
						pAdjustMethod = p_adjust_method,
						qvalueCutoff = qvalue_cutoff,
						minGSSize = min_gene_set_size,
						maxGSSize = max_gene_set_size,
						readable = TRUE
				)
			}, error = function(e) NULL)
	
	if (is.null(er)) return(tibble())
	
	as.data.frame(er) %>%
			as_tibble() %>%
			mutate(database = "Reactome")
}

#' Run bundled gene-set enrichment analyses.
#'
#' Combines GO enrichment and, when available, Reactome enrichment for the same
#' selected Entrez IDs and background universe.
#'
#' @param selected_entrez Entrez IDs selected for testing.
#' @param background_entrez Entrez IDs defining the enrichment background.
#' @param OrgDb Character string naming the organism annotation package.
#' @param organism Organism name for Reactome enrichment.
#' @param ontology GO ontology to test.
#' @param qvalue_cutoff q-value cutoff used by enrichment functions.
#'
#' @return Tibble combining GO and Reactome enrichment results.
run_gene_enrichment_bundle <- function(selected_entrez,
		background_entrez,
		OrgDb = "org.Hs.eg.db",
		organism = "human",
		ontology = "BP",
		qvalue_cutoff = 0.25) {
	# Combine complementary gene-set resources into one results table.
	bind_rows(
					run_go_enrichment(
							selected_entrez = selected_entrez,
							background_entrez = background_entrez,
							ontology = ontology,
							OrgDb = OrgDb,
							qvalue_cutoff = qvalue_cutoff
					),
					run_reactome_enrichment(
							selected_entrez = selected_entrez,
							background_entrez = background_entrez,
							organism = organism,
							qvalue_cutoff = qvalue_cutoff
					)
			) %>%
			mutate(across(any_of(c("pvalue", "p.adjust")), as.numeric)) %>%
			arrange(p.adjust)
}


# -----------------------------------------------------------------------------
# Ranked gene-set enrichment for expression/proteomics with fgsea
# -----------------------------------------------------------------------------

#' Collapse mapped feature loadings to one ranked score per Entrez gene.
#'
#' `fgsea` requires a named numeric vector with one score per gene. This helper
#' resolves many-to-one mappings, such as multiple UniProt accessions mapping to
#' the same Entrez gene, by retaining the feature with the largest absolute MOFA
#' loading for each Entrez ID.
#'
#' @param mapped_loadings Tibble containing at least `ENTREZID` and `value`.
#'
#' @return Named numeric vector of signed MOFA loadings, sorted decreasingly.
collapse_ranked_gene_scores <- function(mapped_loadings) {
	# Keep only valid gene IDs and finite signed loading values.
	collapsed <- mapped_loadings %>%
			filter(!is.na(ENTREZID), !is.na(value), is.finite(value)) %>%
			mutate(ENTREZID = as.character(ENTREZID)) %>%
			group_by(ENTREZID) %>%
			arrange(desc(abs(value)), .by_group = TRUE) %>%
			slice_head(n = 1) %>%
			ungroup()
	
	# Convert the collapsed tibble to the named vector expected by fgsea.
	stats <- collapsed$value
	names(stats) <- collapsed$ENTREZID
	stats <- stats[!duplicated(names(stats))]
	stats <- sort(stats, decreasing = TRUE)
	stats
}

#' Build GO pathway lists for fgsea from an organism annotation package.
#'
#' This function derives GO gene sets directly from the same `OrgDb` namespace
#' used for ID mapping. The resulting list is restricted to the requested GO
#' ontology and can be passed directly to `fgsea::fgsea()`.
#'
#' @param OrgDb Character string naming the organism annotation package.
#' @param ontology GO ontology to include, usually `"BP"`, `"MF"`, or `"CC"`.
#'
#' @return Named list mapping GO IDs to Entrez ID character vectors.
build_go_pathways_for_fgsea <- function(OrgDb = "org.Hs.eg.db",
		ontology = "BP") {
	# GO gene sets are constructed from the organism annotation package.
	require_namespace("AnnotationDbi", "building GO gene sets for fgsea")
	require_namespace(OrgDb, "building GO gene sets for fgsea")
	
	db <- getExportedValue(OrgDb, OrgDb)
	all_entrez <- AnnotationDbi::keys(db, keytype = "ENTREZID")
	
	# Prefer GOALL/ONTOLOGYALL when available so inherited GO annotations are used.
	go_map <- suppressMessages({
		AnnotationDbi::select(
				db,
				keys = all_entrez,
				keytype = "ENTREZID",
				columns = c("GOALL", "ONTOLOGYALL")
		)
	})
	
	go_map %>%
			as_tibble() %>%
			filter(!is.na(GOALL), !is.na(ONTOLOGYALL)) %>%
			filter(ONTOLOGYALL == ontology) %>%
			distinct(GOALL, ENTREZID) %>%
			split(.$GOALL) %>%
			purrr::map(~ unique(as.character(.x$ENTREZID)))
}

#' Retrieve GO term descriptions when GO.db is available.
#'
#' `fgsea` returns pathway identifiers. This helper adds readable GO term names
#' without making GO.db a hard dependency for the entire script.
#'
#' @param go_ids Character vector of GO identifiers.
#'
#' @return Named character vector with GO IDs as names and descriptions as values.
lookup_go_descriptions <- function(go_ids) {
	# Fall back to the GO ID itself if GO.db is not installed.
	go_ids <- unique(na.omit(as.character(go_ids)))
	if (length(go_ids) == 0) return(character())
	if (!is_pkg_available("GO.db")) return(setNames(go_ids, go_ids))
	
	go_terms <- tryCatch({
		AnnotationDbi::select(
				GO.db::GO.db,
				keys = go_ids,
				keytype = "GOID",
				columns = c("TERM")
		) %>%
				as_tibble() %>%
				filter(!is.na(GOID), !is.na(TERM)) %>%
				distinct(GOID, TERM)
	}, error = function(e) tibble(GOID = go_ids, TERM = go_ids))
	
	out <- setNames(go_terms$TERM, go_terms$GOID)
	missing_ids <- setdiff(go_ids, names(out))
	c(out, setNames(missing_ids, missing_ids))
}

#' Run fgsea over GO gene sets using signed MOFA loadings.
#'
#' This ranked enrichment method is used for proteomics, expression, and mapped methylation views.
#' Unlike over-representation analysis, it uses the full signed loading vector
#' rather than an arbitrary top-feature cutoff. Positive NES values indicate GO
#' terms concentrated near the positive-loading end of the ranked vector; negative NES
#' values indicate GO terms concentrated near the negative-loading end. Report
#' tables label these fgsea results as `"ranked"`, because each result is
#' produced from one full signed ranked vector rather than separate positive
#' and negative analyses.
#'
#' @param mapped_loadings Tibble containing mapped Entrez IDs and MOFA loadings.
#' @param OrgDb Character string naming the organism annotation package.
#' @param ontology GO ontology to test.
#' @param p_adjust_method Multiple-testing correction method applied to p-values.
#' @param qvalue_cutoff Adjusted p-value threshold used only for optional filtering.
#' @param min_gene_set_size Minimum gene-set size to test.
#' @param max_gene_set_size Maximum gene-set size to test.
#' @param fgsea_nproc Number of CPUs passed to `fgsea::fgsea()` for within-task
#'   parallelization. When `run_all_enrichments()` is already using multiple
#'   task-level workers, keep this at `1` to avoid oversubscribing CPUs.
#' @param go_pathways Optional precomputed GO pathway list. When supplied, the
#'   function skips rebuilding GO gene sets inside each worker.
#' @param go_descriptions Optional precomputed GO term descriptions. When
#'   supplied, the function skips GO.db lookups inside each worker.
#'
#' @return Tibble of fgsea GO results, or an empty tibble.
run_fgsea_go_enrichment <- function(mapped_loadings,
        OrgDb = "org.Hs.eg.db",
        ontology = "BP",
        p_adjust_method = "BH",
        qvalue_cutoff = 0.25,
        min_gene_set_size = 10,
        max_gene_set_size = 500,
        fgsea_nproc = 1L,
        go_pathways = NULL,
        go_descriptions = NULL) {
        # fgsea is the primary ranked enrichment method for gene/protein views.
        require_namespace("fgsea", "ranked GO enrichment")

        # Validate the requested within-fgsea CPU count.
        fgsea_nproc <- normalize_n_cores(fgsea_nproc)

        # Convert feature-level signed loadings to one ranked score per Entrez gene.
        stats <- collapse_ranked_gene_scores(mapped_loadings)
        # fgsea cannot test gene sets larger than the available ranked universe.
        # If the ranked vector is smaller than the requested minimum gene-set size,
        # no pathway can satisfy the size filter.
        if (length(stats) < min_gene_set_size) return(tibble())

        # Build GO gene sets once in the master session when not supplied.
        if (is.null(go_pathways)) {
                go_pathways <- build_go_pathways_for_fgsea(OrgDb = OrgDb, ontology = ontology)
        }
        go_pathways <- purrr::map(go_pathways, ~ intersect(.x, names(stats)))
        go_pathways <- go_pathways[lengths(go_pathways) >= min_gene_set_size & lengths(go_pathways) <= max_gene_set_size]
        if (length(go_pathways) == 0) return(tibble())

        # Reuse GO term descriptions when they were precomputed outside the worker.
        if (is.null(go_descriptions)) {
                go_descriptions <- lookup_go_descriptions(names(go_pathways))
        } else {
                go_descriptions <- go_descriptions[names(go_pathways)]
                missing_ids <- setdiff(names(go_pathways), names(go_descriptions))
                if (length(missing_ids) > 0) {
                        go_descriptions <- c(go_descriptions, setNames(missing_ids, missing_ids))
                }
        }

        # Run preranked enrichment using signed MOFA loadings.
        fg <- tryCatch({
                fgsea::fgsea(
                        pathways = go_pathways,
                        stats = stats,
                        minSize = min_gene_set_size,
                        maxSize = max_gene_set_size,
                        nproc = fgsea_nproc
                )
        }, error = function(e) NULL)

        if (is.null(fg) || nrow(fg) == 0) return(tibble())

        fg <- as_tibble(fg)

        fg %>%
                mutate(
                        database = paste0("GO_", ontology, "_fgsea"),
                        ID = as.character(pathway),
                        Description = unname(go_descriptions[ID]),
                        pvalue = as.numeric(pval),
                        p.adjust = p.adjust(pvalue, method = p_adjust_method),
                        qvalue = p.adjust,
                        Count = as.integer(size),
                        GeneRatio = NA_character_,
                        BgRatio = NA_character_,
                        geneID = purrr::map_chr(leadingEdge, ~ paste(.x, collapse = "/")),
                        direction = "ranked"
                ) %>%
                filter(p.adjust <= qvalue_cutoff | is.na(qvalue_cutoff)) %>%
                arrange(p.adjust)
}

#' Run ranked gene-set enrichment for a mapped MOFA view.
#'
#' This wrapper standardizes the interface used by `run_all_enrichments()` for
#' expression and proteomics views.
#'
#' @param mapped_loadings Tibble containing feature IDs, Entrez IDs, and loadings.
#' @param OrgDb Character string naming the organism annotation package.
#' @param ontology GO ontology to test.
#' @param qvalue_cutoff Adjusted p-value cutoff for reported fgsea results.
#' @param fgsea_nproc Number of CPUs passed to `fgsea::fgsea()`.
#' @param go_pathways Optional precomputed GO pathway list to reuse across workers.
#' @param go_descriptions Optional precomputed GO descriptions to reuse across workers.
#'
#' @return Tibble of ranked GO enrichment results.
run_gene_fgsea_bundle <- function(mapped_loadings,
        OrgDb = "org.Hs.eg.db",
        ontology = "BP",
        qvalue_cutoff = 0.25,
        fgsea_nproc = 1L,
        go_pathways = NULL,
        go_descriptions = NULL) {
        # Keep this wrapper separate so additional ranked gene-set collections can be
        # added later without changing the enrichment dispatcher.
        run_fgsea_go_enrichment(
                mapped_loadings = mapped_loadings,
                OrgDb = OrgDb,
                ontology = ontology,
                qvalue_cutoff = qvalue_cutoff,
                fgsea_nproc = fgsea_nproc,
                go_pathways = go_pathways,
                go_descriptions = go_descriptions
        )
}


# -----------------------------------------------------------------------------
# Ranked methylation enrichment with fgsea
# -----------------------------------------------------------------------------

#' Map methylation CpG loadings to Entrez gene-level loadings.
#'
#' This helper prepares methylation factor loadings for ranked enrichment. It
#' uses `missMethyl::getMappedEntrezIDs()` to apply missMethyl's CpG-to-gene
#' annotation logic to the CpG universe being analyzed. Because `fgsea` requires
#' a signed score for each gene, the helper then uses missMethyl's flattened
#' annotation table to retain the explicit CpG-to-Entrez mapping and joins the
#' original MOFA CpG loadings back to the mapped genes.
#'
#' When multiple CpGs map to the same Entrez gene, downstream ranked enrichment
#' collapses those mappings with `collapse_ranked_gene_scores()`, retaining the
#' CpG with the largest absolute MOFA loading for that gene.
#'
#' @param cpg_loadings Tibble containing at least `feature` and `value` columns,
#'   where `feature` contains CpG probe IDs and `value` contains signed MOFA
#'   loadings for one factor.
#' @param all_cpgs Character vector containing the CpG universe for the tested
#'   methylation view. This is passed to `missMethyl::getMappedEntrezIDs()`.
#' @param array_type Illumina methylation array type understood by missMethyl,
#'   for example `"EPIC"` or `"450K"` in this script.
#'
#' @return Tibble with CpG features, Entrez IDs, and signed MOFA loading values.
map_methylation_to_entrez_loadings <- function(cpg_loadings,
		all_cpgs = NULL,
		array_type = c("EPIC", "450K")) {
	# Match the supported missMethyl array type before calling missMethyl helpers.
	array_type <- match.arg(array_type)
	
	# missMethyl supplies the array-aware CpG-to-gene annotation machinery.
	require_namespace("missMethyl", "mapping methylation CpGs to Entrez IDs")
	
	# Keep only valid CpG features and signed loading values for the current factor.
	cpg_loadings <- cpg_loadings %>%
			select(feature, value) %>%
			mutate(feature = as.character(feature), value = as.numeric(value)) %>%
			filter(!is.na(feature), !is.na(value), is.finite(value))
	
	if (nrow(cpg_loadings) == 0) return(tibble())
	
	# Define the tested CpG universe. In this pipeline this should usually be all
	# methylation features present in the MOFA view for the current factor.
	if (is.null(all_cpgs)) all_cpgs <- cpg_loadings$feature
	all_cpgs <- unique(na.omit(as.character(all_cpgs)))
	
	# Use getMappedEntrezIDs() so that CpG filtering and supported annotation
	# behavior follow missMethyl's own enrichment mapping logic.
	mapped_ids <- tryCatch({
		missMethyl::getMappedEntrezIDs(
				sig.cpg = cpg_loadings$feature,
				all.cpg = all_cpgs,
				array.type = array_type
		)
	}, error = function(e) NULL)
	
	# If missMethyl cannot map these CpGs, fgsea cannot be run for this factor.
	if (is.null(mapped_ids) || length(mapped_ids$sig.eg) == 0) return(tibble())
	
	# getMappedEntrezIDs() returns gene sets but not a direct CpG-loading table.
	# The flattened annotation gives the required CpG -> Entrez relationship.
	flat <- tryCatch({
		missMethyl:::.getFlatAnnotation(array_type)
	}, error = function(e) NULL)
	
	if (is.null(flat) || nrow(flat) == 0) return(tibble())
	
	flat_tbl <- flat %>%
			as.data.frame(stringsAsFactors = FALSE) %>%
			as_tibble() %>%
			transmute(
					feature = as.character(cpg),
					ENTREZID = as.character(entrezid)
			) %>%
			filter(!is.na(feature), !is.na(ENTREZID), feature %in% cpg_loadings$feature) %>%
			distinct(feature, ENTREZID)
	
	# Restrict the explicit mapping to Entrez IDs that missMethyl reports as
	# mappable for the CpGs supplied to getMappedEntrezIDs().
	valid_entrez <- unique(as.character(mapped_ids$sig.eg))
	flat_tbl <- flat_tbl %>% filter(ENTREZID %in% valid_entrez)
	
	if (nrow(flat_tbl) == 0) return(tibble())
	
	# Join the original signed CpG loadings to the mapped Entrez IDs. The resulting
	# table has the same structure used by expression/proteomics fgsea helpers.
	flat_tbl %>%
			left_join(cpg_loadings, by = "feature") %>%
			filter(!is.na(value), is.finite(value))
}

#' Prepare a CpG-to-Entrez mapping for methylation fgsea.
#'
#' This helper performs the missMethyl CpG-to-gene annotation step once, before
#' task-level parallelization begins. The resulting plain tibble can then be
#' safely passed to parallel workers, avoiding repeated calls to missMethyl
#' annotation internals inside independent worker R sessions.
#'
#' @param all_cpgs Character vector containing the CpG universe for the
#'   methylation view.
#' @param array_type Illumina methylation array type understood by missMethyl,
#'   for example `"EPIC"` or `"450K"` in this script.
#'
#' @return Tibble with columns `feature` and `ENTREZID`.
prepare_methylation_entrez_mapping <- function(all_cpgs,
		array_type = c("EPIC", "450K")) {
	# Match the supported missMethyl array type in the main R process.
	array_type <- match.arg(array_type)
	
	# missMethyl supplies the array-aware CpG-to-gene annotation machinery.
	require_namespace("missMethyl", "precomputing methylation CpG-to-Entrez mapping")
	
	# Normalize the CpG universe and return a correctly shaped empty tibble if no
	# methylation features are available.
	all_cpgs <- unique(na.omit(as.character(all_cpgs)))
	if (length(all_cpgs) == 0) {
		return(tibble(feature = character(), ENTREZID = character()))
	}
	
	# Call getMappedEntrezIDs() once in the main process. Passing all CpGs as both
	# sig.cpg and all.cpg asks missMethyl to identify all mappable Entrez IDs in
	# the methylation universe used by the MOFA model.
	mapped_ids <- tryCatch({
		missMethyl::getMappedEntrezIDs(
				sig.cpg = all_cpgs,
				all.cpg = all_cpgs,
				array.type = array_type
		)
	}, error = function(e) NULL)
	
	if (is.null(mapped_ids)) {
		return(tibble(feature = character(), ENTREZID = character()))
	}
	
	# Retain the Entrez IDs that missMethyl regards as mappable for this CpG
	# universe. Different missMethyl versions expose both sig.eg and all.eg, so use
	# whichever are present.
	valid_entrez <- unique(na.omit(as.character(unlist(mapped_ids[c("sig.eg", "all.eg")], use.names = FALSE))))
	if (length(valid_entrez) == 0) {
		return(tibble(feature = character(), ENTREZID = character()))
	}
	
	# The flattened annotation provides the explicit CpG -> Entrez relationship
	# needed to attach signed MOFA loadings to mapped genes.
	flat <- tryCatch({
		missMethyl:::.getFlatAnnotation(array_type)
	}, error = function(e) NULL)
	
	if (is.null(flat) || nrow(flat) == 0) {
		return(tibble(feature = character(), ENTREZID = character()))
	}
	
	flat_tbl <- flat %>%
			as.data.frame(stringsAsFactors = FALSE) %>%
			as_tibble()
	
	# Defensively locate the CpG and Entrez columns. missMethyl currently returns
	# lower-case names, but this keeps the helper robust to capitalization changes.
	flat_names <- tolower(names(flat_tbl))
	cpg_col <- names(flat_tbl)[match("cpg", flat_names)]
	entrez_col <- names(flat_tbl)[match("entrezid", flat_names)]
	
	if (is.na(cpg_col) || is.na(entrez_col)) {
		return(tibble(feature = character(), ENTREZID = character()))
	}
	
	flat_tbl %>%
			transmute(
					feature = as.character(.data[[cpg_col]]),
					ENTREZID = as.character(.data[[entrez_col]])
			) %>%
			filter(!is.na(feature), !is.na(ENTREZID)) %>%
			filter(feature %in% all_cpgs, ENTREZID %in% valid_entrez) %>%
			distinct(feature, ENTREZID)
}

#' Join methylation loadings to a precomputed CpG-to-Entrez mapping.
#'
#' This helper is used inside enrichment workers. It does not call missMethyl;
#' it only joins one factor's CpG loadings to the mapping prepared by
#' `prepare_methylation_entrez_mapping()` in the main process.
#'
#' @param cpg_loadings Tibble containing at least `feature` and `value` columns.
#' @param methylation_entrez_mapping Tibble with columns `feature` and `ENTREZID`.
#'
#' @return Tibble with CpG features, Entrez IDs, and signed MOFA loading values.
map_methylation_loadings_with_precomputed_mapping <- function(cpg_loadings,
		methylation_entrez_mapping) {
	# Return a correctly shaped empty tibble if no precomputed mapping is available.
	if (is.null(methylation_entrez_mapping) || nrow(methylation_entrez_mapping) == 0) {
		return(tibble(feature = character(), ENTREZID = character(), value = numeric()))
	}
	
	# Keep only valid CpG features and signed loading values for the current factor.
	cpg_loadings <- cpg_loadings %>%
			select(feature, value) %>%
			mutate(feature = as.character(feature), value = as.numeric(value)) %>%
			filter(!is.na(feature), !is.na(value), is.finite(value))
	
	if (nrow(cpg_loadings) == 0) {
		return(tibble(feature = character(), ENTREZID = character(), value = numeric()))
	}
	
	# Join to the precomputed mapping rather than calling missMethyl inside a
	# parallel worker.
	methylation_entrez_mapping %>%
			inner_join(cpg_loadings, by = "feature") %>%
			filter(!is.na(ENTREZID), !is.na(value), is.finite(value))
}

# -----------------------------------------------------------------------------
# Methylation enrichment via missMethyl
# -----------------------------------------------------------------------------

#' Run methylation-aware enrichment for selected CpG probes.
#'
#' Uses `missMethyl::gometh()` to test whether selected CpGs are enriched for
#' genes in GO or KEGG categories while accounting for probe-number bias.
#'
#' @param selected_cpgs Character vector of selected CpG IDs.
#' @param background_cpgs Character vector of all tested CpG IDs in the MOFA view.
#' @param array_type Illumina array type, `"EPIC"` or `"450K"`.
#' @param collection Annotation collection, usually `"GO"` or `"KEGG"`.
#' @param sig_genes Logical flag passed to `missMethyl::gometh()`.
#' @param prior_prob Logical flag indicating whether to model probe-number bias.
#' @param p_adjust_method Multiple-testing correction method.
#' @param min_selected Minimum required number of selected CpG IDs.
#' @param min_background Minimum required number of all tested CpG IDs.
#'
#' @return Tibble of methylation enrichment results, or an empty tibble.
run_methylation_enrichment <- function(selected_cpgs,
		background_cpgs,
		array_type = c("EPIC", "450K"),
		collection = c("GO", "KEGG"),
		sig_genes = FALSE,
		prior_prob = TRUE,
		p_adjust_method = "BH",
		min_selected = 5,
		min_background = 50) {
	# Use a CpG-aware method to reduce bias from unequal probe coverage across genes.
	array_type <- match.arg(array_type)
	collection <- match.arg(collection)
	
	require_namespace("missMethyl", "methylation-aware enrichment")
	
	selected_cpgs <- unique(na.omit(as.character(selected_cpgs)))
	background_cpgs <- unique(na.omit(as.character(background_cpgs)))
	selected_cpgs <- intersect(selected_cpgs, background_cpgs)
	
	if (length(selected_cpgs) < min_selected || length(background_cpgs) < min_background) 
		return(tibble())
	
	gm <- tryCatch({
				missMethyl::gometh(
						sig.cpg = selected_cpgs,
						all.cpg = background_cpgs,
						collection = collection,
						array.type = array_type,
						sig.genes = sig_genes,
						prior.prob = prior_prob
				)
			}, error = function(e) NULL)
	
	if (is.null(gm) || nrow(gm) == 0) return(tibble())
	
	gm %>%
			rownames_to_column(var = "ROWID") %>%
			mutate(
					database = paste0("missMethyl_", collection),
					ID = coalesce(as.character(ROWID), as.character(TERM)),
					Description = as.character(TERM),
					pvalue = as.numeric(P.DE),
					p.adjust = p.adjust(pvalue, method = p_adjust_method),
					qvalue = p.adjust,
					Count = as.integer(DE),
					GeneRatio = paste0(DE, "/", N)
			) %>% 
			arrange(p.adjust) %>% 
			column_to_rownames("ROWID") %>% as_tibble()
}

# -----------------------------------------------------------------------------
# Metabolon categorical enrichment
# -----------------------------------------------------------------------------

#' Clean Metabolon annotation values.
#'
#' Converts all columns to character and treats literal periods as missing
#' values, matching common Metabolon annotation-file conventions.
#'
#' @param metabolon_annotation Data frame containing Metabolon annotations.
#'
#' @return Tibble with cleaned character columns.
clean_metabolon_annotation <- function(metabolon_annotation) {
	# Standardize Metabolon missing-value encodings before joining or testing terms.
	metabolon_annotation %>%
			as_tibble() %>%
			mutate(across(everything(), ~ na_if(as.character(.x), ".")))
}

#' Run categorical enrichment for Metabolon annotation terms.
#'
#' Tests whether selected metabolites are over-represented in Metabolon pathway
#' or classification categories using a hypergeometric test against the MOFA
#' metabolomics background universe.
#'
#' @param selected_features Character vector of selected metabolite features.
#' @param background_features Character vector of all metabolite features in the MOFA view.
#' @param annotation Cleaned or raw Metabolon annotation table.
#' @param feature_col Column in `annotation` matching MOFA metabolomics feature names.
#' @param term_cols Annotation columns to test as categorical terms.
#' @param min_term_size Minimum background count required for a term to be tested.
#' @param p_adjust_method Multiple-testing correction method.
#' @param min_selected Minimum required number of selected metabolite features.
#' @param min_background Minimum required number of all metabolite features in the MOFA view.
#'
#' @return Tibble of categorical enrichment results.
run_categorical_enrichment <- function(selected_features,
		background_features,
		annotation,
		feature_col,
		term_cols = c("SUPER_PATHWAY", "SUB_PATHWAY", "PARENT_CLASSIFICATION", "CLASSIFICATION"),
		min_term_size = 3,
		p_adjust_method = "BH",
		min_selected = 3,
		min_background = 10) {
	# Treat each Metabolon pathway/class label as a categorical feature set.
	selected_features <- unique(na.omit(as.character(selected_features)))
	background_features <- unique(na.omit(as.character(background_features)))
	selected_features <- intersect(selected_features, background_features)
	
	if (length(selected_features) < min_selected || 
			length(background_features) < min_background) 
		return(tibble())
	
	if (!feature_col %in% names(annotation)) {
		stop("Metabolon feature_col '", feature_col, "' not found in annotation.", call. = FALSE)
	}
	
	term_cols <- intersect(term_cols, names(annotation))
	if (length(term_cols) == 0) return(tibble())
	
	ann_long <- annotation %>%
			mutate(feature = as.character(.data[[feature_col]])) %>%
			filter(feature %in% background_features) %>%
			select(feature, all_of(term_cols)) %>%
			pivot_longer(
					cols = all_of(term_cols),
					names_to = "term_type",
					values_to = "term"
			) %>%
			filter(!is.na(term), term != "") %>%
			distinct(feature, term_type, term)
	
	if (nrow(ann_long) == 0) return(tibble())
	
	bg_n <- length(unique(ann_long$feature))
	sel_n <- length(unique(intersect(selected_features, ann_long$feature)))
	
	ann_long %>%
			group_by(term_type, term) %>%
			summarise(
					term_background_n = n_distinct(feature),
					term_selected_n = n_distinct(feature[feature %in% selected_features]),
					selected_features_in_term = paste(sort(unique(feature[feature %in% selected_features])), collapse = "; "),
					.groups = "drop"
			) %>%
			filter(term_background_n >= min_term_size, term_selected_n > 0) %>%
			mutate(
					pvalue = purrr::pmap_dbl(
							list(term_selected_n, term_background_n),
							function(k, m) {
								stats::phyper(
										q = k - 1,
										m = m,
										n = bg_n - m,
										k = sel_n,
										lower.tail = FALSE
								)
							}
					),
					p.adjust = p.adjust(pvalue, method = p_adjust_method),
					qvalue = p.adjust,
					database = paste0("Metabolon_", term_type),
					ID = paste(term_type, term, sep = ":"),
					Description = term,
					Count = term_selected_n,
					GeneRatio = paste0(term_selected_n, "/", sel_n),
					BgRatio = paste0(term_background_n, "/", bg_n),
					geneID = selected_features_in_term
			) %>%
			arrange(p.adjust)
}

# -----------------------------------------------------------------------------
# Top-feature tables
# -----------------------------------------------------------------------------

#' Create a table of top-loaded features for reporting.
#'
#' Selects the largest absolute loadings by factor, view, and direction and
#' optionally appends Metabolon annotations to metabolomics features.
#'
#' @param loadings Tibble of MOFA loadings.
#' @param n Number of top features to retain per factor/view/direction.
#' @param metabolon_annotation Optional Metabolon annotation table.
#' @param metabolomics_feature_col Column matching metabolomics features.
#'
#' @return Tibble of top-loaded features and optional annotations.
make_top_feature_table <- function(loadings,
		n = 20,
		metabolon_annotation = NULL,
		metabolomics_feature_col = "BIOCHEMICAL") {
	# Build a compact table of the most interpretable features for each factor.
	top <- loadings %>%
			mutate(direction = ifelse(value >= 0, "positive", "negative")) %>%
			group_by(view, factor, direction) %>%
			arrange(desc(abs(value)), .by_group = TRUE) %>%
			slice_head(n = n) %>%
			ungroup()
	
	if (!is.null(metabolon_annotation) && "metabolomics" %in% top$view) {
		ann <- clean_metabolon_annotation(metabolon_annotation)
		if (metabolomics_feature_col %in% names(ann)) {
			keep_cols <- intersect(
					c(metabolomics_feature_col, "SUPER_PATHWAY", "SUB_PATHWAY", "KEGG", "HMDB", "PUBCHEM", "CHEMSPIDER"),
					names(ann)
			)
			ann2 <- ann %>%
					select(all_of(keep_cols)) %>%
					rename(feature = all_of(metabolomics_feature_col)) %>%
					distinct(feature, .keep_all = TRUE)
			
			top <- top %>%
					left_join(ann2, by = "feature")
		}
	}
	
	top
}

# -----------------------------------------------------------------------------
# Main enrichment runner
# -----------------------------------------------------------------------------

#' Run all view-specific enrichment analyses.
#'
#' Iterates over each factor and omics view and dispatches to the appropriate
#' enrichment method. Expression, proteomics, and methylation are analyzed with
#' ranked GO enrichment using `fgsea` and the full signed loading vector after
#' mapping features to Entrez genes. For each factor/view combination, one fgsea
#' run is performed for each requested GO ontology. The sign of the `fgsea` NES
#' determines whether a term is associated with positive or negative factor
#' loadings. Metabolomics
#' retains top-feature over-representation against Metabolon annotation categories.
#'
#' @param loadings Tibble of all MOFA loadings.
#' @param selected_features Tibble of selected high-loading features, used by
#'   metabolomics enrichment and retained for output/reporting.
#' @param metabolon_annotation Optional Metabolon annotation table.
#' @param metabolomics_feature_col Column matching metabolomics features.
#' @param expression_id_type Expression ID type: `"auto"`, `"ENTREZID"`, or `"SYMBOL"`.
#' @param OrgDb Character string naming the organism annotation package.
#' @param organism Organism name retained for compatibility with previous ORA code.
#' @param go_ontology Character vector containing one or more GO ontologies for
#'   ranked expression, proteomics, and methylation enrichment. Supported values
#'   are `"BP"`, `"MF"`, and `"CC"`. Each requested ontology is analyzed
#'   separately so multiple-testing adjustment remains ontology-specific.
#' @param methylation_array_type Illumina methylation array type.
#' @param methylation_collection Retained for compatibility with older ORA-based methylation
#'   enrichment code; ranked methylation enrichment uses `go_ontology`.
#' @param methylation_entrez_mapping Optional precomputed CpG-to-Entrez mapping.
#'   If `NULL`, the mapping is prepared once in the main process before
#'   task-level parallelization begins.
#' @param qvalue_cutoff Adjusted p-value cutoff for reported enrichment results.
#' @param metabolon_term_cols Metabolon columns used as categorical terms.
#' @param n_cores Number of task-level parallel workers. Each task is one
#'   factor/view/direction job for metabolomics or one factor/view ranked job
#'   for expression, proteomics, or methylation. When multiple GO ontologies are
#'   requested, their fgsea runs are performed within the corresponding ranked task.
#' @param fgsea_nproc Number of CPUs passed to `fgsea::fgsea()` inside each
#'   gene/protein/methylation fgsea task. Use `1` when `n_cores > 1` to avoid CPU oversubscription.
#'
#' @return Tibble of enrichment results from all available views.
run_all_enrichments <- function(loadings,
        selected_features,
        metabolon_annotation = NULL,
        metabolomics_feature_col = "BIOCHEMICAL",
        expression_id_type = c("auto", "ENTREZID", "SYMBOL"),
        OrgDb = "org.Hs.eg.db",
        organism = "human",
        go_ontology = "BP",
        methylation_array_type = c("EPIC", "450K"),
        methylation_collection = "GO",
        methylation_entrez_mapping = NULL,
        qvalue_cutoff = 0.25,
        metabolon_term_cols = c("SUPER_PATHWAY", "SUB_PATHWAY", "PARENT_CLASSIFICATION", "CLASSIFICATION"),
        n_cores = 1L,
        fgsea_nproc = 1L) {
        # Dispatch enrichment analyses according to the omics view being processed.
        expression_id_type <- match.arg(expression_id_type)
        methylation_array_type <- match.arg(methylation_array_type)
        go_ontology <- validate_go_ontologies(go_ontology)

        # Normalize parallelization parameters before dispatching tasks.
        n_cores <- normalize_n_cores(n_cores)
        fgsea_nproc <- normalize_n_cores(fgsea_nproc)

        # Precompute all annotation-derived mapping tables and GO resources once in
        # the main process so workers only need plain tibbles/lists.
        proteomics_entrez_mapping <- tibble(feature = character(), ENTREZID = character(), SYMBOL = character())
        if (any(loadings$view == "proteomics")) {
                proteomics_entrez_mapping <- map_uniprot_to_entrez(
                        uniprot_ids = loadings %>% filter(view == "proteomics") %>% pull(feature),
                        OrgDb = OrgDb
                ) %>%
                        as_tibble() %>%
                        transmute(
                                feature = as.character(feature),
                                ENTREZID = as.character(ENTREZID),
                                SYMBOL = as.character(SYMBOL)
                        ) %>%
                        filter(!is.na(feature), !is.na(ENTREZID)) %>%
                        distinct(feature, ENTREZID, SYMBOL)
        }

        expression_entrez_mapping <- tibble(feature = character(), ENTREZID = character(), SYMBOL = character())
        if (any(loadings$view == "expression")) {
                expression_entrez_mapping <- map_expression_to_entrez(
                        expression_ids = loadings %>% filter(view == "expression") %>% pull(feature),
                        expression_id_type = expression_id_type,
                        OrgDb = OrgDb
                ) %>%
                        as_tibble() %>%
                        transmute(
                                feature = as.character(feature),
                                ENTREZID = as.character(ENTREZID),
                                SYMBOL = as.character(SYMBOL)
                        ) %>%
                        filter(!is.na(feature), !is.na(ENTREZID)) %>%
                        distinct(feature, ENTREZID, SYMBOL)
        }

        # Prepare methylation CpG-to-Entrez mapping before task-level parallelization.
        # This avoids calling missMethyl annotation helpers from independent worker R
        # sessions, which can behave inconsistently across parallel workers.
        if (is.null(methylation_entrez_mapping) && any(loadings$view == "methylation")) {
                methylation_entrez_mapping <- prepare_methylation_entrez_mapping(
                        all_cpgs = loadings %>% filter(view == "methylation") %>% pull(feature),
                        array_type = methylation_array_type
                )
        }

        # Ensure that workers always receive plain tibbles with the expected columns.
        if (is.null(methylation_entrez_mapping)) {
                methylation_entrez_mapping <- tibble(feature = character(), ENTREZID = character())
        } else {
                methylation_entrez_mapping <- methylation_entrez_mapping %>%
                        as_tibble() %>%
                        transmute(feature = as.character(feature), ENTREZID = as.character(ENTREZID)) %>%
                        filter(!is.na(feature), !is.na(ENTREZID)) %>%
                        distinct(feature, ENTREZID)
        }

        # A view with no protein-to-gene mapping cannot contribute to ranked
        # enrichment. Keep its loadings and feature tables for the rest of the
        # report, but omit its enrichment tasks.
        ranked_views <- c("proteomics", "expression", "methylation")
        if (any(loadings$view == "proteomics") && nrow(proteomics_entrez_mapping) == 0L) {
                ranked_views <- setdiff(ranked_views, "proteomics")
        }

        # Precompute GO gene sets and descriptions separately for every requested
        # ontology. Keeping BP, MF, and CC in separate fgsea runs preserves
        # ontology-specific multiple-testing adjustment.
        go_pathways <- setNames(vector("list", length(go_ontology)), go_ontology)
        go_descriptions <- setNames(vector("list", length(go_ontology)), go_ontology)
        if (any(loadings$view %in% ranked_views)) {
                for (ontology_i in go_ontology) {
                        go_pathways[[ontology_i]] <- build_go_pathways_for_fgsea(
                                OrgDb = OrgDb, ontology = ontology_i
                        )
                        go_descriptions[[ontology_i]] <- lookup_go_descriptions(
                                names(go_pathways[[ontology_i]])
                        )
                }
        }

        # Ranked gene/protein/methylation analyses use the full signed loading vector
        # once per requested ontology for each factor and view. fgsea then assigns
        # positive or negative direction from the sign of the NES, rather than from
        # separate input subsets.
        ranked_tasks <- loadings %>%
                filter(view %in% ranked_views) %>%
                distinct(view, factor) %>%
                mutate(direction = "ranked")

        # Metabolomics still uses selected top-loading features and therefore retains
        # explicit positive/negative selected-feature groups because it is analyzed by
        # ORA rather than ranked enrichment.
        selected_tasks <- selected_features %>%
                filter(!view %in% c("proteomics", "expression", "methylation")) %>%
                distinct(view, factor, direction)

        tasks <- bind_rows(ranked_tasks, selected_tasks) %>%
                arrange(factor, view, direction)

        if (nrow(tasks) == 0) return(tibble())

        # Process independent enrichment jobs in parallel when n_cores > 1.
        parallel_map_dfr(seq_len(nrow(tasks)), function(i) {
                task <- tasks[i, ]
                view_i <- task$view
                factor_i <- task$factor
                direction_i <- task$direction

                selected_i <- selected_features %>%
                        filter(view == view_i, factor == factor_i, direction == direction_i)

                background_i <- loadings %>%
                        filter(view == view_i, factor == factor_i)

                result <- tryCatch({
                        if (view_i == "proteomics") {
                                # Join this factor's protein loadings to the precomputed
                                # protein-to-Entrez mapping created in the main process.
                                mapped_loadings <- proteomics_entrez_mapping %>%
                                        inner_join(background_i, by = "feature")

                                # Run fgsea independently for each requested GO ontology so
                                # adjusted p-values are calculated within BP, MF, or CC rather
                                # than across a pooled collection of heterogeneous GO terms.
                                purrr::map_dfr(go_ontology, function(ontology_i) {
                                        run_gene_fgsea_bundle(
                                                mapped_loadings = mapped_loadings,
                                                OrgDb = OrgDb,
                                                ontology = ontology_i,
                                                qvalue_cutoff = qvalue_cutoff,
                                                fgsea_nproc = fgsea_nproc,
                                                go_pathways = go_pathways[[ontology_i]],
                                                go_descriptions = go_descriptions[[ontology_i]]
                                        )
                                })
                        } else if (view_i == "expression") {
                                # Join this factor's expression loadings to the precomputed
                                # expression-to-Entrez mapping created in the main process.
                                mapped_loadings <- expression_entrez_mapping %>%
                                        inner_join(background_i, by = "feature")

                                # Run fgsea independently for each requested GO ontology so
                                # adjusted p-values are calculated within BP, MF, or CC rather
                                # than across a pooled collection of heterogeneous GO terms.
                                purrr::map_dfr(go_ontology, function(ontology_i) {
                                        run_gene_fgsea_bundle(
                                                mapped_loadings = mapped_loadings,
                                                OrgDb = OrgDb,
                                                ontology = ontology_i,
                                                qvalue_cutoff = qvalue_cutoff,
                                                fgsea_nproc = fgsea_nproc,
                                                go_pathways = go_pathways[[ontology_i]],
                                                go_descriptions = go_descriptions[[ontology_i]]
                                        )
                                })
                        } else if (view_i == "methylation") {
                                # Join this factor's CpG loadings to the CpG-to-Entrez mapping that
                                # was prepared once before parallel workers were launched.
                                mapped_loadings <- map_methylation_loadings_with_precomputed_mapping(
                                        cpg_loadings = background_i,
                                        methylation_entrez_mapping = methylation_entrez_mapping
                                )

                                # Run fgsea independently for each requested GO ontology so
                                # adjusted p-values are calculated within BP, MF, or CC rather
                                # than across a pooled collection of heterogeneous GO terms.
                                purrr::map_dfr(go_ontology, function(ontology_i) {
                                        run_gene_fgsea_bundle(
                                                mapped_loadings = mapped_loadings,
                                                OrgDb = OrgDb,
                                                ontology = ontology_i,
                                                qvalue_cutoff = qvalue_cutoff,
                                                fgsea_nproc = fgsea_nproc,
                                                go_pathways = go_pathways[[ontology_i]],
                                                go_descriptions = go_descriptions[[ontology_i]]
                                        )
                                })
                        } else if (view_i == "metabolomics") {
                                # Metabolomics enrichment remains categorical over-representation against Metabolon terms.
                                if (is.null(metabolon_annotation)) return(tibble())
                                ann <- clean_metabolon_annotation(metabolon_annotation)

                                run_categorical_enrichment(
                                        selected_features = selected_i$feature,
                                        background_features = background_i$feature,
                                        annotation = ann,
                                        feature_col = metabolomics_feature_col,
                                        term_cols = metabolon_term_cols
                                )
                        } else {
                                tibble()
                        }
                }, error = function(e) {
                        tibble(
                                database = paste0("ERROR_", view_i),
                                ID = NA_character_,
                                Description = conditionMessage(e),
                                pvalue = NA_real_,
                                p.adjust = NA_real_,
                                qvalue = NA_real_,
                                Count = NA_integer_,
                                GeneRatio = NA_character_
                        )
                })

                if (nrow(result) == 0) return(tibble())

                # fgsea results are labeled as "ranked" because they come from one full
                # signed loading vector. ORA results inherit the selected-feature direction
                # from the task table.
                if (!"direction" %in% names(result)) {
                        result <- result %>% mutate(direction = direction_i)
                }

                result %>%
                        mutate(
                                factor = factor_i,
                                view = view_i,
                                .before = 1
                        ) %>%
                        relocate(factor, view, direction)
        }, n_cores = n_cores)
}

# -----------------------------------------------------------------------------
# Cautious biological interpretation text# -----------------------------------------------------------------------------
# Cautious biological interpretation text
# -----------------------------------------------------------------------------

#' Summarize enrichment results into factor-level interpretation text.
#'
#' Converts significant enrichment terms for a single factor into cautious,
#' human-readable prose for inclusion in the report.
#'
#' @param enrichment_results Tibble produced by `run_all_enrichments()`.
#' @param factor_id Factor identifier to summarize.
#' @param fdr_cutoff FDR threshold for including enrichment terms in prose.
#' @param max_terms_per_view Maximum number of terms per view/direction to include.
#'
#' @return Character string containing the factor-level interpretation.
summarise_factor_interpretation <- function(enrichment_results,
		factor_id,
		fdr_cutoff = 0.10,
		max_terms_per_view = 3) {
	# Convert enriched terms into conservative prose for the report.
	er <- enrichment_results %>%
			filter(factor == factor_id, !is.na(p.adjust)) %>%
			filter(p.adjust < fdr_cutoff) %>%
			group_by(view, direction) %>%
			arrange(p.adjust, .by_group = TRUE) %>%
			slice_head(n = max_terms_per_view) %>%
			ungroup()
	
	if (nrow(er) == 0) {
		return("No enrichment terms passed the selected FDR threshold. Interpret this factor primarily from its top features.")
	}
	
	pieces <- er %>%
			mutate(term_label = paste0(
					Description, " [", database,
					", adj.P=", sprintf("%.4e", p.adjust), "]"
			)) %>%
			group_by(view, direction) %>%
			summarise(terms = paste(term_label, collapse = "; "), .groups = "drop") %>%
			mutate(sentence = ifelse(
					direction == "ranked",
					paste0("The ranked loadings in the ", view,
							" view show enrichment for: ", terms, "."),
					paste0("The ", direction, " loadings in the ", view,
							" view are enriched for: ", terms, ".")
			)) %>%
			pull(sentence)
	
	paste(
			c(
					"Plausible interpretation based on enrichment results:",
					pieces,
					"This should be treated as a hypothesis-generating summary rather than a causal conclusion."
			),
			collapse = "\n\n"
	)
}

# -----------------------------------------------------------------------------
# Report rendering
# -----------------------------------------------------------------------------

#' Wrap text for the base-R PDF report.
#'
#' This helper prepares long interpretation strings for drawing into a PDF with
#' base R graphics. It does not require Pandoc, LaTeX, rmarkdown, or knitr.
#'
#' @param x Character string to wrap.
#' @param width Approximate maximum number of characters per line.
#'
#' @return Character vector of wrapped lines.
wrap_pdf_text <- function(x, width = 95) {
	# Prepare long text for direct drawing into a base R PDF device.
	# Replace missing text with an empty string so text wrapping is stable.
	x <- ifelse(is.na(x), "", x)
	
	# Preserve paragraph breaks by wrapping each newline-separated paragraph.
	unlist(lapply(strsplit(x, "
									", fixed = TRUE)[[1]], function(z) {
						if (nchar(z) == 0) return("")
						strwrap(z, width = width)
					}), use.names = FALSE)
}

#' Open a blank page in the base-R PDF report.
#'
#' @param title Optional page title.
#' @param subtitle Optional subtitle printed under the title.
#'
#' @return Invisibly returns NULL.
new_pdf_page <- function(title = NULL, subtitle = NULL) {
	# Create a blank plotting canvas for one PDF page.
	# Initialize a blank page with normalized x/y coordinates from 0 to 1.
	graphics::plot.new()
	graphics::par(mar = c(0, 0, 0, 0))
	graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
	
	# Draw title text near the top-left corner.
	if (!is.null(title)) {
		graphics::text(0.04, 0.96, title, adj = c(0, 1), cex = 1.3, font = 2)
	}
	
	# Draw subtitle text, when supplied.
	if (!is.null(subtitle)) {
		graphics::text(0.04, 0.915, subtitle, adj = c(0, 1), cex = 0.85)
	}
	
	invisible(NULL)
}

#' Draw wrapped prose on the current PDF page.
#'
#' @param text Character string to draw.
#' @param x Left x-coordinate in normalized page coordinates.
#' @param y Starting y-coordinate in normalized page coordinates.
#' @param width Approximate wrapping width in characters.
#' @param cex Text size.
#' @param line_height Vertical spacing between lines.
#'
#' @return The y-coordinate immediately below the drawn text.
draw_wrapped_text <- function(text,
		x = 0.04,
		y = 0.88,
		width = 95,
		cex = 0.72,
		line_height = 0.026) {
	# Draw text line-by-line so long summaries fit on the page.
	# Wrap prose before drawing it line by line.
	lines <- wrap_pdf_text(text, width = width)
	
	# Draw each line and decrement the y-coordinate after each line.
	for (line in lines) {
		graphics::text(x, y, line, adj = c(0, 1), cex = cex)
		y <- y - line_height
	}
	
	y
}

#' Format probabilities for compact report display.
#'
#' @param x Numeric vector of probabilities.
#'
#' @return Character vector in scientific notation with five significant digits.
format_report_probability <- function(x) {
	# Preserve zero-length inputs. This is important when the formatter is used
	# inside dplyr pipelines that may operate on an empty enrichment subset.
	if (length(x) == 0L) return(character(0))

	# Convert once to numeric, then format the complete vector. Using vectorized
	# indexing avoids scalar `if` logic and therefore handles vectors of any
	# length safely, including missing values. Four digits after the decimal
	# point give five significant digits in the scientific-notation coefficient.
	x_num <- as.numeric(x)
	out <- rep("", length(x_num))
	keep <- !is.na(x_num)
	if (any(keep)) {
		out[keep] <- formatC(x_num[keep], format = "e", digits = 4)
	}
	out
}

#' Convert a data frame to a wrapped, fixed-width monospaced text table.
#'
#' Long cell contents are wrapped within their assigned column widths rather
#' than truncated. Each logical data row may therefore occupy multiple printed
#' lines, while the total table width remains bounded for landscape PDF output.
#'
#' @param df Data frame to format.
#' @param max_rows Maximum number of rows to print.
#' @param max_col_width Default maximum number of characters per column value.
#' @param col_widths Optional named numeric vector giving per-column character
#'   widths. Values in `col_widths` override `max_col_width` for matching columns.
#'
#' @return A list containing the formatted header and one character vector per
#'   logical data row.
format_pdf_table <- function(df, max_rows = 25, max_col_width = 14, col_widths = NULL) {
	# Return a clear placeholder if the input table is empty.
	if (is.null(df) || nrow(df) == 0) {
		return(list(header = "No rows to display.", rows = list()))
	}
	
	# Keep only the requested number of logical rows.
	df <- as.data.frame(head(df, max_rows), stringsAsFactors = FALSE)
	
	# Determine fixed character widths for all columns. Keeping the sum of these
	# widths bounded is what makes the table use the landscape page without
	# running past its right edge.
	widths <- rep(as.integer(max_col_width), ncol(df))
	names(widths) <- names(df)
	if (!is.null(col_widths)) {
		matched <- intersect(names(col_widths), names(widths))
		widths[matched] <- as.integer(col_widths[matched])
	}
	widths <- pmax(widths, nchar(names(df)), 4L)
	
	pad_cell <- function(x, width) {
		x <- ifelse(is.na(x), "", as.character(x))
		x <- substr(x, 1L, width)
		paste0(x, strrep(" ", max(0L, width - nchar(x))))
	}
	
	wrap_cell <- function(x, width) {
		x <- ifelse(is.na(x), "", as.character(x))
		if (!nzchar(x)) return("")
		wrapped <- strwrap(x, width = width, simplify = FALSE)[[1]]
		if (length(wrapped) == 0) "" else wrapped
	}
	
	# Build a compact two-line header.
	header <- paste(mapply(pad_cell, names(df), widths, USE.NAMES = FALSE), collapse = " ")
	separator <- paste(vapply(widths, function(w) strrep("-", w), character(1)), collapse = " ")
	
	# Format each logical row independently so wrapped cells stay aligned.
	rows <- lapply(seq_len(nrow(df)), function(i) {
		cells <- Map(wrap_cell, df[i, , drop = FALSE], widths)
		n_lines <- max(vapply(cells, length, integer(1)))
		vapply(seq_len(n_lines), function(j) {
			parts <- mapply(function(cell, width) {
				value <- if (j <= length(cell)) cell[[j]] else ""
				pad_cell(value, width)
			}, cells, widths, USE.NAMES = FALSE)
			paste(parts, collapse = " ")
		}, character(1))
	})
	
	list(header = c(header, separator), rows = rows)
}

#' Draw a data frame across one or more PDF pages.
#'
#' This base-R renderer wraps long table cells and paginates according to the
#' number of physical text lines required, rather than assuming that every
#' logical result row occupies one line.
#'
#' @param df Data frame to draw.
#' @param title Page title.
#' @param subtitle Optional page subtitle.
#' @param max_rows_per_page Maximum number of logical rows considered per page.
#' @param max_col_width Default maximum number of characters per table cell.
#' @param col_widths Optional named numeric vector giving per-column character
#'   widths. Use this to allocate landscape-page width among columns.
#'
#' @return Invisibly returns NULL.
draw_table_pages <- function(df,
		title,
		subtitle = NULL,
		max_rows_per_page = 25,
		max_col_width = 14,
		col_widths = NULL) {
	# Draw a one-page placeholder for empty tables.
	if (is.null(df) || nrow(df) == 0) {
		new_pdf_page(title = title, subtitle = subtitle)
		draw_wrapped_text("No rows to display.", y = 0.88)
		return(invisible(NULL))
	}
	
	# Format all logical rows first. A row can occupy multiple physical lines.
	formatted <- format_pdf_table(
			df,
			max_rows = nrow(df),
			max_col_width = max_col_width,
			col_widths = col_widths
	)
	
	# Pack complete logical rows onto pages. This avoids both clipping at the
	# bottom and the very sparse one-row-per-page behavior caused by long geneID
	# fields in the previous renderer.
	max_body_lines <- 31L
	pages <- list()
	current <- list()
	current_lines <- 0L
	for (row_lines in formatted$rows) {
		row_n <- length(row_lines)
		if (length(current) >= max_rows_per_page ||
				(current_lines > 0L && current_lines + row_n > max_body_lines)) {
			pages[[length(pages) + 1L]] <- current
			current <- list()
			current_lines <- 0L
		}
		current[[length(current) + 1L]] <- row_lines
		current_lines <- current_lines + row_n
	}
	if (length(current) > 0L) pages[[length(pages) + 1L]] <- current
	
	for (i in seq_along(pages)) {
		page_suffix <- if (length(pages) > 1) paste0(" page ", i, " of ", length(pages)) else NULL
		new_pdf_page(title = title, subtitle = paste(c(subtitle, page_suffix), collapse = ""))
		
		# Use a smaller monospaced font so the complete fixed-width table occupies
		# the available landscape width while retaining readable column alignment.
		y <- 0.88
		for (line in formatted$header) {
			graphics::text(0.025, y, line, adj = c(0, 1), cex = 0.43, family = "mono")
			y <- y - 0.023
		}
		for (row_lines in pages[[i]]) {
			for (line in row_lines) {
				graphics::text(0.025, y, line, adj = c(0, 1), cex = 0.43, family = "mono")
				y <- y - 0.023
			}
			y <- y - 0.004
		}
	}
	
	invisible(NULL)
}

#' Render the MOFA interpretation report using only base R graphics.
#'
#' This is the default, no-Pandoc PDF engine. It writes a PDF directly through
#' grDevices::pdf(), so it does not require Pandoc, LaTeX, rmarkdown, or knitr.
#'
#' @param results List returned by run_mofa_integrative_interpretation().
#' @param output_dir Directory where the PDF should be written.
#' @param output_file Name of the PDF file.
#' @param report_significance_cutoff Significance threshold used for report prose and for filtering enrichment rows shown in the PDF report. Rows are shown only when `p.adjust` is below this threshold.
#' @param top_enrichment_rows Number of enrichment rows to print per group.
#' @param include_top_features Logical. If `TRUE`, include factor-specific top
#'   loaded feature tables in the PDF report.
#'
#' @return Path to the written PDF file.
render_mofa_pdf_report_base <- function(results,
		output_dir = "mofa_integrative_report",
		output_file = "mofa_integrative_factor_report.pdf",
		report_significance_cutoff = 0.10,
		top_enrichment_rows = 40,
		include_top_features = FALSE) {
	# Render the portable no-Pandoc report by drawing pages directly to PDF.
	# Create output directory and output path.
	dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
	pdf_path <- file.path(output_dir, output_file)
	
	# Open the PDF device. This is the key step that avoids Pandoc/LaTeX.
	grDevices::pdf(pdf_path, width = 11, height = 8.5, onefile = TRUE)
	
	# Ensure the PDF file is closed properly even if an error occurs.
	on.exit(grDevices::dev.off(), add = TRUE)
	
	# Unpack result components for readability.
	loadings <- results$loadings
	selected_features <- results$selected_features
	enrichment_results <- results$enrichment_results
	top_features <- results$top_features
	interpretations <- results$interpretations
	factor_ids <- sort(unique(loadings$factor))
	
	# Title page.
	new_pdf_page(
			title = "MOFA Integrative Factor Interpretation Report",
			subtitle = paste0("Generated on ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
	)
	y <- draw_wrapped_text(
			paste(
					"This report summarizes MOFA feature loadings and view-specific enrichment analyses.",
					"Ranked fgsea views are labeled as ranked; ORA-based metabolomics results retain positive/negative labels.",
					"Interpretations are hypothesis-generating and should be manually reviewed.",
					sep = " "
			),
			y = 0.84,
			cex = 0.82
	)
	draw_wrapped_text(
			paste0("Report significance threshold for summary text and enrichment tables: ", report_significance_cutoff),
			y = y - 0.04,
			cex = 0.78
	)
	
	# Overview: number of features per view.
	overview_features <- loadings %>%
			dplyr::count(view, name = "n_features") %>%
			arrange(view)
	draw_table_pages(overview_features, title = "Overview: features by view", max_rows_per_page = 35)
	
	# Omit the selected-feature overview table from the PDF report.
	# The selected features are still written to selected_factor_features.xlsx.
	
	# Factor-specific sections.
	for (fac in factor_ids) {
		# Interpretation page.
		new_pdf_page(title = paste("Factor", fac), subtitle = "Summary interpretation")
		interp <- interpretations[[fac]]
		if (is.null(interp) || is.na(interp)) {
			interp <- "No interpretation text was generated for this factor."
		}
		draw_wrapped_text(interp, y = 0.88, cex = 0.72)
		
		# Factor-specific top features are optional because they can make the PDF long.
		if (isTRUE(include_top_features)) {
			tf <- top_features %>%
					filter(factor == fac) %>%
					arrange(view, direction, desc(abs(value)))
			draw_table_pages(
					tf,
					title = paste("Factor", fac, "top loaded features"),
					max_rows_per_page = 24,
					max_col_width = 24
			)
		}
		
		# Factor-specific enrichment results. Only terms significant by both adjusted
		# p-value and q-value are included in the PDF report. The full, unfiltered
		# enrichment table remains available in enrichment_results.xlsx.
		er <- enrichment_results %>%
				filter(factor == fac) %>%
				filter(!is.na(p.adjust)) %>%
				filter(p.adjust < report_significance_cutoff) %>%
				# Order each factor-view-direction group by increasing adjusted p-value.
				arrange(view, direction, p.adjust) %>%
				# Keep the PDF table focused on interpretable enrichment statistics. The
				# potentially very long geneID/leading-edge contents remain available in
				# enrichment_results.xlsx but are intentionally omitted from the PDF.
				select(any_of(c(
										"view", "direction", "database", "term", "Description", "GeneRatio",
										"BgRatio", "Count", "pvalue", "p.adjust"
								))) %>%
				group_by(view, direction, database) %>%
				slice_head(n = top_enrichment_rows) %>%
				ungroup() %>%
				# Re-establish the requested factor-view-direction significance order after
				# grouped row selection, then format probabilities only for display.
				arrange(view, direction, p.adjust) %>%
				mutate(across(any_of(c("pvalue", "p.adjust")),
								~ sprintf("%.4e", as.numeric(.x))))
		
		draw_table_pages(
				er,
				title = paste("Factor", fac, "enrichment results"),
				max_rows_per_page = 20,
				max_col_width = 10,
				col_widths = c(
						view = 12, direction = 9, database = 22, term = 14,
						Description = 70, GeneRatio = 9, BgRatio = 9, Count = 5,
						pvalue = 10, p.adjust = 10
				)
		)
	}
	
	invisible(pdf_path)
}

#' Write an optional R Markdown report template.
#'
#' This function is retained for users who choose report_engine =
#' "rmarkdown_pdf". That engine can produce a more polished PDF but requires
#' rmarkdown, Pandoc, and LaTeX.
#'
#' @param report_rmd_path Path where the .Rmd file should be written.
#'
#' @return Invisibly returns report_rmd_path.
write_report_rmd <- function(report_rmd_path) {
	# Build the optional R Markdown template as literal text.
	# Build the R Markdown report template as a character vector.
	rmd <- c(
			"---",
			"title: \"MOFA Integrative Factor Interpretation Report\"",
			"output:",
			"  pdf_document:",
			"    toc: true",
			"    toc_depth: 3",
			"    number_sections: true",
			"    latex_engine: xelatex",
			"params:",
			"  results_rds: null",
			"  significance_cutoff: 0.10",
			"  include_top_features: false",
			"---",
			"",
			"```{r setup, include=FALSE}",
			"knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)",
			"library(dplyr)",
			"library(tidyr)",
			"library(purrr)",
			"library(stringr)",
			"library(knitr)",
			"res <- readRDS(params$results_rds)",
			"loadings <- res$loadings",
			"selected_features <- res$selected_features",
			"enrichment_results <- res$enrichment_results",
			"top_features <- res$top_features",
			"interpretations <- res$interpretations",
			"factors <- sort(unique(loadings$factor))",
			"```",
			"",
			"# Overview",
			"",
			"This report summarizes feature loadings and enrichment analyses for each MOFA factor. Ranked fgsea views are reported using the label ranked; ORA-based metabolomics results retain positive/negative labels. Enrichment results are hypothesis-generating and should be manually reviewed.",
			"",
			"```{r overview-tables}",
			"loadings %>% count(view, name = 'n_features') %>% kable()",
			"```",
			"",
			"# Factor-level results",
			"",
			"```{r factor-sections, results='asis'}",
			"for (fac in factors) {",
			"  cat('\n\n## ', fac, '\n\n', sep = '')",
			"  if (fac %in% names(interpretations)) {",
			"    cat('### Summary interpretation\n\n')",
			"    cat(gsub('\n', '\n\n', interpretations[[fac]]), '\n\n')",
			"  }",
			"  if (isTRUE(params$include_top_features)) {",
			"    tf <- top_features %>% filter(factor == fac) %>% arrange(view, direction, desc(abs(value)))",
			"    if (nrow(tf) > 0) {",
			"      cat('### Top loaded features\n\n')",
			"      print(kable(tf, digits = 4))",
			"      cat('\n\n')",
			"    }",
			"  }",
			"  er <- enrichment_results %>% filter(factor == fac) %>% filter(!is.na(p.adjust)) %>% filter(p.adjust < params$significance_cutoff) %>% arrange(view, direction, p.adjust)",
			"  if (nrow(er) > 0) {",
			"    cat('### Enrichment results\n\n')",
			"    er2 <- er %>%",
			"      arrange(view, direction, p.adjust) %>%",
			"      mutate(across(any_of(c('pvalue', 'p.adjust')), ~ formatC(as.numeric(.x), format = 'e', digits = 4))) %>%",
			"      select(any_of(c('view', 'direction', 'database', 'term', 'Description', 'GeneRatio', 'BgRatio', 'Count', 'pvalue', 'p.adjust', 'Leading edge/members'))) %>%",
			"      group_by(view, direction, database) %>%",
			"      slice_head(n = 10) %>%",
			"      ungroup()",
			"    print(kable(er2, digits = 4))",
			"    cat('\n\n')",
			"  } else {",
			"    cat('No enrichment results were produced for this factor.\n\n')",
			"  }",
			"}",
			"```"
	)
	
	# Write the report template to disk.
	writeLines(rmd, report_rmd_path)
	invisible(report_rmd_path)
}

#' Render the MOFA interpretation report through rmarkdown.
#'
#' This optional engine produces a more polished PDF, but requires rmarkdown,
#' Pandoc, and LaTeX. Use report_engine = "base_pdf" to avoid those external
#' dependencies.
#'
#' @param results List returned by run_mofa_integrative_interpretation().
#' @param output_dir Directory where output files should be written.
#' @param output_file Name of the PDF file.
#' @param report_significance_cutoff Significance threshold passed into the R Markdown report.
#' @param include_top_features Logical. If `TRUE`, include factor-specific top
#'   loaded feature tables in the PDF report.
#'
#' @return Path to the written PDF file.
render_mofa_report_rmarkdown_pdf <- function(results,
		output_dir = "mofa_integrative_report",
		output_file = "mofa_integrative_factor_report.pdf",
		report_significance_cutoff = 0.10,
		include_top_features = FALSE) {
	# Render the optional polished PDF through rmarkdown.
	# rmarkdown requires Pandoc, and PDF rendering also requires LaTeX.
	require_namespace("rmarkdown", "rmarkdown PDF report rendering")
	
	# Create the output directory.
	dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
	
	# Save the full analysis results temporarily for use by the R Markdown
	# template. The user-facing RDS written by the main wrapper is condensed.
	results_rds <- file.path(output_dir, "mofa_integrative_results_report_tmp.rds")
	saveRDS(results, results_rds)
	on.exit(unlink(results_rds), add = TRUE)
	
	# Write the parameterized R Markdown template.
	report_rmd <- file.path(output_dir, "mofa_integrative_report.Rmd")
	write_report_rmd(report_rmd)
	
	# Render the final PDF through rmarkdown.
	rmarkdown::render(
			input = report_rmd,
			output_file = output_file,
			output_dir = output_dir,
			params = list(
					results_rds = normalizePath(results_rds, winslash = "/", mustWork = TRUE),
					significance_cutoff = report_significance_cutoff,
				include_top_features = include_top_features
			),
			envir = new.env(parent = globalenv()),
			quiet = TRUE
	)
	
	file.path(output_dir, output_file)
}

# -----------------------------------------------------------------------------
# End-to-end wrapper
# -----------------------------------------------------------------------------

#' Run an end-to-end integrative interpretation of MOFA factors.
#'
#' This is the main user-facing function for the script. It extracts feature
#' loadings from a fitted MOFA/MOFA2 object, selects high-loading features for
#' each factor, view, and loading direction, performs view-specific enrichment
#' analyses, uses one full signed-vector fgsea run per factor/view for ranked
#' expression, proteomics, and methylation enrichment, writes machine-readable
#' result tables, and optionally renders a PDF report.
#'
#' The function assumes that MOFA views are named consistently as any subset of
#' `"proteomics"`, `"methylation"`, `"metabolomics"`, and `"expression"`.
#' Proteomics features are assumed to be UniProt IDs, expression features are
#' assumed to be Entrez IDs or gene symbols, methylation features are assumed to
#' be Illumina CpG IDs that can be mapped to Entrez IDs by missMethyl, and
#' metabolomics features are matched to a Metabolon annotation table.
#'
#' @param mofa_obj A fitted MOFA/MOFA2 object or weights from `read_feature_weights()`.
#' @param metabolon_annotation Optional data frame containing Metabolon
#'   annotations. Required for metabolomics enrichment. The table should include
#'   the metabolite feature column specified by `metabolomics_feature_col` and
#'   pathway/category columns such as `SUPER_PATHWAY` and `SUB_PATHWAY`.
#' @param output_dir Character string giving the directory where result files
#'   and the report should be written.
#' @param views Character vector of MOFA view names to analyze. Unsupported view
#'   names are ignored with a warning. The execution block also accepts the
#'   convenience value `"all"`, which is expanded to all views in the loaded
#'   MOFA object before this function is called.
#' @param factors Factor names or indices; use `"all"` to analyze all factors.
#' @param selection_mode Character string specifying how high-loading features
#'   are selected. Options are `"top_n"`, `"zscore"`, and `"quantile"`.
#' @param top_n Integer. Number of positive and negative features selected per
#'   factor and view when `selection_mode = "top_n"`.
#' @param z_cutoff Numeric. Absolute z-score threshold used when
#'   `selection_mode = "zscore"`.
#' @param quantile_cutoff Numeric between 0 and 1. Absolute-loading quantile
#'   used when `selection_mode = "quantile"`.
#' @param min_features Integer. Minimum number of selected features required for
#'   a factor/view/direction group to be retained for enrichment.
#' @param top_feature_n Integer. Number of top-loaded features to include in the
#'   top-feature output table. These features are shown in the PDF only when
#'   `include_top_features_in_report = TRUE`.
#' @param metabolomics_feature_col Character string naming the column in
#'   `metabolon_annotation` that matches the metabolomics feature names in the
#'   MOFA object. Common choices are `"BIOCHEMICAL"` and `"chemical_name"`.
#' @param expression_id_type Character string specifying expression feature ID
#'   type. Options are `"auto"`, `"ENTREZID"`, and `"SYMBOL"`.
#' @param OrgDb Character string naming the Bioconductor organism annotation
#'   package used for gene/protein ID mapping, for example `"org.Hs.eg.db"`.
#' @param organism Character string specifying the organism name used by
#'   `ReactomePA::enrichPathway()`, for example `"human"`.
#' @param go_ontology Character vector specifying one or more GO ontologies used
#'   to build ranked gene sets for `fgsea`. Supported values are `"BP"`, `"MF"`,
#'   and `"CC"`; for example, `c("BP", "MF")`. Each ontology is analyzed in a
#'   separate fgsea run, and results are combined in the output tables.
#' @param methylation_array_type Character string specifying the Illumina array
#'   type used by missMethyl to map CpGs to Entrez IDs. Supported values in this
#'   script are `"EPIC"` and `"450K"`.
#' @param methylation_collection Retained for compatibility with older ORA-based
#'   methylation code paths; ranked methylation enrichment uses each ontology in `go_ontology`.
#' @param qvalue_cutoff Numeric adjusted p-value cutoff used for reported
#'   enrichment results. For fgsea, adjusted p-values are calculated separately
#'   within each requested GO ontology; the cutoff is also applied uniformly to
#'   metabolomics ORA results.
#' @param report_significance_cutoff Numeric significance threshold used when
#'   generating factor-level interpretation text and filtering enrichment rows
#'   in the PDF report. Rows are shown only when `p.adjust` is below this threshold.
#' @param metabolon_term_cols Character vector naming Metabolon annotation
#'   columns used for metabolomics categorical enrichment.
#' @param render_report Logical. If `TRUE`, render a PDF report after running
#'   the enrichment analyses.
#' @param include_top_features_in_report Logical. If `TRUE`, include factor-specific
#'   top loaded feature tables in the PDF report. Defaults to `FALSE` to keep
#'   the report focused on enrichment summaries.
#' @param save_loadings Logical. If `TRUE`, save information about features and 
#'   feature loadings in a number of Excel files. 
#' @param report_engine Character string specifying the report engine. Use
#'   `"base_pdf"` to generate a PDF directly with base R graphics without
#'   Pandoc or LaTeX. Use `"rmarkdown_pdf"` for a more polished PDF that
#'   requires rmarkdown, Pandoc, and LaTeX.
#' @param n_cores Number of task-level parallel workers for enrichment analyses.
#'   Ranked tasks are defined by factor and omics view; when multiple GO
#'   ontologies are requested, the ontology-specific fgsea runs are performed
#'   within that factor/view task. Metabolomics ORA tasks remain factor/view/
#'   direction specific. Use `n_cores = 1` for serial execution. On Windows,
#'   parallel task execution requires the optional `future` and `future.apply`
#'   packages.
#' @param fgsea_nproc Number of CPUs passed to `fgsea::fgsea()` inside each
#'   expression, proteomics, or methylation enrichment task. Keep this at `1`
#'   when `n_cores > 1` to avoid oversubscribing CPUs. 
#'
#' @return Invisibly returns the full in-memory results list used by the report
#'   renderer. The persisted RDS file contains only `enrichment_results`,
#'   `interpretations`, and `parameters`. Enrichment results are also written to
#'   an Excel workbook in `output_dir`.
#'
#' @examples
#' # mofa_obj <- readRDS("path/to/mofa_results_object.rds")
#' # metabolon_annot <- readr::read_tsv("path/to/metabolon_annotation.tsv")
#' # res <- run_mofa_integrative_interpretation(
#' #   mofa_obj = mofa_obj,
#' #   metabolon_annotation = metabolon_annot,
#' #   output_dir = "mofa_factor_interpretation",
#' #   metabolomics_feature_col = "BIOCHEMICAL",
#' #   expression_id_type = "auto",
#' #   go_ontology = c("BP", "MF"),
#' #   methylation_array_type = "EPIC",
#' #   render_report = TRUE,
#' #   include_top_features_in_report = FALSE,
#' #   report_engine = "base_pdf",
#' #   n_cores = 4,
#' #   fgsea_nproc = 1
#' # )
run_mofa_integrative_interpretation <- function(mofa_obj,
		metabolon_annotation = NULL,
		output_dir = "mofa_integrative_report",
		views = if (inherits(mofa_obj, "MofaFeatureWeights")) names(mofa_obj) else views_names(mofa_obj),
		factors = "all",
		selection_mode = c("top_n", "zscore", "quantile"),
		top_n = 100,
		z_cutoff = 2.5,
		quantile_cutoff = 0.95,
		min_features = 5,
		top_feature_n = 20,
		metabolomics_feature_col = "BIOCHEMICAL",
		expression_id_type = c("auto", "ENTREZID", "SYMBOL"),
		OrgDb = "org.Hs.eg.db",
		organism = "human",
		go_ontology = "BP",
		methylation_array_type = c("EPIC", "450K"),
		methylation_collection = "GO",
		qvalue_cutoff = 0.25,
		report_significance_cutoff = 0.05,
		metabolon_term_cols = c("SUPER_PATHWAY", "SUB_PATHWAY", "PARENT_CLASSIFICATION", "CLASSIFICATION"),
		render_report = TRUE,
		include_top_features_in_report = FALSE,
		save_loadings = FALSE,
		report_engine = c("base_pdf", "rmarkdown_pdf"),
		n_cores = 1L,
		fgsea_nproc = 1L) {
	# Validate user options before running the multi-step pipeline.
	selection_mode <- match.arg(selection_mode)
	expression_id_type <- match.arg(expression_id_type)
	methylation_array_type <- match.arg(methylation_array_type)
	go_ontology <- validate_go_ontologies(go_ontology)
	
	# Use the requested ontology codes in output filenames. For example,
	# c("BP", "MF") produces the suffix "BP_MF".
	go_ontology_label <- paste(go_ontology, collapse = "_")
	
	# Select the PDF rendering backend. The default base_pdf engine writes the
	# report directly with grDevices::pdf() and therefore does not need Pandoc.
	report_engine <- match.arg(report_engine)
	
	# Normalize parallelization parameters once at the top-level wrapper.
	n_cores <- normalize_n_cores(n_cores)
	fgsea_nproc <- normalize_n_cores(fgsea_nproc)
	
	message("Extracting MOFA loadings...")
	loadings <- extract_mofa_loadings(
			mofa_obj = mofa_obj,
			views = views,
			factors = factors
	)
	
	message("Selecting high-loading features...")
	selected_features <- select_factor_features(
			loadings = loadings,
			selection_mode = selection_mode,
			top_n = top_n,
			z_cutoff = z_cutoff,
			quantile_cutoff = quantile_cutoff,
			min_features = min_features
	)
	
	message("Creating top-feature tables...")
	top_features <- make_top_feature_table(
			loadings = loadings,
			n = top_feature_n,
			metabolon_annotation = metabolon_annotation,
			metabolomics_feature_col = metabolomics_feature_col
	)
	
	message("Running view-specific enrichment analyses...")
	enrichment_results <- run_all_enrichments(
			loadings = loadings,
			selected_features = selected_features,
			metabolon_annotation = metabolon_annotation,
			metabolomics_feature_col = metabolomics_feature_col,
			expression_id_type = expression_id_type,
			OrgDb = OrgDb,
			organism = organism,
			go_ontology = go_ontology,
			methylation_array_type = methylation_array_type,
			methylation_collection = methylation_collection,
			qvalue_cutoff = qvalue_cutoff,
			metabolon_term_cols = metabolon_term_cols,
			n_cores = n_cores,
			fgsea_nproc = fgsea_nproc
	)
	
	# Individual enrichment methods return different columns, and a run can
	# legitimately yield no rows at all. Establish the columns required by the
	# filter, consolidation, reports and export before referring to them.
	needed_columns <- list(factor = character(), view = character(),
			direction = character(), database = character(), ID = character(),
			term = character(), Description = character(), geneID = character(),
			selected_features_in_term = character(), p.adjust = numeric())
	for (column_name in names(needed_columns)) {
		if (!column_name %in% names(enrichment_results)) {
			enrichment_results[[column_name]] <- rep(NA, nrow(enrichment_results))
			storage.mode(enrichment_results[[column_name]]) <- typeof(needed_columns[[column_name]])
		}
	}
	if (nrow(enrichment_results) == 0L) {
		message("No enrichment results were returned; the report will contain no enrichment terms.")
	}

	# Apply the requested adjusted-p-value cutoff uniformly across enrichment
	# methods. fgsea applies this cutoff internally, whereas metabolomics ORA does
	# not, so filtering the combined results here ensures consistent behavior.
	enrichment_results <- enrichment_results %>%
			filter(is.na(qvalue_cutoff) | (!is.na(p.adjust) & p.adjust <= qvalue_cutoff))

	# Consolidate enrichment outputs from fgsea and ORA into a common schema.
	# Prefer the standardized columns populated by the enrichment helpers, while
	# retaining method-specific statistics that are not redundant.
	enrichment_results <- enrichment_results %>%
			mutate(
				database = as.character(database),
				term = dplyr::coalesce(as.character(ID), as.character(term)),
				Description = as.character(Description),
				`Leading edge/members` = dplyr::coalesce(
					as.character(geneID),
					as.character(selected_features_in_term)
				)
			) %>%
			select(
				-any_of(c(
					"term_type", "ID", "pathway", "term_background_n",
					"term_selected_n", "selected_features_in_term", "geneID",
					"pval", "padj", "qvalue", "size", "leadingEdge"
				))
			) %>%
			relocate(database, term, Description, .after = direction)

	message("Generating factor-level interpretation text...")
	factor_ids <- sort(unique(loadings$factor))
	interpretations <- setNames(
			map(factor_ids, ~ summarise_factor_interpretation(
							enrichment_results = enrichment_results,
							factor_id = .x,
							fdr_cutoff = report_significance_cutoff
					)),
			factor_ids
	)
	
	results <- list(
			loadings = loadings,
			selected_features = selected_features,
			top_features = top_features,
			enrichment_results = enrichment_results,
			interpretations = interpretations,
			parameters = list(
					selection_mode = selection_mode,
					top_n = top_n,
					z_cutoff = z_cutoff,
					quantile_cutoff = quantile_cutoff,
					min_features = min_features,
					metabolomics_feature_col = metabolomics_feature_col,
					expression_id_type = expression_id_type,
					OrgDb = OrgDb,
					organism = organism,
					go_ontology = go_ontology,
					methylation_array_type = methylation_array_type,
					methylation_collection = methylation_collection,
					qvalue_cutoff = qvalue_cutoff,
					report_significance_cutoff = report_significance_cutoff,
					include_top_features_in_report = include_top_features_in_report,
					n_cores = n_cores,
					fgsea_nproc = fgsea_nproc
			)
	)
	
	dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
	# Write machine-readable result tables as Excel workbooks using the xlsx package.
	require_namespace("xlsx", "writing Excel result files")

	# xlsx::write.xlsx() cannot write list columns directly. fgsea results can
	# contain list-valued columns (for example, leadingEdge), including empty
	# list elements. Convert list columns only in this temporary Excel-specific
	# copy, leaving enrichment_results and the saved RDS object unchanged.
	enrichment_results_xlsx <- enrichment_results %>%
			mutate(
					across(
							where(is.list),
							~ vapply(
									.x,
									function(x) {
										if (length(x) == 0 || all(is.na(x))) {
											return(NA_character_)
										}
										paste(x, collapse = " / ")
									},
									character(1)
							)
					)
			)

	# Write the enrichment workbook, then attach concise explanatory comments to
	# recognized header cells so users can inspect column definitions in Excel.
	enrichment_xlsx_path <- file.path(
			output_dir, paste0("enrichment_results_", go_ontology_label, ".xlsx")
	)
	xlsx::write.xlsx(
			as.data.frame(enrichment_results_xlsx),
			enrichment_xlsx_path,
			row.names = FALSE
	)

	# Define in-place help for the consolidated enrichment-result columns.
	header_comments <- c(
		factor = "MOFA factor for which the enrichment analysis was performed.",
		view = "MOFA data view from which the enrichment result was obtained.",
		direction = paste0(
			"'ranked' for fgsea analyses using the complete signed loading vector; ",
			"'positive' or 'negative' for ORA analyses of selected features."
		),
		database = "Gene-set, pathway, or annotation database used for enrichment analysis.",
		term = "Identifier of the enriched gene set, pathway, or annotation term.",
		Description = "Human-readable description of the enriched term.",
		GeneRatio = paste0(
			"For ORA, number of selected features in the term divided by the total ",
			"number of selected features; not applicable to fgsea."
		),
		BgRatio = paste0(
			"For ORA, number of background features in the term divided by the total ",
			"background universe; not applicable to fgsea."
		),
		Count = paste0(
			"For ORA, number of selected features belonging to the term; for fgsea, ",
			"size of the tested gene set in the ranked universe."
		),
		pvalue = "Nominal enrichment p-value before multiple-testing correction.",
		`p.adjust` = "Enrichment p-value adjusted for multiple testing.",
		`Leading edge/members` = paste0(
			"For fgsea, genes in the leading-edge subset; for ORA, selected factor ",
			"features belonging to the enriched term."
		),
		log2err = paste0(
			"fgsea estimate of uncertainty in the calculated p-value on a log2 scale; ",
			"applicable only to fgsea results."
		),
		ES = "fgsea enrichment score; applicable only to fgsea results.",
		NES = paste0(
			"fgsea normalized enrichment score. Positive and negative values indicate ",
			"enrichment toward the corresponding ends of the signed loading ranking."
		)
	)

	# Reopen the workbook and add comments only to columns that are actually present.
	# The xlsx package's createCellComment() helper creates its ClientAnchor at A1
	# before associating the comment with the supplied cell. Apache POI therefore
	# rejects the second comment as a duplicate A1 comment. Create the POI comment
	# directly instead, explicitly anchoring each comment at its own header cell.
	wb <- xlsx::loadWorkbook(enrichment_xlsx_path)
	sheet <- xlsx::getSheets(wb)[[1]]
	header_row <- xlsx::getRows(sheet, rowIndex = 1)
	if (length(header_row) != 1L) {
		stop("Could not uniquely identify Excel header row 1.", call. = FALSE)
	}
	header_row_poi <- header_row[[1]]

	# Create the workbook-level helper and sheet drawing once, then reuse them for
	# all comments. POI uses zero-based row and column coordinates.
	factory <- rJava::.jcall(
		wb,
		"Lorg/apache/poi/ss/usermodel/CreationHelper;",
		"getCreationHelper"
	)
	drawing <- rJava::.jcall(
		sheet,
		"Lorg/apache/poi/ss/usermodel/Drawing;",
		"createDrawingPatriarch"
	)

	for (i in seq_along(names(enrichment_results_xlsx))) {
		col_name <- names(enrichment_results_xlsx)[i]
		if (col_name %in% names(header_comments)) {
			# Retrieve the existing header cell from row 1.
			header_cell <- rJava::.jcall(
				header_row_poi,
				"Lorg/apache/poi/ss/usermodel/Cell;",
				"getCell",
				as.integer(i - 1L)
			)
			if (is.null(header_cell)) {
				stop("Could not locate Excel header cell for column '", col_name,
						"' (column ", i, ").", call. = FALSE)
			}

			# Build a unique comment anchor whose top-left corner is the current
			# header cell. The bottom-right corner controls the default comment-box
			# size; it does not change which cell owns the comment.
			anchor <- rJava::.jcall(
				factory,
				"Lorg/apache/poi/ss/usermodel/ClientAnchor;",
				"createClientAnchor"
			)
			rJava::.jcall(anchor, "V", "setCol1", as.integer(i - 1L))
			rJava::.jcall(anchor, "V", "setCol2", as.integer(i + 2L))
			rJava::.jcall(anchor, "V", "setRow1", as.integer(0L))
			rJava::.jcall(anchor, "V", "setRow2", as.integer(4L))

			comment <- rJava::.jcall(
				drawing,
				"Lorg/apache/poi/ss/usermodel/Comment;",
				"createCellComment",
				anchor
			)
			rich_text <- rJava::.jcall(
				factory,
				"Lorg/apache/poi/ss/usermodel/RichTextString;",
				"createRichTextString",
				as.character(header_comments[[col_name]])
			)
			rJava::.jcall(comment, "V", "setString", rich_text)
			rJava::.jcall(comment, "V", "setAuthor", "MOFA factor interpretation")
			rJava::.jcall(comment, "V", "setVisible", FALSE)
			rJava::.jcall(header_cell, "V", "setCellComment", comment)
		}
	}
	xlsx::saveWorkbook(wb, enrichment_xlsx_path)
	if(save_loadings){
		xlsx::write.xlsx(as.data.frame(loadings), file.path(output_dir, "all_mofa_loadings.xlsx"), row.names = FALSE)
		xlsx::write.xlsx(as.data.frame(selected_features), file.path(output_dir, "selected_factor_features.xlsx"), row.names = FALSE)
		xlsx::write.xlsx(as.data.frame(top_features), file.path(output_dir, "top_factor_features.xlsx"), row.names = FALSE)
	}
	
	if (render_report) {
		# Render the final factor-by-factor PDF report using the selected engine.
		if (report_engine == "base_pdf") {
			# Portable option: no Pandoc, no LaTeX, and no rmarkdown dependency.
			message("Rendering PDF report with base R graphics...")
			report_path <- render_mofa_pdf_report_base(
					results = results,
					output_dir = output_dir,
					output_file = paste0("mofa_integrative_factor_report_", go_ontology_label, ".pdf"),
					report_significance_cutoff = report_significance_cutoff,
					include_top_features = include_top_features_in_report
			)
		} else {
			# Polished option: requires rmarkdown, Pandoc, and LaTeX.
			message("Rendering PDF report with rmarkdown...")
			report_path <- render_mofa_report_rmarkdown_pdf(
					results = results,
					output_dir = output_dir,
					output_file = paste0("mofa_integrative_factor_report_", go_ontology_label, ".pdf"),
					report_significance_cutoff = report_significance_cutoff,
					include_top_features = include_top_features_in_report
			)
		}
		
		results$report_path <- report_path
		message("Report written to: ", report_path)
	}

	# Persist enrichment results as an R object.
	condensed_results <- results[c("enrichment_results", "interpretations", "parameters")]
	saveRDS(
			condensed_results,
			file.path(output_dir, paste0("mofa_integrative_results_", go_ontology_label, ".rds"))
	)
	
	invisible(results)
}

# -----------------------------------------------------------------------------
# Run pipeline
# -----------------------------------------------------------------------------

# Load user-configurable run settings from the companion parameter file.
# Both supported execution modes use source(..., chdir = TRUE), so the current
# working directory is the directory containing this script while it executes.
source("mofa_factors_interpretation_parameters.R", local = TRUE)

# Load packages required by the configured analysis.
library(MOFA2)
library(org.Hs.eg.db)
library(clusterProfiler)
library(fgsea)
library(missMethyl)
library(rmarkdown)

# Validate the required MOFA results filename before loading the model.
if (is.null(mofa_res_fname) || length(mofa_res_fname) != 1L ||
		is.na(mofa_res_fname) || !nzchar(mofa_res_fname)) {
	stop("mofa_res_fname must specify the MOFA results file.", call. = FALSE)
}
if (!file.exists(mofa_res_fname)) {
	stop("MOFA results file does not exist: ", mofa_res_fname, call. = FALSE)
}

input_ext <- tolower(tools::file_ext(mofa_res_fname))
if (input_ext == "hdf5") {
	mofa_obj <- MOFA2::load_model(mofa_res_fname)
	available_views <- views_names(mofa_obj)
} else if (input_ext %in% c("rds", "xlsx")) {
	mofa_obj <- read_feature_weights(mofa_res_fname)
	available_views <- names(mofa_obj)
} else {
	stop("mofa_res_fname must be a MOFA .hdf5 model or a feature-weights .rds or .xlsx file.", call. = FALSE)
}

# The parameter-file convenience value views = "all" means every view present
# in the loaded MOFA object. Otherwise use the requested view vector unchanged.
if (length(views) == 1L && identical(tolower(as.character(views)), "all")) {
	views_to_analyze <- available_views
} else {
	views_to_analyze <- views
}

# A Metabolon annotation file is required when the MOFA object contains a
# metabolomics view. For studies without metabolomics, metab_ann_fn may be NULL.
if ("metabolomics" %in% available_views) {
	if (is.null(metab_ann_fn) || length(metab_ann_fn) != 1L ||
			is.na(metab_ann_fn) || !nzchar(metab_ann_fn)) {
		stop(
			"metab_ann_fn must be specified because the MOFA object contains a ",
			"metabolomics view.",
			call. = FALSE
		)
	}
	if (!file.exists(metab_ann_fn)) {
		stop("Metabolon annotation file does not exist: ", metab_ann_fn, call. = FALSE)
	}
	metabolon_annot <- readr::read_csv(metab_ann_fn, show_col_types = FALSE)
} else {
	metabolon_annot <- NULL
}

# If no parent output directory is specified, place the results directory next
# to the MOFA results file. The analysis itself writes into the standard
# mofa_factor_interpretation subdirectory.
if (is.null(output_dir)) {
	output_dir <- dirname(normalizePath(mofa_res_fname, winslash = "/", mustWork = TRUE))
}
results_dir <- file.path(output_dir, "mofa_factor_interpretation")

res <- run_mofa_integrative_interpretation(
		mofa_obj = mofa_obj,
		metabolon_annotation = metabolon_annot,
		output_dir = results_dir,
		views = views_to_analyze,
		factors = factors,
		selection_mode = selection_mode,
		top_n = top_n,
		z_cutoff = z_cutoff,
		quantile_cutoff = quantile_cutoff,
		min_features = 5,
		metabolomics_feature_col = "BIOCHEMICAL",
		expression_id_type = "auto",
		OrgDb = "org.Hs.eg.db",
		organism = "human",
		go_ontology = go_ontology,
		methylation_array_type = "EPIC",
		methylation_collection = "GO",
		qvalue_cutoff = qvalue_cutoff,
		report_significance_cutoff = report_significance_cutoff,
		render_report = render_report,
		report_engine = "base_pdf",
		n_cores = n_cores,
		fgsea_nproc = 1
)

# Important output files (for go_ontology = c("BP", "MF")):
#   mofa_integrative_factor_report_BP_MF.pdf
#   enrichment_results_BP_MF.xlsx
#   mofa_integrative_results_BP_MF.rds
#   
# To generate the files below, set the argument `save_loading` to TRUE when 
# calling run_mofa_integrative_interpretation().
#   top_factor_features.xlsx
#   selected_factor_features.xlsx
#	all_mofa_loadings.xlsx

