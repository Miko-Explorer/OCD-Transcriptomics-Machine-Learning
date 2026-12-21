required_packages <- c("edgeR", "limma", "statmod")
missing_packages <- required_packages[!vapply(
  required_packages, requireNamespace, logical(1), quietly = TRUE
)]
if (length(missing_packages)) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "),
       ". Install with BiocManager::install(c('edgeR', 'limma', 'statmod')).")
}
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
})

# Part A - Data preparation ----------------------------------------------------

# Set this to the uploaded filename if Posit Cloud shows a different name.
input_filename <- "GSE328351_gene_counts_all_samples.csv"

# Posit Cloud uses the current project directory. Also support the original
# LE4 Hackathon project layout without changing the working directory.
roots <- c(getwd(), file.path(getwd(), "LE4 Hackathon"))
candidate_paths <- unlist(lapply(roots, function(root) {
  file.path(root, c(input_filename, file.path("Dataset", input_filename)))
}), use.names = FALSE)
candidate_roots <- rep(roots, each = 2L)
input_index <- which(file.exists(candidate_paths) & !dir.exists(candidate_paths))

if (!length(input_index)) {
  stop("Input missing. Upload ", input_filename,
       " to the project root or its Dataset folder. ",
       "Check the uploaded filename. Current folder: ", getwd())
}
project_root <- candidate_roots[input_index[1L]]
input_path <- candidate_paths[input_index[1L]]
output_root <- file.path(project_root, "Dashboard Data", "transcriptomics")
cat("Input dataset: ", input_path, "\n", sep = "")
cat("Dashboard output: ", output_root, "\n", sep = "")

raw <- read.csv(input_path, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = "character", row.names = NULL,
                na.strings = c("", "NA"))
expected_samples <- c("DLPFC_OCD_01", "DLPFC_OCD_02",
                      "DLPFC_OCD_03_A", "DLPFC_OCD_03_B",
                      "DLPFC_CTRL_01", "DLPFC_CTRL_02_A",
                      "DLPFC_CTRL_02_B", "DLPFC_CTRL_03",
                      "DLPFC_CTRL_04_A", "DLPFC_CTRL_04_B")
stopifnot(nrow(raw) > 0L, ncol(raw) == 11L,
          !anyDuplicated(names(raw)[-1L]),
          setequal(names(raw)[-1L], expected_samples))

gene_ids <- raw[[1L]]
stopifnot(!anyNA(gene_ids), all(nzchar(gene_ids)), !anyDuplicated(gene_ids),
          all(grepl("^ENSG[0-9]+(\\.[0-9]+)?(_PAR_Y)?$", gene_ids)))
count_text <- as.matrix(raw[, expected_samples, drop = FALSE])
stopifnot(!anyNA(count_text), all(grepl("^[0-9]+$", count_text)))
counts <- matrix(as.numeric(count_text), nrow = nrow(raw),
                 dimnames = list(gene_ids, expected_samples))
stopifnot(all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)), all(colSums(counts) > 0))
rm(raw, count_text)

# The sample labels agree with biohackathon_DRAFT.ipynb and the count CSV.
# A/B suffixes identify repeated observations, not verified technical replicates.
participant_id <- sub("_[AB]$", "", colnames(counts))
diagnosis_of <- function(ids) {
  stopifnot(all(grepl("^DLPFC_(OCD|CTRL)_[0-9]{2}(_[AB])?$", ids)))
  factor(ifelse(grepl("^DLPFC_OCD_", ids), "OCD", "CTRL"),
         levels = c("CTRL", "OCD"))
}

repeated <- names(which(table(participant_id) == 2L))
stopifnot(length(unique(participant_id)) == 7L,
          setequal(repeated, c("DLPFC_OCD_03", "DLPFC_CTRL_02", "DLPFC_CTRL_04")),
          all(table(participant_id) %in% c(1L, 2L)))
for (id in repeated) {
  stopifnot(setequal(colnames(counts)[participant_id == id],
                     paste0(id, c("_A", "_B"))))
}

collapsed_counts <- t(rowsum(t(counts), participant_id, reorder = FALSE))
stopifnot(identical(rownames(collapsed_counts), rownames(counts)),
          ncol(collapsed_counts) == 7L, ncol(counts) == 10L,
          all(rowSums(collapsed_counts) == rowSums(counts)),
          sum(collapsed_counts) == sum(counts))
collapsed_group <- diagnosis_of(colnames(collapsed_counts))
separate_group <- diagnosis_of(colnames(counts))
stopifnot(all(as.integer(table(collapsed_group)) == c(4L, 3L)),
          all(as.integer(table(separate_group)) == c(6L, 4L)))

group_summary <- function(mat) {
  ids <- sub("_[AB]$", "", colnames(mat))
  group <- diagnosis_of(colnames(mat))
  group_names <- c("OCD", "CTRL")
  data.frame(
    group = group_names,
    n_participants = unname(vapply(group_names, function(g)
      length(unique(ids[group == g])), integer(1))),
    n_profiles = unname(vapply(group_names, function(g)
      sum(group == g), integer(1))),
    stringsAsFactors = FALSE
  )
}

cat("Part A: ", nrow(counts), " unique genes; 10 samples; 7 participants.\n", sep = "")
cat("Raw sample totals:\n")
print(data.frame(sample = names(colSums(counts)),
                 total_counts = unname(colSums(counts))), row.names = FALSE)
cat("Collapsed group counts:\n")
print(group_summary(collapsed_counts), row.names = FALSE)
cat("Separate group counts:\n")
print(group_summary(counts), row.names = FALSE)
cat("Count preservation: PASS. Replicate type unverified.\n")

# Part B - Shared filtering, TMM, limma-voom and participant-aware DGE -----------

# Filter only once at participant level. Both models test precisely these IDs.
filter_dge <- DGEList(counts = collapsed_counts, group = collapsed_group)
keep <- filterByExpr(filter_dge, group = collapsed_group)
stopifnot(length(keep) == nrow(counts), !anyNA(keep), any(keep))
tested_ids <- rownames(counts)[keep]
cat("Part B: ", length(tested_ids), " shared tested genes out of ",
    nrow(counts), ".\n", sep = "")
rm(filter_dge)

rules <- data.frame(fdr_threshold = 0.05, abs_log2fc_threshold = 1,
                    contrast = "OCD - CTRL", stringsAsFactors = FALSE)

analyze_expression <- function(mat, approach) {
  group <- diagnosis_of(colnames(mat))
  block <- factor(sub("_[AB]$", "", colnames(mat)))
  stopifnot(nlevels(block) == 7L)
  
  # No intercept: explicit OCD minus CTRL contrast.
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  rownames(design) <- colnames(mat)
  stopifnot(identical(colnames(design), c("CTRL", "OCD")),
            qr(design)$rank == ncol(design),
            all(rowSums(design) == 1),
            all(design[group == "OCD", "OCD"] == 1),
            all(design[group == "CTRL", "CTRL"] == 1))
  contrast_matrix <- makeContrasts(OCD - CTRL, levels = design)
  stopifnot(all(as.numeric(contrast_matrix) == c(-1, 1)))
  
  # Recalculate effective library sizes separately after the common filter.
  dge <- DGEList(counts = mat[tested_ids, , drop = FALSE], group = group)
  dge <- calcNormFactors(dge, method = "TMM")
  stopifnot(identical(rownames(dge$counts), tested_ids),
            all(is.finite(dge$samples$norm.factors)),
            all(dge$samples$norm.factors > 0),
            all(dge$samples$lib.size > 0))
  v <- voom(dge, design, plot = FALSE)
  
  rho <- NA_real_
  if (approach == "separate") {
    # First correlation estimate, update voom weights; second estimate,
    # update weights again using the final correlation before fitting.
    for (pass in seq_len(2L)) {
      rho <- duplicateCorrelation(v, design, block = block)$consensus.correlation
      stopifnot(length(rho) == 1L, is.finite(rho), abs(rho) < 1)
      cat("Separate correlation pass ", pass, ": ", format(rho, digits = 8),
          "\n", sep = "")
      v <- voom(dge, design, block = block, correlation = rho, plot = FALSE)
    }
    model <- lmFit(v, design, block = block, correlation = rho)
  } else {
    model <- lmFit(v, design)
  }
  # Validate fold-change direction from the independently named coefficients.
  expected_fc <- model$coefficients[, "OCD"] - model$coefficients[, "CTRL"]
  fit <- eBayes(contrasts.fit(model, contrast_matrix), robust = TRUE)
  log2fc <- as.numeric(fit$coefficients[, 1L])
  stopifnot(identical(rownames(fit$coefficients), tested_ids),
            isTRUE(all.equal(log2fc, as.numeric(expected_fc), tolerance = 1e-10)),
            identical(rownames(v$E), tested_ids),
            identical(colnames(v$E), colnames(mat)),
            all(is.finite(v$E)), all(is.finite(v$weights)),
            all(v$weights > 0))
  p_value <- as.numeric(fit$p.value[, 1L])
  fdr <- p.adjust(p_value, method = "BH")
  stopifnot(all(is.finite(log2fc)), all(is.finite(p_value)),
            all(p_value >= 0 & p_value <= 1),
            all(is.finite(fdr)), all(fdr >= 0 & fdr <= 1))
  
  # Part C - Expression, DE results and deterministic significant-gene ranks ---
  # Arithmetic mean TMM CPM by active profile. Collapsed gives equal participant
  # weight; separate gives equal sample weight (A/B donors contribute twice).
  # The participant-aware statistical model above is distinct from these means.
  normalized_cpm <- cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)
  stopifnot(identical(rownames(normalized_cpm), tested_ids),
            all(is.finite(normalized_cpm)), all(normalized_cpm >= 0))
  genes <- data.frame(
    gene_id = tested_ids,
    mean_cpm_ocd = rowMeans(normalized_cpm[, group == "OCD", drop = FALSE]),
    mean_cpm_ctrl = rowMeans(normalized_cpm[, group == "CTRL", drop = FALSE]),
    mean_log2_cpm = as.numeric(fit$Amean), # limma AveExpr, not log2(mean CPM)
    log2fc = log2fc,
    p_value = p_value,
    fdr = fdr,
    significance = "Not significant",
    significant_rank = NA_integer_,
    stringsAsFactors = FALSE, row.names = NULL
  )
  significant <- genes$fdr < rules$fdr_threshold &
    abs(genes$log2fc) >= rules$abs_log2fc_threshold
  genes$significance[significant & genes$log2fc > 0] <- "Upregulated"
  genes$significance[significant & genes$log2fc < 0] <- "Downregulated"
  sig_indices <- which(significant)
  sig_order <- sig_indices[order(genes$fdr[sig_indices],
                                 genes$p_value[sig_indices],
                                 -abs(genes$log2fc[sig_indices]),
                                 genes$gene_id[sig_indices], method = "radix")]
  genes$significant_rank[sig_order] <- seq_along(sig_order)
  
  stopifnot(identical(genes$gene_id, tested_ids), !anyDuplicated(genes$gene_id),
            all(is.finite(as.matrix(genes[, 2:7]))),
            isTRUE(all.equal(genes$mean_log2_cpm, rowMeans(v$E),
                             tolerance = 1e-10, check.attributes = FALSE)),
            all((genes$significance != "Not significant") == significant),
            all(genes$log2fc[genes$significance == "Upregulated"] > 0),
            all(genes$log2fc[genes$significance == "Downregulated"] < 0),
            all(is.na(genes$significant_rank[!significant])),
            identical(genes$significant_rank[sig_order], seq_along(sig_order)),
            isTRUE(all.equal(genes$fdr, p.adjust(genes$p_value, method = "BH"))))
  
  # Dashboard expression rankings are obtained by sorting mean_cpm_ocd or
  # mean_cpm_ctrl, independently of significant_rank. Volcano: log2fc, p/fdr.
  # MA: limma AveExpr (mean_log2_cpm), log2fc. Overlap: IDs with significance.
  # Heatmap means give every participant equal weight in both approaches.
  donor_ids <- levels(block)
  donor_log2 <- vapply(donor_ids, function(id)
    rowMeans(v$E[, block == id, drop = FALSE]), numeric(nrow(v$E)))
  rownames(donor_log2) <- tested_ids
  colnames(donor_log2) <- donor_ids
  donor_group <- diagnosis_of(donor_ids)
  stopifnot(all(as.integer(table(donor_group)) == c(4L, 3L)))
  diagnosis_log2 <- cbind(
    OCD = rowMeans(donor_log2[, donor_group == "OCD", drop = FALSE]),
    CTRL = rowMeans(donor_log2[, donor_group == "CTRL", drop = FALSE])
  )
  rownames(diagnosis_log2) <- tested_ids
  stopifnot(all(is.finite(diagnosis_log2)))
  list(genes = genes, groups = group_summary(mat), group_log2 = diagnosis_log2,
       rho = rho)
}

results <- list(collapsed = analyze_expression(collapsed_counts, "collapsed"),
                separate = analyze_expression(counts, "separate"))
stopifnot(identical(results$collapsed$genes$gene_id, results$separate$genes$gene_id),
          identical(results$collapsed$groups$n_participants, c(3L, 4L)),
          identical(results$separate$groups$n_participants, c(3L, 4L)),
          identical(results$collapsed$groups$n_profiles, c(3L, 4L)),
          identical(results$separate$groups$n_profiles, c(4L, 6L)))
sig_ids <- lapply(results, function(x)
  x$genes$gene_id[x$genes$significance != "Not significant"])
cat("Part C: significant-gene overlap = ",
    length(intersect(sig_ids$collapsed, sig_ids$separate)), ".\n", sep = "")

# Part D - Module and pathway expression heatmaps ------------------------------

empty_heatmap <- function() {
  data.frame(set_type = character(), set_name = character(),
             group = character(), mean_log2_cpm = numeric(),
             mapped_genes = integer(), coverage = numeric(),
             stringsAsFactors = FALSE)
}

# Frozen reference/membership.csv from OCD_Transcriptomics.zip:
# kind, term, set_size, mapped, symbol, gene_id
# set_size is the full set size, including unmapped members. The reference was
# prefiltered using the same participant-level expression universe. Reapply the
# coverage/minimum criteria to retained IDs; never use significance as a filter.
membership_paths <- c(
  file.path(project_root, "reference", "membership.csv"),
  file.path(project_root, "membership.csv"),
  file.path(project_root, "OCD_Transcriptomics", "reference", "membership.csv")
)
archive_path <- file.path(project_root, "OCD_Transcriptomics.zip")
read_membership <- function() {
  available <- membership_paths[file.exists(membership_paths)]
  if (length(available)) {
    return(read.csv(available[1L], stringsAsFactors = FALSE, check.names = FALSE,
                    fileEncoding = "UTF-8"))
  }
  if (file.exists(archive_path)) {
    members <- unzip(archive_path, list = TRUE)$Name
    if ("reference/membership.csv" %in% members) {
      con <- unz(archive_path, "reference/membership.csv", open = "rt",
                 encoding = "UTF-8")
      on.exit(close(con), add = TRUE)
      return(read.csv(con, stringsAsFactors = FALSE, check.names = FALSE))
    }
  }
  NULL
}

reference_data <- tryCatch(read_membership(), error = function(e) {
  cat("Heatmap reference unavailable: ", conditionMessage(e), "\n", sep = "")
  NULL
})

prepare_sets <- function(membership) {
  required <- c("kind", "term", "set_size", "mapped", "symbol", "gene_id")
  stopifnot(all(required %in% names(membership)), nrow(membership) > 0L)
  membership <- membership[, required, drop = FALSE]
  stopifnot(!anyNA(membership), all(membership$kind %in% c("module", "pathway")),
            all(nzchar(membership$symbol)), all(nzchar(membership$term)),
            all(nzchar(membership$gene_id)),
            is.numeric(membership$set_size), is.numeric(membership$mapped),
            all(is.finite(membership$set_size)), all(is.finite(membership$mapped)),
            all(membership$set_size > 0), all(membership$mapped > 0),
            all(membership$set_size == floor(membership$set_size)),
            all(membership$mapped == floor(membership$mapped)),
            all(membership$mapped <= membership$set_size),
            all(grepl("\\(human\\)$", membership$term[membership$kind == "module"])),
            all(grepl("R-HSA-", membership$term[membership$kind == "pathway"], fixed = TRUE)),
            !anyDuplicated(membership[c("kind", "term", "gene_id")]),
            !anyDuplicated(membership[c("kind", "term", "symbol")]))
  mapping <- unique(membership[c("symbol", "gene_id")])
  stopifnot(!anyDuplicated(mapping$symbol), !anyDuplicated(mapping$gene_id))
  
  # Validate denominators and one row per mapped gene in each frozen set.
  indices <- split(seq_len(nrow(membership)),
                   interaction(membership$kind, membership$term, drop = TRUE))
  eligible <- lapply(indices, function(index) {
    x <- membership[index, , drop = FALSE]
    stopifnot(length(unique(x$kind)) == 1L, length(unique(x$term)) == 1L,
              length(unique(x$set_size)) == 1L, length(unique(x$mapped)) == 1L,
              nrow(x) == x$mapped[1L])
    ids <- intersect(x$gene_id, tested_ids)
    mapped <- length(ids)
    coverage <- mapped / x$set_size[1L]
    min_genes <- if (x$kind[1L] == "module") 5L else 10L
    if (coverage < 0.5 || mapped < min_genes) return(NULL)
    list(set_type = if (x$kind[1L] == "module") "Module" else "Pathway",
         set_name = x$term[1L], gene_ids = ids,
         mapped_genes = mapped, coverage = coverage)
  })
  Filter(Negate(is.null), eligible)
}

reference_status <- "Membership or annotation unavailable"
sets <- list()
if (!is.null(reference_data)) {
  invalid_reference <- FALSE
  sets <- tryCatch(prepare_sets(reference_data), error = function(e) {
    invalid_reference <<- TRUE
    cat("Heatmap reference failed verification: ", conditionMessage(e), "\n", sep = "")
    list()
  })
  if (!invalid_reference) {
    reference_status <- if (length(sets)) "Verified frozen membership loaded" else
      "Verified reference loaded; no sets met coverage/minimum criteria"
  }
}
if (identical(reference_status, "Membership or annotation unavailable")) {
  cat("Part D unavailable: upload verified membership.csv or the original ",
      "OCD_Transcriptomics.zip. Heatmap CSVs will contain headers only. ",
      "This does not indicate zero significant genes.\n", sep = "")
} else {
  cat("Part D: ", reference_status, "; ", length(sets), " eligible sets.\n", sep = "")
}

make_heatmap <- function(group_log2) {
  if (!length(sets)) return(empty_heatmap())
  rows <- lapply(sets, function(s) {
    stopifnot(all(s$gene_ids %in% rownames(group_log2)),
              length(s$gene_ids) == s$mapped_genes)
    set_expression <- group_log2[s$gene_ids, c("OCD", "CTRL"), drop = FALSE]
    values <- colMeans(set_expression)
    stopifnot(isTRUE(all.equal(as.numeric(values),
                               as.numeric(colSums(set_expression) / s$mapped_genes),
                               tolerance = 1e-12)))
    data.frame(set_type = s$set_type, set_name = s$set_name,
               group = c("OCD", "CTRL"), mean_log2_cpm = as.numeric(values),
               mapped_genes = s$mapped_genes, coverage = s$coverage,
               stringsAsFactors = FALSE)
  })
  heat <- do.call(rbind, rows)
  heat <- heat[order(heat$set_type, heat$set_name, match(heat$group, c("OCD", "CTRL")),
                     method = "radix"), , drop = FALSE]
  rownames(heat) <- NULL
  stopifnot(nrow(heat) == 2L * length(sets),
            !anyDuplicated(heat[c("set_type", "set_name", "group")]),
            all(heat$group %in% c("OCD", "CTRL")),
            all(is.finite(heat$mean_log2_cpm)),
            all(heat$coverage >= 0.5 & heat$coverage <= 1),
            all(heat$mapped_genes[heat$set_type == "Module"] >= 5L),
            all(heat$mapped_genes[heat$set_type == "Pathway"] >= 10L))
  heat
}
for (approach in names(results)) {
  results[[approach]]$heatmap <- make_heatmap(results[[approach]]$group_log2)
}
heatmap_keys <- c("set_type", "set_name", "group", "mapped_genes", "coverage")
stopifnot(identical(results$collapsed$heatmap[heatmap_keys],
                    results$separate$heatmap[heatmap_keys]))

# Export - exactly four dashboard files per approach ---------------------------

schemas <- list(
  groups.csv = c("group", "n_participants", "n_profiles"),
  gene_results.csv = c("gene_id", "mean_cpm_ocd", "mean_cpm_ctrl", "mean_log2_cpm",
                       "log2fc", "p_value", "fdr", "significance", "significant_rank"),
  rules.csv = c("fdr_threshold", "abs_log2fc_threshold", "contrast"),
  heatmap.csv = c("set_type", "set_name", "group", "mean_log2_cpm",
                  "mapped_genes", "coverage")
)

write_dashboard_csv <- function(data, path, schema) {
  stopifnot(identical(names(data), schema))
  # Serialize numeric doubles at 17 significant digits for round-trip precision;
  # leave missing significant ranks empty. Quote text only.
  quote_cols <- which(vapply(data, is.character, logical(1)))
  export <- data
  for (nm in names(data)) {
    if (is.numeric(data[[nm]])) {
      export[[nm]] <- ifelse(is.na(data[[nm]]), NA_character_,
                             sprintf("%.17g", data[[nm]]))
    }
  }
  write.table(export, file = path, sep = ",", row.names = FALSE,
              col.names = TRUE, na = "", quote = quote_cols, qmethod = "double",
              fileEncoding = "UTF-8")
  
  # Verify the written schema, row count, text fields and numeric round-trip.
  readback <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = "character", na.strings = "",
                       fileEncoding = "UTF-8")
  stopifnot(identical(names(readback), schema), nrow(readback) == nrow(data))
  for (nm in names(data)) {
    if (is.numeric(data[[nm]])) {
      stopifnot(isTRUE(all.equal(as.numeric(readback[[nm]]),
                                 as.numeric(data[[nm]]), tolerance = 1e-14)))
    } else {
      stopifnot(identical(readback[[nm]], as.character(data[[nm]])))
    }
  }
}

for (approach in names(results)) {
  result <- results[[approach]]
  folder <- file.path(output_root, approach)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  exports <- list(groups.csv = result$groups,
                  gene_results.csv = result$genes,
                  rules.csv = rules,
                  heatmap.csv = result$heatmap)
  for (filename in names(exports)) {
    write_dashboard_csv(exports[[filename]], file.path(folder, filename),
                        schemas[[filename]])
  }
  cat("\n", approach, ": ", sum(result$groups$n_participants), " participants, ",
      sum(result$groups$n_profiles), " profiles, ", nrow(result$genes),
      " tested genes, ", sum(result$genes$significance != "Not significant"),
      " significant (", sum(result$genes$significance == "Upregulated"),
      " up, ", sum(result$genes$significance == "Downregulated"), " down).\n",
      sep = "")
  cat("Heatmap rows: ", nrow(result$heatmap), ". Four CSVs exported and checked.\n",
      sep = "")
}
cat("\nExport location: ", output_root, "\n", sep = "")
cat("Thresholds: FDR < 0.05 and abs(log2FC) >= 1; positive log2FC = higher in OCD.\n")
cat("Expression ranking uses mean CPM; differential rankings use FDR and p-value.\n")
cat("Heatmap status: ", reference_status, ". Heatmaps show expression, not enrichment.\n",
    sep = "")
cat("Limitations: 3 OCD and 4 controls; missing covariates; repeated-sample type ",
    "unverified. Exploratory results, not clinical evidence.\n", sep = "")