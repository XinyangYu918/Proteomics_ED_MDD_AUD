#!/usr/bin/env Rscript

# Primary PWAS: Rscript case_control_pwas.R --exclude-haemolysis

# ESTRA: AN and BN

project_dir <- Sys.getenv("PROTEOMICS_PROJECT", unset = getwd())

command_line_args <- commandArgs(trailingOnly = TRUE)
exclude_haemolysis <- "--exclude-haemolysis" %in% command_line_args
haemolysis_ids <- if (exclude_haemolysis) readLines("config/private/ESTRA_haemolysis_ids.txt", warn = FALSE) else character()

if (!requireNamespace("limma", quietly = TRUE)) {
  stop("The limma package is required.")
}

protein_file <- file.path(
  project_dir,
  "raw_data/Estra",
  "ESTRA_protein_DataMat_WR_Estra_2025-03-23_22h32m_PSC2.csv"
)
covariate_file <- file.path(
  project_dir,
  "raw_data/Estra/ESTRA_covariates.csv"
)
output_dir <- if (exclude_haemolysis) {
  file.path(project_dir, "Results/estra_pwas_limma_haemolysis_excluded")
} else {
  file.path(project_dir, "Results/estra_pwas_limma_primary")
}
figure_dir <- file.path(output_dir, "figures")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

protein_data <- read.csv(
  protein_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
covariates <- read.csv(
  covariate_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_covariates <- c("PSC2", "group", "age")
if (!all(required_covariates %in% names(covariates))) {
  stop("Required covariate columns are missing.")
}
if (!"PSC2" %in% names(protein_data)) {
  stop("PSC2 is missing from the protein data.")
}
if (anyDuplicated(protein_data$PSC2) || anyDuplicated(covariates$PSC2)) {
  stop("Duplicate participant IDs detected.")
}
if (!setequal(protein_data$PSC2, covariates$PSC2)) {
  stop("Participant IDs do not match between files.")
}

protein_ids <- setdiff(names(protein_data), "PSC2")
if (!all(vapply(protein_data[protein_ids], is.numeric, logical(1)))) {
  stop("All protein columns must be numeric.")
}

# Align covariates to the protein matrix without changing participant order.
covariates <- covariates[
  match(protein_data$PSC2, covariates$PSC2),
  required_covariates
]
dat <- cbind(
  protein_data,
  covariates[setdiff(required_covariates, "PSC2")]
)
dat$age_years <- dat$age / 365.25

if (anyNA(dat[c(protein_ids, "group", "age_years")])) {
  stop("Missing protein, diagnosis, or age values detected.")
}

excluded_samples <- dat[
  toupper(dat$PSC2) %in% toupper(haemolysis_ids),
  c("PSC2", "group", "age", "age_years"),
  drop = FALSE
]
if (exclude_haemolysis) {
  if (nrow(excluded_samples) != length(haemolysis_ids)) {
    stop("Not all requested haemolysis sample IDs were matched.")
  }
  dat <- dat[
    !toupper(dat$PSC2) %in% toupper(haemolysis_ids),
    ,
    drop = FALSE
  ]
  write.csv(
    excluded_samples,
    file.path(output_dir, "ESTRA_excluded_haemolysis_samples.csv"),
    row.names = FALSE
  )
}

run_limma_contrast <- function(diagnosis) {
  analysis_data <- dat[
    dat$group %in% c("control", diagnosis),
    ,
    drop = FALSE
  ]
  analysis_data$group <- factor(
    analysis_data$group,
    levels = c("control", diagnosis)
  )

  design <- model.matrix( ~ group + age, data = analysis_data)
  diagnosis_term <- paste0("group", diagnosis)

  if (qr(design)$rank != ncol(design)) {
    stop("Design matrix is not full rank for ", diagnosis, " vs HC.")
  }

  abundance <- t(as.matrix(analysis_data[protein_ids]))
  storage.mode(abundance) <- "double"
  colnames(abundance) <- analysis_data$PSC2

  fit <- limma::lmFit(abundance, design)
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  result <- limma::topTable(
    fit,
    coef = diagnosis_term,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )
  result$protein <- rownames(result)
  rownames(result) <- NULL

  case_index <- analysis_data$group == diagnosis
  control_index <- analysis_data$group == "control"
  protein_sd <- apply(abundance, 1, sd)
  matrix_order <- match(result$protein, rownames(abundance))

  output <- data.frame(
    protein = result$protein,
    contrast = paste0(diagnosis, "_vs_HC"),
    beta = result$logFC,
    log2FC = result$logFC,
    fold_change = 2^result$logFC,
    standardized_beta = result$logFC / protein_sd[result$protein],
    moderated_t = result$t,
    p_value = result$P.Value,
    FDR_BH = result$adj.P.Val,
    Bonferroni = p.adjust(result$P.Value, method = "bonferroni"),
    B_statistic = result$B,
    average_abundance = result$AveExpr,
    n = nrow(analysis_data),
    n_case = sum(case_index),
    n_control = sum(control_index),
    mean_case = rowMeans(
      abundance[, case_index, drop = FALSE]
    )[matrix_order],
    mean_control = rowMeans(
      abundance[, control_index, drop = FALSE]
    )[matrix_order],
    stringsAsFactors = FALSE
  )
  output$unadjusted_mean_difference <-
    output$mean_case - output$mean_control
  output <- output[order(output$p_value), ]
  rownames(output) <- NULL

  write.csv(
    output,
    file.path(
      output_dir,
      paste0("ESTRA_", diagnosis, "_vs_HC_age_adjusted_limma_PWAS.csv")
    ),
    row.names = FALSE
  )

  list(
    results = output,
    fit = fit,
    design = design,
    data = analysis_data
  )
}

plot_volcano <- function(results, diagnosis, common_limits = NULL) {
  colors <- c(
    "Not significant" = "#B3B3B3",
    "FDR < 0.05" = "#E69F00",
    "Bonferroni < 0.05" = "#D55E00"
  )
  significance <- rep("Not significant", nrow(results))
  significance[results$FDR_BH < 0.05] <- "FDR < 0.05"
  significance[results$Bonferroni < 0.05] <- "Bonferroni < 0.05"

  plot_arguments <- list(
    x = results$log2FC,
    y = -log10(pmax(results$p_value, .Machine$double.xmin)),
    pch = 19,
    cex = 0.85,
    col = colors[significance],
    xlab = expression("Adjusted log"[2] * " fold change"),
    ylab = expression(-log[10](italic(P))),
    main = paste0(diagnosis, " vs HC"),
    las = 1,
    bty = "l"
  )
  if (!is.null(common_limits)) {
    plot_arguments$xlim <- common_limits$x
    plot_arguments$ylim <- common_limits$y
  }
  do.call(plot, plot_arguments)

  abline(v = 0, lty = 3, col = "#555555")
  abline(
    h = -log10(0.05 / nrow(results)),
    lty = 2,
    col = "#D55E00"
  )

  label_rows <- which(results$Bonferroni < 0.05)
  if (length(label_rows) == 0) {
    label_rows <- seq_len(min(5, nrow(results)))
  } else {
    label_rows <- head(label_rows, 10)
  }
  text(
    results$log2FC[label_rows],
    -log10(results$p_value[label_rows]),
    labels = results$protein[label_rows],
    pos = ifelse(results$log2FC[label_rows] >= 0, 4, 2),
    offset = 0.35,
    cex = 0.65,
    xpd = TRUE
  )
  legend(
    "topright",
    legend = names(colors),
    col = colors,
    pch = 19,
    bty = "n",
    cex = 0.75
  )
}

diagnoses <- c("AN", "BN")
analyses <- setNames(lapply(diagnoses, run_limma_contrast), diagnoses)

all_results <- lapply(analyses, `[[`, "results")
common_x <- max(abs(unlist(lapply(all_results, `[[`, "log2FC"))))
common_y <- max(
  unlist(lapply(all_results, function(x) {
    -log10(pmax(x$p_value, .Machine$double.xmin))
  }))
)
common_limits <- list(
  x = c(-common_x, common_x),
  y = c(0, common_y * 1.08)
)

for (diagnosis in diagnoses) {
  pdf(
    file.path(
      figure_dir,
      paste0("ESTRA_", diagnosis, "_vs_HC_age_adjusted_volcano.pdf")
    ),
    width = 7,
    height = 6,
    useDingbats = FALSE
  )
  par(mar = c(5, 5, 3, 1) + 0.1)
  plot_volcano(analyses[[diagnosis]]$results, diagnosis)
  dev.off()
}

pdf(
  file.path(
    figure_dir,
    "ESTRA_AN_BN_vs_HC_age_adjusted_volcano_combined.pdf"
  ),
  width = 12,
  height = 5.5,
  useDingbats = FALSE
)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1) + 0.1)
for (diagnosis in diagnoses) {
  plot_volcano(
    analyses[[diagnosis]]$results,
    diagnosis,
    common_limits
  )
}
dev.off()

summary_table <- do.call(rbind, lapply(diagnoses, function(diagnosis) {
  result <- analyses[[diagnosis]]$results
  data.frame(
    contrast = paste0(diagnosis, "_vs_HC"),
    model = "protein ~ diagnosis + age_years",
    n_case = unique(result$n_case),
    n_control = unique(result$n_control),
    proteins_tested = nrow(result),
    nominal_p_lt_0_05 = sum(result$p_value < 0.05),
    FDR_BH_lt_0_05 = sum(result$FDR_BH < 0.05),
    Bonferroni_lt_0_05 = sum(result$Bonferroni < 0.05),
    top_protein = result$protein[1],
    top_log2FC = result$log2FC[1],
    top_fold_change = result$fold_change[1],
    top_p_value = result$p_value[1],
    top_FDR_BH = result$FDR_BH[1],
    stringsAsFactors = FALSE
  )
}))
write.csv(
  summary_table,
  file.path(output_dir, "ESTRA_age_adjusted_limma_PWAS_summary.csv"),
  row.names = FALSE
)

age_summary <- do.call(rbind, lapply(
  split(dat$age_years, dat$group),
  function(x) {
    data.frame(
      n = length(x),
      mean_age_years = mean(x),
      sd_age_years = sd(x),
      min_age_years = min(x),
      max_age_years = max(x)
    )
  }
))
age_summary$group <- rownames(age_summary)
rownames(age_summary) <- NULL
age_summary <- age_summary[, c("group", setdiff(names(age_summary), "group"))]
write.csv(
  age_summary,
  file.path(output_dir, "ESTRA_age_summary_by_group.csv"),
  row.names = FALSE
)

sink(file.path(output_dir, "ESTRA_age_adjusted_limma_PWAS_QC.txt"))
cat("ESTRA primary age-adjusted limma PWAS\n")
cat("====================================\n\n")
cat("Protein file:", protein_file, "\n")
cat("Covariate file:", covariate_file, "\n")
cat("Haemolysis exclusions applied:", exclude_haemolysis, "\n")
if (exclude_haemolysis) {
  cat(
    "Excluded IDs:",
    paste(excluded_samples$PSC2, collapse = ", "),
    "\n"
  )
}
cat("Participants:", nrow(dat), "\n")
cat("Proteins:", length(protein_ids), "\n")
cat("Missing protein values:", sum(is.na(dat[protein_ids])), "\n")
cat("Missing age values:", sum(is.na(dat$age_years)), "\n")
cat("Age conversion: age_years = age / 365.25\n")
cat("Model: protein abundance ~ diagnosis + age_years\n")
cat("Reference group: control\n")
cat("Empirical Bayes: eBayes(trend = TRUE, robust = TRUE)\n")
cat("Multiple testing: BH-FDR and Bonferroni per contrast\n\n")
cat("Group counts:\n")
print(table(dat$group))
cat("\nAge summary:\n")
print(age_summary)
for (diagnosis in diagnoses) {
  cat("\n", diagnosis, " design coefficients:\n", sep = "")
  print(colnames(analyses[[diagnosis]]$design))
  cat("Design rank:", qr(analyses[[diagnosis]]$design)$rank,
      "of", ncol(analyses[[diagnosis]]$design), "\n")
}
cat("\nAnalysis summary:\n")
print(summary_table)
cat("\nSession information:\n")
print(sessionInfo())
sink()

print(summary_table)

# STRATIFY: MDD and AUD

# Limma protein-wide association analysis in STRATIFY.
# Comparisons:
#   1. MDD vs healthy controls
#   2. AUD vs healthy controls
# Model:
#   protein abundance ~ diagnosis + age (years) + sex + site
#
# Separate models are used for the two contrasts so each analysis contains
# only the relevant cases and shared healthy controls. limma empirical-Bayes
# moderation is applied across the 303 proteins within each contrast.

project_dir <- Sys.getenv("PROTEOMICS_PROJECT", unset = getwd())
local_library <- file.path(project_dir, ".r-library")
.libPaths(c(local_library, .libPaths()))

command_line_args <- commandArgs(trailingOnly = TRUE)
exclude_haemolysis <- "--exclude-haemolysis" %in% command_line_args
haemolysis_ids <- if (exclude_haemolysis) readLines("config/private/STRATIFY_haemolysis_ids.txt", warn = FALSE) else character()

if (!requireNamespace("limma", quietly = TRUE)) {
  stop(
    "The limma package is not installed. Expected project library: ",
    local_library
  )
}

protein_file <- file.path(
  project_dir,
  "raw_data/Stratify",
  "STRATIFY_protein_DataMat_WR_Stratify_2025-03-23_22h45m_PSC2.csv"
)
covariate_file <- file.path(
  project_dir,
  "raw_data/Stratify/STRATIFY_all_covariates.csv"
)
output_dir <- if (exclude_haemolysis) {
  file.path(
    project_dir,
    "Results/stratify_pwas_limma_haemolysis_excluded"
  )
} else {
  file.path(project_dir, "Results/stratify_pwas_limma")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

protein_data <- read.csv(
  protein_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
covariates <- read.csv(
  covariate_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_covariates <- c("PSC2", "group", "sex", "site", "age")
if (!all(required_covariates %in% names(covariates))) {
  stop("Required covariates are missing.")
}
if (!"PSC2" %in% names(protein_data)) {
  stop("PSC2 participant ID column is missing from protein data.")
}
if (anyDuplicated(protein_data$PSC2) || anyDuplicated(covariates$PSC2)) {
  stop("Duplicate PSC2 participant IDs detected.")
}
if (!setequal(protein_data$PSC2, covariates$PSC2)) {
  stop("Participant IDs do not match between the two files.")
}

protein_ids <- setdiff(names(protein_data), "PSC2")
if (!all(vapply(protein_data[protein_ids], is.numeric, logical(1)))) {
  stop("All protein columns must be numeric.")
}

# Preserve the participant order in the protein matrix.
covariates <- covariates[
  match(protein_data$PSC2, covariates$PSC2),
  required_covariates
]
dat <- cbind(protein_data, covariates[setdiff(required_covariates, "PSC2")])
dat$age_years <- dat$age / 365.25

if (anyNA(dat[c(protein_ids, "group", "sex", "site", "age_years")])) {
  stop("Missing protein or covariate values detected.")
}

excluded_samples <- dat[
  toupper(dat$PSC2) %in% toupper(haemolysis_ids),
  c("PSC2", "group", "sex", "site", "age", "age_years"),
  drop = FALSE
]
if (exclude_haemolysis) {
  if (nrow(excluded_samples) != length(haemolysis_ids)) {
    stop("Not all requested haemolysis sample IDs were matched.")
  }
  dat <- dat[
    !toupper(dat$PSC2) %in% toupper(haemolysis_ids),
    ,
    drop = FALSE
  ]
  write.csv(
    excluded_samples,
    file.path(output_dir, "STRATIFY_excluded_haemolysis_samples.csv"),
    row.names = FALSE
  )
}

run_limma_contrast <- function(diagnosis) {
  analysis_data <- dat[
    dat$group %in% c("control", diagnosis),
    ,
    drop = FALSE
  ]
  analysis_data$group <- factor(
    analysis_data$group,
    levels = c("control", diagnosis)
  )
  analysis_data$sex <- factor(analysis_data$sex, levels = c("F", "M"))
  analysis_data$site <- factor(
    analysis_data$site,
    levels = sort(unique(analysis_data$site))
  )

  # R treatment contrasts explicitly produce diagnosis, male, site 4, and
  # site 9 dummy variables, with control, female, and site 1 as references.
  design <- model.matrix(
    ~ group + age_years + sex + site,
    data = analysis_data
  )
  diagnosis_term <- paste0("group", diagnosis)

  if (qr(design)$rank != ncol(design)) {
    stop("Design matrix is not full rank for ", diagnosis, " vs HC.")
  }
  if (!diagnosis_term %in% colnames(design)) {
    stop("Diagnosis coefficient missing for ", diagnosis, " vs HC.")
  }

  # limma expects features in rows and participants in columns.
  abundance_matrix <- t(as.matrix(analysis_data[protein_ids]))
  storage.mode(abundance_matrix) <- "double"
  colnames(abundance_matrix) <- analysis_data$PSC2

  fit <- limma::lmFit(abundance_matrix, design)
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  result <- limma::topTable(
    fit,
    coef = diagnosis_term,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )

  result$protein <- rownames(result)
  rownames(result) <- NULL

  case_index <- analysis_data$group == diagnosis
  control_index <- analysis_data$group == "control"
  protein_sd <- apply(abundance_matrix, 1, sd)

  output <- data.frame(
    protein = result$protein,
    contrast = paste0(diagnosis, "_vs_HC"),
    beta = result$logFC,
    log2FC = result$logFC,
    fold_change = 2^result$logFC,
    standardized_beta = result$logFC / protein_sd[result$protein],
    moderated_t = result$t,
    p_value = result$P.Value,
    FDR_BH = result$adj.P.Val,
    Bonferroni = p.adjust(result$P.Value, method = "bonferroni"),
    B_statistic = result$B,
    average_abundance = result$AveExpr,
    n = nrow(analysis_data),
    n_case = sum(case_index),
    n_control = sum(control_index),
    mean_case = rowMeans(abundance_matrix[, case_index, drop = FALSE]),
    mean_control = rowMeans(abundance_matrix[, control_index, drop = FALSE]),
    unadjusted_mean_difference =
      rowMeans(abundance_matrix[, case_index, drop = FALSE]) -
      rowMeans(abundance_matrix[, control_index, drop = FALSE]),
    stringsAsFactors = FALSE
  )

  # rowMeans above follow the original matrix order; align them to topTable.
  matrix_order <- match(output$protein, rownames(abundance_matrix))
  output$mean_case <- rowMeans(
    abundance_matrix[, case_index, drop = FALSE]
  )[matrix_order]
  output$mean_control <- rowMeans(
    abundance_matrix[, control_index, drop = FALSE]
  )[matrix_order]
  output$unadjusted_mean_difference <-
    output$mean_case - output$mean_control

  output <- output[order(output$p_value), ]
  rownames(output) <- NULL

  write.csv(
    output,
    file.path(
      output_dir,
      paste0("STRATIFY_", diagnosis, "_vs_HC_limma_PWAS.csv")
    ),
    row.names = FALSE
  )

  design_info <- data.frame(
    coefficient = colnames(design),
    reference_or_interpretation = c(
      "Intercept: control, female, site 1 at age 0",
      paste0(diagnosis, " minus control"),
      "Change per year of age",
      "Male minus female",
      paste0("Site ", levels(analysis_data$site)[2], " minus site 1"),
      paste0("Site ", levels(analysis_data$site)[3], " minus site 1")
    ),
    stringsAsFactors = FALSE
  )
  write.csv(
    design_info,
    file.path(
      output_dir,
      paste0("STRATIFY_", diagnosis, "_vs_HC_design_matrix_terms.csv")
    ),
    row.names = FALSE
  )

  list(
    results = output,
    fit = fit,
    design = design,
    analysis_data = analysis_data
  )
}

plot_volcano <- function(results, diagnosis) {
  pdf(
    file.path(
      output_dir,
      paste0("STRATIFY_", diagnosis, "_vs_HC_limma_volcano.pdf")
    ),
    width = 7,
    height = 6
  )
  on.exit(dev.off(), add = TRUE)

  significance <- ifelse(
    results$Bonferroni < 0.05,
    "Bonferroni",
    ifelse(results$FDR_BH < 0.05, "FDR", "Not significant")
  )
  colors <- c(
    "Not significant" = "#969696",
    "FDR" = "#E69F00",
    "Bonferroni" = "#D73027"
  )

  plot(
    results$log2FC,
    -log10(results$p_value),
    pch = 19,
    col = colors[significance],
    xlab = expression("Adjusted log"[2] * " fold change"),
    ylab = expression(-log[10](italic(P))),
    main = paste0("STRATIFY limma: ", diagnosis, " vs HC"),
    las = 1
  )
  abline(h = -log10(0.05 / nrow(results)), lty = 2, col = "#D73027")
  abline(v = 0, lty = 3, col = "#555555")

  labels <- which(results$Bonferroni < 0.05)
  if (length(labels) == 0) {
    labels <- seq_len(min(5, nrow(results)))
  }
  text(
    results$log2FC[labels],
    -log10(results$p_value[labels]),
    labels = results$protein[labels],
    pos = ifelse(results$log2FC[labels] >= 0, 4, 2),
    cex = 0.62,
    xpd = TRUE
  )
  legend(
    "topright",
    legend = names(colors),
    col = colors,
    pch = 19,
    bty = "n",
    cex = 0.8
  )
}

diagnoses <- c("MDD", "AUD")
analyses <- setNames(lapply(diagnoses, run_limma_contrast), diagnoses)
invisible(lapply(diagnoses, function(diagnosis) {
  plot_volcano(analyses[[diagnosis]]$results, diagnosis)
}))

summary_table <- do.call(rbind, lapply(diagnoses, function(diagnosis) {
  result <- analyses[[diagnosis]]$results
  data.frame(
    contrast = paste0(diagnosis, "_vs_HC"),
    n_case = unique(result$n_case),
    n_control = unique(result$n_control),
    proteins_tested = nrow(result),
    nominal_p_lt_0_05 = sum(result$p_value < 0.05),
    FDR_BH_lt_0_05 = sum(result$FDR_BH < 0.05),
    Bonferroni_lt_0_05 = sum(result$Bonferroni < 0.05),
    top_protein = result$protein[1],
    top_beta = result$beta[1],
    top_standardized_beta = result$standardized_beta[1],
    top_p_value = result$p_value[1],
    top_FDR_BH = result$FDR_BH[1],
    stringsAsFactors = FALSE
  )
}))

write.csv(
  summary_table,
  file.path(output_dir, "STRATIFY_limma_PWAS_analysis_summary.csv"),
  row.names = FALSE
)

# Confirm that limma and ordinary least squares estimate the same diagnosis
# coefficients. Empirical Bayes changes inference, not fitted coefficients.
lm_comparison <- do.call(rbind, lapply(diagnoses, function(diagnosis) {
  old_file <- file.path(
    project_dir,
    "Results/stratify_pwas",
    paste0("STRATIFY_", diagnosis, "_vs_HC_PWAS.csv")
  )
  if (!file.exists(old_file)) {
    return(NULL)
  }
  old <- read.csv(old_file, check.names = FALSE)
  new <- analyses[[diagnosis]]$results
  matched <- match(new$protein, old$protein)
  differences <- new$beta - old$beta[matched]
  data.frame(
    contrast = paste0(diagnosis, "_vs_HC"),
    maximum_absolute_beta_difference = max(abs(differences)),
    beta_correlation = cor(new$beta, old$beta[matched]),
    stringsAsFactors = FALSE
  )
}))
if (!is.null(lm_comparison)) {
  write.csv(
    lm_comparison,
    file.path(output_dir, "STRATIFY_limma_vs_lm_beta_check.csv"),
    row.names = FALSE
  )
}

sink(file.path(output_dir, "STRATIFY_limma_PWAS_QC_and_session_info.txt"))
cat("STRATIFY limma protein-wide association analysis\n")
cat("================================================\n\n")
cat("limma version:", as.character(utils::packageVersion("limma")), "\n")
cat("Protein file:", protein_file, "\n")
cat("Covariate file:", covariate_file, "\n")
cat("Haemolysis exclusions applied:", exclude_haemolysis, "\n")
if (exclude_haemolysis) {
  cat(
    "Excluded IDs:",
    paste(excluded_samples$PSC2, collapse = ", "),
    "\n"
  )
}
cat("Proteins:", length(protein_ids), "\n")
cat("Age conversion: age_years = age / 365.25\n")
cat("Model: abundance ~ diagnosis + age_years + sex + site\n")
cat("Reference levels: control, female, site 1\n")
cat("Empirical Bayes: eBayes(trend = TRUE, robust = TRUE)\n")
cat("Multiple testing: BH-FDR and Bonferroni, separately per contrast\n\n")

for (diagnosis in diagnoses) {
  analysis <- analyses[[diagnosis]]
  cat(diagnosis, "vs HC\n")
  cat("Participants:", nrow(analysis$analysis_data), "\n")
  cat("Design rank:", qr(analysis$design)$rank, "of",
      ncol(analysis$design), "\n")
  cat("Design coefficients:",
      paste(colnames(analysis$design), collapse = ", "), "\n\n")
}

cat("Analysis summary:\n")
print(summary_table)
if (!is.null(lm_comparison)) {
  cat("\nLimma versus ordinary-lm coefficient check:\n")
  print(lm_comparison)
}
cat("\nSession information:\n")
print(sessionInfo())
sink()

print(summary_table)
if (!is.null(lm_comparison)) {
  print(lm_comparison)
}
