#!/usr/bin/env Rscript

# GO, Human Protein Atlas and STRING analyses of PWAS hits.
args <- commandArgs(trailingOnly = TRUE)
analysis <- if (length(args)) args[1L] else "all"
if (length(args) > 1L || !analysis %in% c("all", "go", "annotation", "network")) {
  stop("Usage: Rscript enrichment.R [all|go|annotation|network]")
}

# GO enrichment

if (analysis %in% c("all", "go")) {
  suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
  })

  api_url <- "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
  curl <- Sys.which("curl")
  stopifnot(nzchar(curl))

  disorders <- data.table(
    phenotype = c("MDD", "AUD", "AN", "BN"),
    cohort = c("STRATIFY", "STRATIFY", "ESTRA", "ESTRA")
  )
  analyses <- disorders[rep(seq_len(nrow(disorders)), each = 3L)]
  analyses[, direction := rep(c("All", "Positive (higher in cases)", "Negative (lower in cases)"),
                               times = nrow(disorders))]
  analyses[, folder := file.path("Results", paste0(tolower(cohort), "_enrichment_haemolysis_excluded"))]
  analyses[, suffix := fcase(
    direction == "Positive (higher in cases)", "_upregulated_FDR_proteins.txt",
    direction == "Negative (lower in cases)", "_downregulated_FDR_proteins.txt",
    cohort == "STRATIFY", "_FDR_hits.txt",
    default = "_FDR_hit_proteins.txt"
  )]
  analyses[, query_file := file.path(folder, paste0(cohort, "_", phenotype, suffix))]
  analyses[, background_file := file.path(folder, paste0(cohort, "_measured_protein_background.txt"))]

  read_ids <- function(path) {
    ids <- unique(trimws(readLines(path, warn = FALSE)))
    ids[nzchar(ids)]
  }

  call_gprofiler <- function(query, background) {
    payload <- list(
      organism = "hsapiens",
      query = query,
      sources = c("GO:BP", "GO:CC", "GO:MF"),
      user_threshold = 0.05,
      all_results = FALSE,
      significance_threshold_method = "fdr",
      domain_scope = "custom",
      background = background,
      no_evidences = TRUE,
      no_iea = FALSE,
      ordered = FALSE,
      combined = FALSE,
      measure_underrepresentation = FALSE,
      output = "json"
    )
    request_file <- tempfile(fileext = ".json")
    response_file <- tempfile(fileext = ".json")
    on.exit(unlink(c(request_file, response_file)))
    write_json(payload, request_file, auto_unbox = TRUE)
    status <- system2(curl, c(
      "--silent", "--show-error", "--fail", "--retry", "4", "--http1.1",
      "--connect-timeout", "30", "--max-time", "300",
      "-X", "POST", "-H", shQuote("Content-Type: application/json"),
      "--data-binary", shQuote(paste0("@", request_file)),
      "-o", shQuote(response_file), api_url
    ))
    if (status != 0L) stop("g:Profiler request failed. See the protein set printed above.")
    results <- as.data.table(fromJSON(response_file)$result)
    # Keep term counts and enrichment statistics in the CSV.
    if ("intersections" %in% names(results)) results[, intersections := NULL]
    results
  }

  stopifnot(all(file.exists(c(analyses$query_file, analyses$background_file))))
  rows <- vector("list", nrow(analyses))
  for (i in seq_len(nrow(analyses))) {
    row <- analyses[i]
    query <- read_ids(row$query_file)
    background <- read_ids(row$background_file)
    message(row$phenotype, " / ", row$direction, ": ", length(query),
            " proteins; background ", length(background))
    result <- call_gprofiler(query, background)
    if (!nrow(result)) next
    result[, `:=`(phenotype = row$phenotype, direction = row$direction)]
    result[, enrichment_ratio := (intersection_size / query_size) / (term_size / effective_domain_size)]
    rows[[i]] <- result
  }

  results <- rbindlist(rows, fill = TRUE)
  if (!nrow(results)) results <- data.table(phenotype = character(), direction = character(),
                                           source = character(), p_value = numeric())
  overall <- results[direction == "All"]
  overall[, direction := NULL]
  directional <- results[direction != "All"]
  setorder(overall, phenotype, source, p_value)
  setorder(directional, phenotype, direction, source, p_value)
  fwrite(overall, "Results/final_GO_all_ontologies_significant.csv")
  fwrite(directional, "Results/final_GO_directional_all_ontologies_significant.csv")
}

# Human Protein Atlas annotation

if (analysis %in% c("all", "annotation")) {
  options(stringsAsFactors = FALSE)

  root <- normalizePath(".", mustWork = TRUE)

  suppressPackageStartupMessages({
    library(ggplot2)
  })
  outdir <- file.path(root, "results", "integrative_annotation")
  figdir <- file.path(outdir, "figures")
  cachedir <- file.path(outdir, "cache")
  dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cachedir, recursive = TRUE, showWarnings = FALSE)

  pwas_files <- c(
    AN = file.path(root, "results/estra_pwas_limma_haemolysis_excluded/ESTRA_AN_vs_HC_age_adjusted_limma_PWAS.csv"),
    BN = file.path(root, "results/estra_pwas_limma_haemolysis_excluded/ESTRA_BN_vs_HC_age_adjusted_limma_PWAS.csv"),
    MDD = file.path(root, "results/stratify_pwas_limma_haemolysis_excluded/STRATIFY_MDD_vs_HC_limma_PWAS.csv"),
    AUD = file.path(root, "results/stratify_pwas_limma_haemolysis_excluded/STRATIFY_AUD_vs_HC_limma_PWAS.csv")
  )
  stopifnot(all(file.exists(pwas_files)))

  read_pwas <- function(path, disorder) {
    x <- read.csv(path, check.names = FALSE)
    keep <- c("protein", "log2FC", "standardized_beta", "p_value", "FDR_BH")
    stopifnot(all(keep %in% names(x)))
    x <- x[, keep]
    names(x)[-1] <- paste(disorder, names(x)[-1], sep = "_")
    x
  }

  pwas <- Map(read_pwas, pwas_files, names(pwas_files))
  all_pwas <- Reduce(function(x, y) merge(x, y, by = "protein", all = TRUE), pwas)

  sig_sets <- lapply(seq_along(pwas_files), function(i) {
    x <- read.csv(pwas_files[[i]], check.names = FALSE)
    x$protein[!is.na(x$FDR_BH) & x$FDR_BH < 0.05]
  })
  names(sig_sets) <- names(pwas_files)

  # Annotate proteins significant in at least one PWAS.
  prioritized_ids <- sort(unique(unlist(sig_sets)))

  manifest <- data.frame(protein = prioritized_ids)
  for (d in names(sig_sets)) manifest[[paste0("FDR_significant_", d)]] <- manifest$protein %in% sig_sets[[d]]
  manifest <- merge(manifest, all_pwas, by = "protein", all.x = TRUE)

  # The current HPA download leaves the UniProt field blank for some valid genes
  # (notably immunoglobulin loci, C1QB and FCGBP). Retain the measured
  # UniProt-to-gene map so these proteins can be matched to HPA by gene symbol.
  protein_manifest_file <- file.path(root, "protein_manifest.csv")
  stopifnot(file.exists(protein_manifest_file))
  protein_manifest <- read.csv(protein_manifest_file, check.names = FALSE,
                               fileEncoding = "UTF-8-BOM")
  names(protein_manifest)[1:2] <- c("protein", "mapped_gene")
  protein_manifest <- protein_manifest[!duplicated(protein_manifest$protein), c("protein", "mapped_gene")]
  manifest$mapped_gene <- protein_manifest$mapped_gene[match(manifest$protein, protein_manifest$protein)]

  hpa_tsv <- Sys.getenv("HPA_TSV", unset = file.path(cachedir, "proteinatlas.tsv"))
  if (!file.exists(hpa_tsv) && file.exists(file.path(Sys.getenv("PROTEOMICS_PROJECT", unset = getwd()), "config/private/proteinatlas.tsv"))) {
    file.copy(file.path(Sys.getenv("PROTEOMICS_PROJECT", unset = getwd()), "config/private/proteinatlas.tsv"), hpa_tsv)
  }
  if (!file.exists(hpa_tsv)) {
    zipfile <- file.path(cachedir, "proteinatlas.tsv.zip")
    status <- system2("/usr/bin/curl", c(
      "-sS", "https://www.proteinatlas.org/download/proteinatlas.tsv.zip",
      "-o", shQuote(zipfile)
    ))
    if (status != 0) stop("Could not download the Human Protein Atlas annotation table.")
    unzip(zipfile, exdir = cachedir)
  }

  hpa <- read.delim(hpa_tsv, check.names = FALSE, comment.char = "")
  hpa_fields <- c(
    "Gene", "Gene description", "Uniprot", "Protein class",
    "Biological process", "Molecular function", "Disease involvement",
    "RNA tissue specificity", "RNA tissue distribution",
    "RNA brain regional specificity", "RNA brain regional distribution",
    "RNA blood cell specificity", "RNA blood cell distribution",
    "Protein tissue specificity", "Protein tissue distribution",
    "Subcellular location", "Secretome location", "Secretome function",
    "Blood expression cluster", "Tissue expression cluster",
    "Brain expression cluster", "Interactions"
  )
  stopifnot(all(hpa_fields %in% names(hpa)))
  hpa <- hpa[, hpa_fields]

  split_uniprot <- strsplit(ifelse(is.na(hpa$Uniprot), "", hpa$Uniprot), ",\\s*")
  hpa_long <- do.call(rbind, lapply(seq_len(nrow(hpa)), function(i) {
    ids <- split_uniprot[[i]]
    ids <- ids[nzchar(ids)]
    if (!length(ids)) return(NULL)
    cbind(protein = ids, hpa[rep(i, length(ids)), , drop = FALSE])
  }))
  hpa_long <- hpa_long[!duplicated(hpa_long$protein), ]

  annotated <- merge(manifest, hpa_long, by = "protein", all.x = TRUE, sort = FALSE)
  annotated <- annotated[match(manifest$protein, annotated$protein), ]
  annotated$HPA_match_method <- ifelse(
    !is.na(annotated$Gene) & nzchar(annotated$Gene),
    "UniProt accession", NA_character_
  )
  missing_hpa <- which(is.na(annotated$Gene) | !nzchar(annotated$Gene))
  for (i in missing_hpa) {
    gene_i <- annotated$mapped_gene[i]
    hpa_i <- match(gene_i, hpa$Gene)
    if (!is.na(hpa_i)) {
      annotated[i, hpa_fields] <- hpa[hpa_i, hpa_fields]
      # HPA's UniProt field is blank for these rows; retain the measured
      # accession so the resulting table remains traceable to the PWAS feature.
      if (is.na(annotated$Uniprot[i]) || !nzchar(annotated$Uniprot[i])) {
        annotated$Uniprot[i] <- annotated$protein[i]
      }
      annotated$HPA_match_method[i] <- "Gene-symbol fallback (HPA UniProt field unavailable)"
    }
  }
  annotated$mapped_gene <- NULL
  write.csv(annotated, file.path(outdir, "prioritized_proteins_HPA_annotation.csv"), row.names = FALSE)

  if (tolower(Sys.getenv("HPA_ANNOTATION_ONLY", unset = "false")) %in% c("1", "true", "yes")) {
    message("HPA annotations written.")
    quit(save = "no", status = 0)
  }

  feature_patterns <- c(
    "Plasma proteins" = "Plasma proteins",
    "Predicted secreted" = "Predicted secreted proteins",
    "Predicted membrane" = "Predicted membrane proteins",
    "FDA-approved targets" = "FDA approved drug targets",
    "Potential drug targets" = "Potential drug targets",
    "Disease-related genes" = "Disease related genes"
  )
  feature_counts <- do.call(rbind, lapply(names(sig_sets), function(d) {
    z <- annotated[annotated[[paste0("FDR_significant_", d)]], ]
    data.frame(
      disorder = d,
      feature = names(feature_patterns),
      n = vapply(feature_patterns, function(p) {
        sum(grepl(p, z$`Protein class`, fixed = TRUE), na.rm = TRUE)
      }, integer(1)),
      denominator = nrow(z)
    )
  }))
  feature_counts$percent <- 100 * feature_counts$n / feature_counts$denominator
  write.csv(feature_counts, file.path(outdir, "HPA_protein_class_summary.csv"), row.names = FALSE)

  feature_counts$feature <- factor(feature_counts$feature, levels = rev(names(feature_patterns)))
  feature_counts$disorder <- factor(feature_counts$disorder, levels = names(sig_sets))
  p <- ggplot(feature_counts, aes(x = feature, y = percent, fill = disorder)) +
    geom_col(position = position_dodge(width = 0.76), width = 0.68) +
    coord_flip(clip = "off") +
    scale_fill_manual(values = c(AN = "#3B528B", BN = "#21918C", MDD = "#5DC863", AUD = "#FDE725")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(x = NULL, y = "PWAS-significant proteins (%)", fill = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top")
  ggsave(file.path(figdir, "HPA_protein_class_summary.pdf"), p, width = 7.4, height = 4.8)
  ggsave(file.path(figdir, "HPA_protein_class_summary.png"), p, width = 7.4, height = 4.8, dpi = 400)

  writeLines(
    paste0(
      "**Figure. Functional classes of disorder-associated plasma proteins.** Bars show ",
      "the percentage of FDR-significant proteins from each haemolysis-excluded primary ",
      "PWAS assigned to selected Human Protein Atlas protein classes. ",
      "Because Human Protein Atlas classes are non-mutually exclusive, a protein may ",
      "contribute to more than one bar."
    ),
    file.path(figdir, "HPA_protein_class_summary_legend.md")
  )

  url_encode <- function(x) utils::URLencode(x, reserved = TRUE)
  string_post <- function(endpoint, genes, outfile) {
    identifiers <- paste(genes, collapse = "\r")
    args <- c(
      "-sS", "-X", "POST",
      "-d", shQuote(paste0("identifiers=", url_encode(identifiers))),
      "-d", "species=9606",
      "-d", "required_score=400",
      "-d", "caller_identity=proteomics_integrative_analysis",
      shQuote(paste0("https://string-db.org/api/", endpoint)),
      "-o", shQuote(outfile)
    )
    status <- system2("/usr/bin/curl", args)
    if (status != 0) warning("STRING request failed for: ", endpoint)
    invisible(status)
  }

  for (d in names(sig_sets)) {
    genes <- unique(na.omit(annotated$Gene[annotated[[paste0("FDR_significant_", d)]]]))
    genes <- genes[nzchar(genes)]
    if (length(genes) >= 2) {
      string_post(
        "tsv/enrichment", genes,
        file.path(outdir, paste0(d, "_PWAS_STRING_enrichment.tsv"))
      )
      string_post(
        "tsv/ppi_enrichment", genes,
        file.path(outdir, paste0(d, "_PWAS_STRING_ppi_enrichment.tsv"))
      )
    }
  }

  overlap_count <- rowSums(manifest[paste0("FDR_significant_", names(sig_sets))])
  manifest$n_disorders_FDR_significant <- overlap_count
  manifest$direction_concordant_among_significant <- vapply(seq_len(nrow(manifest)), function(i) {
    ds <- names(sig_sets)[vapply(names(sig_sets), function(d) manifest[i, paste0("FDR_significant_", d)], logical(1))]
    if (length(ds) < 2) return(NA)
    b <- unlist(manifest[i, paste0(ds, "_standardized_beta")], use.names = FALSE)
    length(unique(sign(b[is.finite(b)]))) == 1
  }, logical(1))
  write.csv(
    manifest[order(-manifest$n_disorders_FDR_significant, manifest$protein), ],
    file.path(outdir, "PWAS_cross_disorder_overlap_manifest.csv"),
    row.names = FALSE
  )

  qc <- c(
    paste("PWAS FDR-significant proteins:", paste(names(sig_sets), lengths(sig_sets), sep = "=", collapse = "; ")),
    paste("Unique PWAS-significant proteins:", nrow(manifest)),
    paste("Mapped to HPA gene symbols:", sum(!is.na(annotated$Gene) & nzchar(annotated$Gene))),
    paste("Human Protein Atlas source:", "https://www.proteinatlas.org/about/download"),
    paste("STRING API source:", "https://string-db.org/help/api/")
  )
  writeLines(qc, file.path(outdir, "annotation_QC.txt"))
  cat(paste(qc, collapse = "\n"), "\n")
}

# STRING interaction networks

if (analysis %in% c("all", "network")) {
  # Uses the archived STRING edge tables and protein manifest.
  options(stringsAsFactors = FALSE)
  root <- file.path("paper writing", "archive", "PPI_and_protein_composition")
  required <- c('ggplot2', 'ggrepel', 'svglite', 'ragg')
  missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) stop('Install required R packages: ', paste(missing, collapse = ', '))
  suppressPackageStartupMessages(library(ggplot2))
  inp <- file.path(root, 'inputs')
   out <- file.path(root, 'figures')
   src <- file.path(root, 'source_data')
  dir.create(out, showWarnings = FALSE)
   dir.create(src, showWarnings = FALSE)
  Sys.setenv(XDG_CACHE_HOME = file.path(tempdir(), 'figure-font-cache'))
  ds <- c('MDD', 'AUD', 'AN', 'BN')
  full_names <- c(MDD = 'Major depressive disorder', AUD = 'Alcohol use disorder', AN = 'Anorexia nervosa', BN = 'Bulimia nervosa')
  direction_colours <- c('Higher' = '#CD705B', 'Lower' = '#447BA5')
  share_colours <- c('#D5DFE8', '#80ABA9', '#537B9B', '#BD8A53')
  a <- read.csv(file.path(inp, 'PWAS_FDR_cross_disorder_overlap_manifest.csv'))
  stopifnot(!anyDuplicated(a$protein), all(a$n_disorders_FDR_significant == rowSums(a[paste0('FDR_significant_', ds)])))
  mapping <- unique(do.call(rbind, lapply(c('protein_manifest.csv', 'protein_manifest2.csv'), function(f) {
    z <- read.csv(file.path(inp, f), fileEncoding = 'UTF-8-BOM')
   setNames(z[1:2], c('protein', 'gene'))
  })))
  stopifnot(!anyDuplicated(mapping$protein))
  testfiles <- c(AN = 'ESTRA_AN_vs_HC_age_adjusted_limma_PWAS.csv', BN = 'ESTRA_BN_vs_HC_age_adjusted_limma_PWAS.csv', MDD = 'STRATIFY_MDD_vs_HC_limma_PWAS.csv', AUD = 'STRATIFY_AUD_vs_HC_limma_PWAS.csv')

  # Bron-Kerbosch enumeration with pivoting. MCC(v) sums (clique size - 1)!
  # over maximal cliques containing v. Singleton isolated vertices are assigned 0.
  mcc_score <- function(adj) {
    n <- nrow(adj)
   score <- numeric(n)
   n_cliques <- 0L
    visit <- function(R, P, X) {
      if (!length(P) && !length(X)) {
        if (length(R) >= 2L) { score[R] <<- score[R] + factorial(length(R) - 1L)
   n_cliques <<- n_cliques + 1L }
        return(invisible(NULL))
      }
      ux <- union(P, X)
      pivot <- if (length(ux)) ux[which.max(vapply(ux, function(u) sum(adj[u, P]), numeric(1)))] else integer()
      candidates <- if (length(pivot)) setdiff(P, which(adj[pivot, ])) else P
      for (v in candidates) {
        neighbours <- which(adj[v, ])
        visit(c(R, v), intersect(P, neighbours), intersect(X, neighbours))
        P <- setdiff(P, v)
   X <- c(X, v)
      }
    }
    visit(integer(), seq_len(n), integer())
    list(score = score, n_cliques = n_cliques)
  }
  # Algorithm checks with known solutions (triangle plus a leaf and an isolate).
  test_adj <- matrix(FALSE, 5, 5)
   test_adj[1:3, 1:3] <- TRUE
   diag(test_adj) <- FALSE
  test_adj[3, 4] <- test_adj[4, 3] <- TRUE
  stopifnot(identical(mcc_score(test_adj)$score, c(2, 2, 3, 1, 0)))
  complete4 <- matrix(TRUE, 4, 4)
   diag(complete4) <- FALSE
  stopifnot(all(mcc_score(complete4)$score == 6))

  networks <- list()
   audit <- list()
   all_significant <- list()
  for (d in ds) {
    pw <- read.csv(file.path(inp, testfiles[d]))
   sig <- pw[!is.na(pw$FDR_BH) & pw$FDR_BH < .05, ]
    ref <- a[a[[paste0('FDR_significant_', d)]], ]
    stopifnot(setequal(sig$protein, ref$protein), !anyDuplicated(sig$protein))
    stopifnot(isTRUE(all.equal(sig$log2FC, ref[[paste0(d, '_log2FC')]][match(sig$protein, ref$protein)], tolerance = 1e-10)))
    sig$gene <- mapping$gene[match(sig$protein, mapping$protein)]
    stopifnot(!anyNA(sig$gene), !anyDuplicated(sig$gene))
    # Read cached STRING node metadata as data, then draw everything afresh in R.
    lines <- readLines(file.path(inp, paste0(d, '_PWAS_FDR_STRING_network.svg')), warn = FALSE)
    lines <- lines[grepl("class='nwnodecontainer'", lines, fixed = TRUE)]
    attr_value <- function(key) sub(paste0(".*", key, "='([^']+)'.*"), '\\1', lines)
    nodes <- data.frame(gene = attr_value('data-safe_div_label'), x = as.numeric(attr_value('data-x_pos')), y = -as.numeric(attr_value('data-y_pos')))
    stopifnot(!anyDuplicated(nodes$gene), all(nodes$gene %in% sig$gene))
    nodes$protein <- sig$protein[match(nodes$gene, sig$gene)]
    nodes$log2FC <- sig$log2FC[match(nodes$gene, sig$gene)]
    nodes$FDR_BH <- sig$FDR_BH[match(nodes$gene, sig$gene)]
    nodes$direction <- ifelse(nodes$log2FC > 0, 'Higher', 'Lower')
    edges <- read.delim(file.path(inp, paste0(d, '_PWAS_FDR_STRING_network.tsv')))
    stopifnot(all(edges$ncbiTaxonId == 9606), all(edges$score >= .4), all(edges$score <= 1), all(edges$preferredName_A %in% nodes$gene), all(edges$preferredName_B %in% nodes$gene))
    pairs <- paste(pmin(edges$preferredName_A, edges$preferredName_B), pmax(edges$preferredName_A, edges$preferredName_B), sep = '|')
    stopifnot(!anyDuplicated(pairs), all(edges$preferredName_A != edges$preferredName_B))
    adj <- matrix(FALSE, nrow(nodes), nrow(nodes))
    idx <- cbind(match(edges$preferredName_A, nodes$gene), match(edges$preferredName_B, nodes$gene))
    adj[idx] <- TRUE
   adj <- adj | t(adj)
    mcc <- mcc_score(adj)
   nodes$degree <- rowSums(adj)
   nodes$MCC <- mcc$score
    nodes$log10_MCC_plus1 <- log10(1 + nodes$MCC)
    labelled <- head(order(-nodes$MCC, nodes$gene), 15)
    nodes$label_in_overview <- seq_len(nrow(nodes)) %in% labelled | nodes$degree == 0
    # Use the aspect ratio of the saved network layout.
    span <- max(diff(range(nodes$x)), diff(range(nodes$y)))
    nodes$x <- (nodes$x - mean(range(nodes$x))) / span
    nodes$y <- (nodes$y - mean(range(nodes$y))) / span
    edges$x <- nodes$x[idx[, 1]]
   edges$y <- nodes$y[idx[, 1]]
    edges$xend <- nodes$x[idx[, 2]]
   edges$yend <- nodes$y[idx[, 2]]
    nodes$diagnosis <- d
   edges$diagnosis <- d
    sig$represented_in_STRING <- sig$protein %in% nodes$protein
    sig$diagnosis <- d
    sig$n_diagnoses_significant <- a$n_disorders_FDR_significant[match(sig$protein, a$protein)]
    all_significant[[d]] <- sig
    write.csv(nodes, file.path(src, paste0(d, '_network_nodes.csv')), row.names = FALSE)
    write.csv(edges, file.path(src, paste0(d, '_network_edges.csv')), row.names = FALSE)
    write.csv(sig[!sig$represented_in_STRING, ], file.path(src, paste0(d, '_not_represented_in_STRING.csv')), row.names = FALSE)
    audit[[d]] <- data.frame(diagnosis = d, tested = nrow(pw), significant = nrow(sig), STRING_nodes = nrow(nodes), connected_nodes = sum(nodes$degree > 0), isolated_nodes = sum(nodes$degree == 0), edges = nrow(edges), not_represented = sum(!sig$represented_in_STRING), maximal_cliques_size_ge2 = mcc$n_cliques, max_MCC = max(nodes$MCC))
    networks[[d]] <- list(nodes = nodes, edges = edges)
  }
  audit <- do.call(rbind, audit)
   rownames(audit) <- NULL
  write.csv(audit, file.path(src, 'network_summary.csv'), row.names = FALSE)
  max_mcc_log <- max(vapply(networks, function(z) max(z$nodes$log10_MCC_plus1), numeric(1)))

  plot_network <- function(d, compact = FALSE) {
    z <- networks[[d]]
   au <- audit[audit$diagnosis == d, ]
    pt <- 8
    z$nodes$display_label <- if (compact) ifelse(z$nodes$label_in_overview, z$nodes$gene, '') else z$nodes$gene
    label_layer <- ggrepel::geom_text_repel(data = z$nodes, aes(x = x, y = y, label = display_label), seed = 276, size = if (compact) 2.8 else 2.45, family = 'Arial', colour = '#26313B', box.padding = if (compact) .5 else .3, point.padding = if (compact) .3 else .2, point.size = 2.5, min.segment.length = 0, segment.size = .13, segment.color = '#B1BAC1', max.overlaps = Inf, max.iter = if (compact) 200000 else 40000, max.time = Inf, force = if (compact) 10 else 3, force_pull = .01)
    if (compact && d == 'AN') {
      # Fixed label anchors resolve crowding in the dense apolipoprotein cluster.
      # Only label positions change; all network node coordinates remain unchanged.
      anchors <- data.frame(gene = c('A2M', 'AMBP', 'APOA2', 'HPR', 'APOM', 'APOC1', 'APOC2', 'APOD', 'APOF', 'APOE', 'APOC3', 'CLU', 'ALB', 'APOA1', 'APOA4', 'IL1RAP', 'CRTAC1'),
                            lx = c(.32, .43, .44, .49, .49, .38, .34, .10, -.15, -.23, -.13, -.25, -.03, .10, .07, -.32, .30),
                            ly = c(.09, .015, -.10, -.20, -.30, -.39, -.51, -.55, -.46, -.34, -.25, -.12, .015, -.10, -.34, .35, .51))
      labels <- merge(z$nodes[z$nodes$label_in_overview, ], anchors, by = 'gene', sort = FALSE)
      stopifnot(nrow(labels) == sum(z$nodes$label_in_overview))
      label_layer <- list(
        geom_segment(data = labels, aes(x = x, y = y, xend = lx, yend = ly), linewidth = .13, colour = '#B1BAC1'),
        geom_text(data = labels, aes(x = lx, y = ly, label = gene), size = 2.8, family = 'Arial', colour = '#26313B'))
    }
    ggplot() +
      geom_segment(data = z$edges, aes(x = x, y = y, xend = xend, yend = yend, linewidth = score), colour = '#9AA5AF', alpha = .37) +
      geom_point(data = z$nodes, aes(x = x, y = y, size = log10_MCC_plus1, fill = direction), shape = 21, colour = 'white', stroke = .22) +
      label_layer +
      scale_fill_manual(values = direction_colours, limits = names(direction_colours), drop = FALSE) +
      scale_size_continuous(limits = c(0, max_mcc_log), range = if (compact) c(1.35, 4.7) else c(2.1, 6.7)) +
      scale_linewidth_continuous(limits = c(.4, 1), range = if (compact) c(.1, .55) else c(.14, .8)) +
      coord_fixed(xlim = if (compact) c(-.59, .59) else c(-.61, .61), ylim = if (compact) c(-.59, .59) else c(-.61, .61), expand = !compact, clip = 'off') +
      labs(title = if (compact) paste0(d, ' (', au$significant, ' significant proteins)') else paste0(d, '  |  ', au$significant, ' significant proteins'),
           subtitle = if (compact) NULL else sprintf('%s STRING nodes (%s isolated); %s edges', au$STRING_nodes, au$isolated_nodes, au$edges),
           caption = if (compact) NULL else sprintf('%s significant proteins not represented in the cached network', au$not_represented)) +
      theme_void(base_family = 'Arial', base_size = pt) +
      theme(legend.position = 'none', plot.title = element_text(face = 'bold', size = pt + 1.2, colour = '#202D3A'), plot.subtitle = element_text(size = pt, margin = margin(t = 3)), plot.caption = element_text(size = pt - .3, hjust = 0, colour = '#52616D'), plot.margin = if (compact) margin(3, 5, 0, 5) else margin(9, 10, 7, 10))
  }

  export <- function(name, draw, width_mm, height_mm) {
    selected <- strsplit(Sys.getenv('FIGURE_NAMES', ''), ',', fixed = TRUE)[[1]]
    if (length(selected) && nzchar(selected[1]) && !name %in% selected) return(invisible(NULL))
    stem <- file.path(out, name)
    devices <- list(
      svg = function(path) svglite::svglite(path, width = width_mm / 25.4, height = height_mm / 25.4, bg = 'white'),
      pdf = function(path) grDevices::cairo_pdf(path, width = width_mm / 25.4, height = height_mm / 25.4, family = 'Arial', bg = 'white'),
      png = function(path) ragg::agg_png(path, width = width_mm, height = height_mm, units = 'mm', res = 300, background = 'white'),
      tiff = function(path) ragg::agg_tiff(path, width = width_mm, height = height_mm, units = 'mm', res = 600, compression = 'lzw', background = 'white'))
    formats <- strsplit(Sys.getenv('FIGURE_FORMATS', 'svg,pdf,png,tiff'), ',', fixed = TRUE)[[1]]
    stopifnot(all(formats %in% names(devices)))
    for (ext in formats) {
      devices[[ext]](paste0(stem, '.', ext))
   draw()
   grDevices::dev.off()
    }
  }
  network_key <- function(y = .048, compact = TRUE, enlarged = FALSE) {
    grid::grid.circle(x = c(.08, .22), y = rep(y, 2), r = grid::unit(1.2, 'mm'), gp = grid::gpar(fill = direction_colours, col = 'white'))
    grid::grid.text(c('Higher', 'Lower'), x = c(.098, .238), y = y, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = if (enlarged) 8 else 6.4))
    grid::grid.text('Abundance versus controls', x = .065, y = y - if (enlarged) .023 else .018, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = if (enlarged) 7.5 else 6, col = '#52616D'))
    grid::grid.circle(x = c(.50, .55, .61), y = rep(y, 3), r = grid::unit(c(.7, 1.3, 1.9), 'mm'), gp = grid::gpar(fill = '#9DADB9', col = 'white'))
    grid::grid.text('Node size: log10(1 + MCC)', x = if (enlarged) .43 else .46, y = y - if (enlarged) .023 else .018, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = if (enlarged) 7.5 else 6))
    grid::grid.lines(x = c(.76, .80), y = rep(y, 2), gp = grid::gpar(col = '#9AA5AF', lwd = .4))
    grid::grid.lines(x = c(.83, .87), y = rep(y, 2), gp = grid::gpar(col = '#9AA5AF', lwd = 1.5))
    grid::grid.text('Edge width: confidence', x = .72, y = y - if (enlarged) .023 else .018, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = if (enlarged) 7.5 else 6))
  }
  draw_networks <- function() {
    grid::grid.newpage()
    # Compact overview: diagnosis headings only; methodological notes are in the legend file.
    for (i in seq_along(ds)) {
      x <- c(.25, .75)[(i-1) %% 2+1]
   y <- if (i <= 2) .760 else .310
      print(plot_network(ds[i], TRUE), newpage = FALSE, vp = grid::viewport(x = x, y = y, width = .49, height = .445))
      grid::grid.text(letters[i], x = x - .238, y = y + .216, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = 10, fontface = 'bold'))
    }
    network_key(y = .047, enlarged = TRUE)
  }
  export('PPI_four_diagnoses', draw_networks, 183, 175)
  for (d in ds) local({
    diagnosis <- d
    export(paste0('PPI_', d), function() {
      grid::grid.newpage()
      print(plot_network(diagnosis), newpage = FALSE, vp = grid::viewport(x = .5, y = .545, width = .98, height = .9))
      network_key(y = .052)
    }, 160, 168)
  })

  # Four diagnosis-specific pies, each partitioning its entire significant set.
  pie_data <- do.call(rbind, lapply(ds, function(d) {
    s <- all_significant[[d]]
   nn <- tabulate(s$n_diagnoses_significant, nbins = 4)
    data.frame(diagnosis = d, n_diagnoses_significant = 1:4, n = nn, denominator = nrow(s), percent = 100 * nn / nrow(s))
  }))
  stopifnot(all(tapply(pie_data$n, pie_data$diagnosis, sum)[ds] == audit$significant))
  write.csv(pie_data, file.path(src, 'pie_composition_counts.csv'), row.names = FALSE)
  long <- do.call(rbind, lapply(all_significant, function(z) z[c('diagnosis', 'protein', 'gene', 'log2FC', 'FDR_BH', 'n_diagnoses_significant', 'represented_in_STRING')]))
  write.csv(long, file.path(src, 'all_significant_proteins_with_composition.csv'), row.names = FALSE)
  draw_pies <- function() {
    grid::grid.newpage()
    grid::grid.text('Cross-diagnosis composition of significant proteins', x = .025, y = .965, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = 10, fontface = 'bold'))
    grid::grid.text('Each pie includes all proteins with BH-FDR < 0.05 for that diagnosis', x = .025, y = .923, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = 6.8, col = '#52616D'))
    for (i in seq_along(ds)) {
      d <- ds[i]
   z <- pie_data[pie_data$diagnosis == d, ]
   cx <- .125 + (i-1) * .25
      grid::grid.text(d, cx, .839, gp = grid::gpar(fontfamily = 'Arial', fontsize = 9, fontface = 'bold'))
      grid::grid.text(paste0('n = ', z$denominator[1]), cx, .79, gp = grid::gpar(fontfamily = 'Arial', fontsize = 7, col = '#52616D'))
      grid::pushViewport(grid::viewport(x = cx, y = .579, width = grid::unit(35, 'mm'), height = grid::unit(35, 'mm')))
      angles <- c(0, cumsum(z$n) / sum(z$n)) * 2 * pi
      for (j in which(z$n > 0)) {
        theta <- seq(pi / 2-angles[j], pi / 2-angles[j+1], length.out = 151)
        grid::grid.polygon(x = c(.5, .5+.45 * cos(theta), .5), y = c(.5, .5+.45 * sin(theta), .5), gp = grid::gpar(fill = share_colours[j], col = 'white', lwd = .6))
        if (z$percent[j] >= 7) {
          middle <- pi / 2 - mean(angles[c(j, j+1)])
          grid::grid.text(sprintf('%.1f%%', z$percent[j]), .5+.29 * cos(middle), .5+.29 * sin(middle), gp = grid::gpar(fontfamily = 'Arial', fontsize = 7, col = if (j == 3) 'white' else '#182B3B'))
        }
      }
      grid::popViewport()
      for (j in 1:4) {
        yy <- .287 - (j-1) * .044
        grid::grid.rect(cx-.088, yy, width = grid::unit(2.2, 'mm'), height = grid::unit(2.2, 'mm'), gp = grid::gpar(fill = share_colours[j], col = NA))
        grid::grid.text(sprintf('%s: %s (%.1f%%)', c('1 diagnosis', '2 diagnoses', '3 diagnoses', 'All 4')[j], z$n[j], z$percent[j]), cx-.075, yy, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = 6.2))
      }
    }
    grid::grid.text('Categories indicate the number of diagnoses meeting the association threshold, including the diagnosis shown.', x = .025, y = .06, just = 'left', gp = grid::gpar(fontfamily = 'Arial', fontsize = 6, col = '#52616D'))
  }
  export('Protein_composition_four_diagnoses', draw_pies, 183, 100)
  writeLines(capture.output(sessionInfo()), file.path(root, 'sessionInfo.txt'))
  writeLines(c('PASS: PWAS protein sets and log2FC values match the cached overlap manifest.', 'PASS: Every displayed node maps uniquely to a significant measured protein.', 'PASS: All edges are unique, non-self, human associations with scores in [0.40, 1].', 'PASS: All cached STRING nodes are retained, including isolates; no neighbours added.', 'PASS: MCC algorithm verified on triangle plus leaf plus isolate and on K4.', 'PASS: Pie categories partition the full significant protein set in each diagnosis.', 'TIFF uses ragg; base-R TIFF device capability is not required.', 'Visual QA must be recorded after reviewing the R-generated previews.'), file.path(root, 'QA_automated.txt'))
  print(audit)
  print(pie_data)
}

