options(stringsAsFactors = FALSE)

IMPLEMENTATION_VERSION <- "1.0.0"
PROJECT <- "E:/NOV2_singleCell"
OUT <- file.path(PROJECT, "Full_Ochi_ARID1A_ALDH1A1_Validation_v1.0.0")

CONTRACT <- file.path(PROJECT, "Full-Ochi_ARID1A_ALDH1A1_Validation_Contract_v1.0.txt")
POPULATION <- file.path(PROJECT, "Full_Ochi_AML_RNA_TP53_Validation_Population_v1.0.tsv")
RNA_MATRIX <- file.path(PROJECT, "rna_matrix_logcpm_batchcorrect.txt")
MATCHED_MANIFEST <- file.path(PROJECT, "Ochi_Lock2B_Matched_Manifest_Audit_v1", "Ochi_Lock2B_Matched_RNA_ATAC_Manifest.csv")

EXPECTED_CONTRACT_SHA256 <- "9E5F19BEA525BE96407946C20A04D0A35F5AD3A505F076419022EB34793753C9"
EXPECTED_POPULATION_SHA256 <- "C526D1F7B12DFB90C03128D718FA509C25748AF7771B0976D344AA4239777C90"
EXPECTED_RNA_MATRIX_SHA256 <- "E4455E10569B9CA3998D6DE070346E2DA023331CD9501D127C62A69CE2DC4F3A"
EXPECTED_MATCHED_MANIFEST_SHA256 <- "C9EE895287FAF418F94F61CE9D0470E80338ACAF921CA924D22131C70D5AFC56"

FEATURES <- c("ARID1A", "ALDH1A1")
EXPECTED_DIRECTION <- c(ARID1A = "NEGATIVE", ALDH1A1 = "POSITIVE")

stopf <- function(...) stop(sprintf(...), call. = FALSE)

if (!requireNamespace("digest", quietly = TRUE)) {
  stopf("Required package 'digest' is unavailable.")
}

sha256_file <- function(path) {
  toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

assert_file_hash <- function(path, expected, label) {
  if (!file.exists(path)) stopf("Missing %s: %s", label, path)
  actual <- sha256_file(path)
  if (!identical(actual, toupper(expected))) {
    stopf("SHA256 mismatch for %s. Expected %s; observed %s", label, expected, actual)
  }
  actual
}

if (dir.exists(OUT) || file.exists(OUT)) stopf("Output namespace already exists: %s", OUT)

contract_hash <- assert_file_hash(CONTRACT, EXPECTED_CONTRACT_SHA256, "validation contract")
population_hash <- assert_file_hash(POPULATION, EXPECTED_POPULATION_SHA256, "frozen validation population")
rna_hash <- assert_file_hash(RNA_MATRIX, EXPECTED_RNA_MATRIX_SHA256, "batch-corrected RNA matrix")
manifest_hash <- assert_file_hash(MATCHED_MANIFEST, EXPECTED_MATCHED_MANIFEST_SHA256, "matched RNA-ATAC manifest")

pop <- read.delim(POPULATION, check.names = FALSE, stringsAsFactors = FALSE)
required_pop <- c("ID", "ID_RNA", "TP53_status", "Bridge_Cohort", "Disease")
if (!all(required_pop %in% names(pop))) stopf("Population file is missing required columns.")

pop$ID <- trimws(pop$ID)
pop$ID_RNA <- trimws(pop$ID_RNA)
pop$TP53_status <- trimws(pop$TP53_status)
pop$Bridge_Cohort <- trimws(pop$Bridge_Cohort)
pop$Disease <- trimws(pop$Disease)

if (nrow(pop) != 1366L) stopf("Frozen population row count is not 1366.")
if (sum(pop$TP53_status == "TP53_MUT") != 162L) stopf("TP53_MUT count is not 162.")
if (sum(pop$TP53_status == "TP53_WT") != 1204L) stopf("TP53_WT count is not 1204.")
if (length(unique(pop$ID)) != 1366L) stopf("Specimen IDs are not unique.")
if (length(unique(pop$ID_RNA)) != 1366L) stopf("RNA IDs are not unique.")
if (!setequal(unique(pop$Bridge_Cohort), c("Kyoto", "Sweden"))) stopf("Unexpected cohort universe.")
if (sum(pop$Bridge_Cohort == "Kyoto" & pop$TP53_status == "TP53_MUT") != 47L) stopf("Kyoto TP53_MUT count mismatch.")
if (sum(pop$Bridge_Cohort == "Kyoto" & pop$TP53_status == "TP53_WT") != 313L) stopf("Kyoto TP53_WT count mismatch.")
if (sum(pop$Bridge_Cohort == "Sweden" & pop$TP53_status == "TP53_MUT") != 115L) stopf("Sweden TP53_MUT count mismatch.")
if (sum(pop$Bridge_Cohort == "Sweden" & pop$TP53_status == "TP53_WT") != 891L) stopf("Sweden TP53_WT count mismatch.")

# Read only the header and the two frozen gene rows from the expression matrix.
con <- file(RNA_MATRIX, open = "rt")
header_line <- readLines(con, n = 1L, warn = FALSE)
if (length(header_line) != 1L) stopf("RNA matrix header is missing.")
header <- strsplit(header_line, "\t", fixed = TRUE)[[1L]]
if (length(header) < 2L) stopf("RNA matrix header is malformed.")
rna_ids <- header[-1L]
if (anyDuplicated(rna_ids)) stopf("RNA matrix sample columns are duplicated.")

found <- list()
repeat {
  lines <- readLines(con, n = 250L, warn = FALSE)
  if (!length(lines)) break
  for (line in lines) {
    gene <- sub("\t.*$", "", line, perl = TRUE)
    if (gene %in% FEATURES) {
      if (!is.null(found[[gene]])) stopf("Duplicate gene row in RNA matrix: %s", gene)
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      if (length(fields) != length(header)) stopf("Malformed RNA row for %s", gene)
      values <- suppressWarnings(as.numeric(fields[-1L]))
      if (anyNA(values) || any(!is.finite(values))) stopf("Non-finite RNA values for %s", gene)
      names(values) <- rna_ids
      found[[gene]] <- values
    }
  }
}
close(con)
if (!setequal(names(found), FEATURES)) stopf("Did not find exactly ARID1A and ALDH1A1 in RNA matrix.")
if (!all(pop$ID_RNA %in% rna_ids)) stopf("Some frozen RNA IDs are absent from the RNA matrix.")

pop$TP53_status <- factor(pop$TP53_status, levels = c("TP53_WT", "TP53_MUT"))
pop$Cohort <- factor(pop$Bridge_Cohort, levels = c("Kyoto", "Sweden"))

hc3_fit <- function(y, status, cohort = NULL) {
  d <- data.frame(y = as.numeric(y), TP53_status = status)
  form <- y ~ TP53_status
  if (!is.null(cohort)) {
    d$Cohort <- cohort
    form <- y ~ TP53_status + Cohort
  }
  fit <- lm(form, data = d)
  X <- model.matrix(fit)
  if (qr(X)$rank != ncol(X)) stopf("Model matrix is not full rank.")
  e <- residuals(fit)
  h <- hatvalues(fit)
  omega <- (e / (1 - h))^2
  bread <- solve(crossprod(X))
  meat <- crossprod(X, X * omega)
  vc <- bread %*% meat %*% bread
  term <- "TP53_statusTP53_MUT"
  if (!(term %in% names(coef(fit)))) stopf("TP53 coefficient missing.")
  idx <- match(term, names(coef(fit)))
  est <- unname(coef(fit)[idx])
  se <- sqrt(vc[idx, idx])
  z <- est / se
  list(
    estimate = est,
    HC3_SE = se,
    CI95_low = est - qnorm(0.975) * se,
    CI95_high = est + qnorm(0.975) * se,
    z = z,
    p_two_sided = 2 * pnorm(-abs(z)),
    p_one_sided_positive = pnorm(z, lower.tail = FALSE),
    p_one_sided_negative = pnorm(z, lower.tail = TRUE),
    design_columns = ncol(X),
    design_rank = qr(X)$rank
  )
}

hedges_g <- function(x, y) {
  nx <- length(x); ny <- length(y)
  sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  d <- (mean(x) - mean(y)) / sp
  J <- 1 - 3 / (4 * (nx + ny) - 9)
  J * d
}

rank_biserial <- function(x, y) {
  u <- as.numeric(wilcox.test(x, y, exact = FALSE)$statistic)
  2 * u / (length(x) * length(y)) - 1
}

primary_rows <- list()
cohort_rows <- list()
loo_rows <- list()

for (gene in FEATURES) {
  y <- unname(found[[gene]][pop$ID_RNA])
  if (length(y) != nrow(pop) || anyNA(y)) stopf("Expression alignment failure for %s", gene)
  mut <- y[pop$TP53_status == "TP53_MUT"]
  wt <- y[pop$TP53_status == "TP53_WT"]
  fit <- hc3_fit(y, pop$TP53_status, pop$Cohort)
  direction <- EXPECTED_DIRECTION[[gene]]
  p_directional <- if (direction == "POSITIVE") fit$p_one_sided_positive else fit$p_one_sided_negative

  primary_rows[[gene]] <- data.frame(
    feature = gene,
    prespecified_direction = paste0("TP53_MUT_MINUS_TP53_WT_", direction),
    n = length(y), TP53_MUT = length(mut), TP53_WT = length(wt),
    mean_MUT = mean(mut), mean_WT = mean(wt),
    median_MUT = median(mut), median_WT = median(wt),
    raw_mean_difference = mean(mut) - mean(wt),
    raw_median_difference = median(mut) - median(wt),
    Hedges_g = hedges_g(mut, wt), rank_biserial = rank_biserial(mut, wt),
    estimate = fit$estimate, HC3_SE = fit$HC3_SE,
    CI95_low = fit$CI95_low, CI95_high = fit$CI95_high,
    z = fit$z, p_two_sided = fit$p_two_sided,
    p_one_sided_prespecified = p_directional,
    design_columns = fit$design_columns, design_rank = fit$design_rank,
    stringsAsFactors = FALSE
  )

  for (coh in levels(pop$Cohort)) {
    keep <- pop$Cohort == coh
    yc <- y[keep]
    sc <- droplevels(pop$TP53_status[keep])
    fc <- hc3_fit(yc, sc, NULL)
    mc <- yc[sc == "TP53_MUT"]; wc <- yc[sc == "TP53_WT"]
    cohort_rows[[paste(gene, coh, sep = "_")]] <- data.frame(
      feature = gene, Cohort = coh, n = length(yc),
      TP53_MUT = length(mc), TP53_WT = length(wc),
      mean_MUT = mean(mc), mean_WT = mean(wc),
      raw_mean_difference = mean(mc) - mean(wc),
      estimate = fc$estimate, HC3_SE = fc$HC3_SE,
      CI95_low = fc$CI95_low, CI95_high = fc$CI95_high,
      p_two_sided = fc$p_two_sided,
      direction_matches_prespecified = if (direction == "POSITIVE") fc$estimate > 0 else fc$estimate < 0,
      stringsAsFactors = FALSE
    )
  }

  for (i in seq_len(nrow(pop))) {
    keep <- seq_len(nrow(pop)) != i
    fl <- hc3_fit(y[keep], droplevels(pop$TP53_status[keep]), droplevels(pop$Cohort[keep]))
    loo_rows[[length(loo_rows) + 1L]] <- data.frame(
      feature = gene, omitted_ID = pop$ID[i], omitted_ID_RNA = pop$ID_RNA[i],
      omitted_TP53_status = as.character(pop$TP53_status[i]),
      omitted_Cohort = as.character(pop$Cohort[i]),
      estimate = fl$estimate, HC3_SE = fl$HC3_SE,
      CI95_low = fl$CI95_low, CI95_high = fl$CI95_high,
      p_two_sided = fl$p_two_sided,
      direction_matches_prespecified = if (direction == "POSITIVE") fl$estimate > 0 else fl$estimate < 0,
      stringsAsFactors = FALSE
    )
  }
}

primary <- do.call(rbind, primary_rows)
primary$q_BH_two_gene <- p.adjust(primary$p_two_sided, method = "BH")
primary$q_BH_directional_two_gene <- p.adjust(primary$p_one_sided_prespecified, method = "BH")
cohort_effects <- do.call(rbind, cohort_rows)
loo <- do.call(rbind, loo_rows)

loo_summary <- do.call(rbind, lapply(FEATURES, function(gene) {
  x <- loo[loo$feature == gene, , drop = FALSE]
  data.frame(
    feature = gene,
    iterations = nrow(x),
    estimate_min = min(x$estimate),
    estimate_max = max(x$estimate),
    every_estimate_matches_prespecified_direction = all(x$direction_matches_prespecified),
    any_CI_excludes_zero_in_prespecified_direction = if (EXPECTED_DIRECTION[[gene]] == "POSITIVE") any(x$CI95_low > 0) else any(x$CI95_high < 0),
    every_CI_excludes_zero_in_prespecified_direction = if (EXPECTED_DIRECTION[[gene]] == "POSITIVE") all(x$CI95_low > 0) else all(x$CI95_high < 0),
    stringsAsFactors = FALSE
  )
}))

coverage <- data.frame(
  feature = FEATURES,
  found_exactly_once = TRUE,
  population_values_complete = TRUE,
  population_n = nrow(pop),
  stringsAsFactors = FALSE
)

qc <- data.frame(
  metric = c(
    "implementation_version", "contract_sha256", "population_sha256", "RNA_matrix_sha256",
    "n", "TP53_MUT", "TP53_WT", "Kyoto_MUT", "Kyoto_WT", "Sweden_MUT", "Sweden_WT",
    "feature_count", "features", "model", "covariance", "multiplicity_family",
    "cohort_specific_checks", "LOO_complete", "other_targets_loaded",
    "target_specific_chromatin_loaded", "biological_interpretation_performed"
  ),
  value = c(
    IMPLEMENTATION_VERSION, contract_hash, population_hash, rna_hash,
    nrow(pop), sum(pop$TP53_status == "TP53_MUT"), sum(pop$TP53_status == "TP53_WT"),
    sum(pop$Cohort == "Kyoto" & pop$TP53_status == "TP53_MUT"),
    sum(pop$Cohort == "Kyoto" & pop$TP53_status == "TP53_WT"),
    sum(pop$Cohort == "Sweden" & pop$TP53_status == "TP53_MUT"),
    sum(pop$Cohort == "Sweden" & pop$TP53_status == "TP53_WT"),
    length(FEATURES), paste(FEATURES, collapse = "|"),
    "expression ~ TP53_status + Cohort", "HC3", "BH_ACROSS_EXACTLY_TWO_GENES",
    "Kyoto_and_Sweden_reported_separately", all(loo_summary$iterations == nrow(pop)),
    "NO", "NO", "NO"
  ),
  stringsAsFactors = FALSE
)

input_manifest <- data.frame(
  role = c("implementation", "validation_contract", "frozen_population", "batchcorrected_RNA_matrix", "RNA_ATAC_matched_manifest"),
  path = c("PENDING_SCRIPT_PATH", CONTRACT, POPULATION, RNA_MATRIX, MATCHED_MANIFEST),
  exists = TRUE,
  sha256 = c(NA_character_, contract_hash, population_hash, rna_hash, manifest_hash),
  stringsAsFactors = FALSE
)

# Resolve implementation path robustly from commandArgs.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg) != 1L) stopf("Cannot resolve implementation path.")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
input_manifest$path[1] <- script_path
input_manifest$sha256[1] <- sha256_file(script_path)

# Create output only after all computations and fail-closed checks succeed.
dir.create(OUT, recursive = FALSE, showWarnings = FALSE)
if (!dir.exists(OUT)) stopf("Failed to create output directory.")

write_tsv <- function(x, name) {
  write.table(x, file.path(OUT, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

write_tsv(pop, "full_ochi_validation_population.tsv")
write_tsv(coverage, "validation_feature_coverage.tsv")
write_tsv(primary, "ARID1A_ALDH1A1_primary_effects.tsv")
write_tsv(cohort_effects, "ARID1A_ALDH1A1_cohort_specific_effects.tsv")
write_tsv(loo, "ARID1A_ALDH1A1_leave_one_specimen_out.tsv")
write_tsv(loo_summary, "ARID1A_ALDH1A1_leave_one_out_summary.tsv")
write_tsv(qc, "validation_QC.tsv")
write_tsv(input_manifest, "input_manifest.tsv")

capture.output(sessionInfo(), file = file.path(OUT, "sessionInfo.txt"))

seal <- c(
  "FULL-OCHI ARID1A/ALDH1A1 VALIDATION PRE-INTERPRETATION SEAL v1.0.0",
  "STATUS: PASS_FULL_OCHI_TWO_GENE_VALIDATION_COMPLETE_RESULTS_UNINTERPRETED",
  paste0("Validation contract SHA256: ", contract_hash),
  paste0("Frozen population SHA256: ", population_hash),
  "Population: n=1366; TP53_MUT=162; TP53_WT=1204.",
  "Cohorts: Kyoto 47 MUT / 313 WT; Sweden 115 MUT / 891 WT.",
  "Features: ARID1A and ALDH1A1 total-gene expression only.",
  "Directions: ARID1A MUT-WT < 0; ALDH1A1 MUT-WT > 0.",
  "Primary model: expression ~ TP53_status + Cohort; TP53_WT reference; HC3 covariance.",
  "Multiplicity: BH across exactly two genes; two-sided and prespecified directional families reported.",
  "Cohort checks: Kyoto and Sweden reported separately.",
  "Robustness: exact leave-one-specimen-out analysis for both genes across all 1366 cases.",
  "OTHER TARGETS: NOT LOADED / NOT INSPECTED.",
  "TARGET-SPECIFIC CHROMATIN: NOT LOADED / NOT INSPECTED.",
  "Safety boundary: association and generalization audit only; no causal mediation inference.",
  "STOP: results written and sealed; no biological interpretation performed."
)
writeLines(seal, file.path(OUT, "validation_preinterpretation_seal.txt"), useBytes = TRUE)

log_lines <- c(
  paste0("Implementation version: ", IMPLEMENTATION_VERSION),
  paste0("Completed UTC: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  "PASS: Full-Ochi ARID1A/ALDH1A1 validation completed and sealed.",
  "STOP: biological interpretation not performed; other target and target-chromatin firewalls preserved."
)
writeLines(log_lines, file.path(OUT, "execution_log.txt"), useBytes = TRUE)

manifest_files <- sort(setdiff(list.files(OUT, full.names = FALSE), "SHA256SUMS.txt"))
manifest_hashes <- vapply(file.path(OUT, manifest_files), sha256_file, character(1))
writeLines(paste(manifest_hashes, manifest_files, sep = "  "), file.path(OUT, "SHA256SUMS.txt"), useBytes = TRUE)

cat("PASS: Full-Ochi ARID1A/ALDH1A1 validation completed and sealed at ", gsub("\\\\", "/", OUT), "\n", sep = "")
cat("STOP: biological interpretation not performed; other target and target-chromatin firewalls preserved.\n")
