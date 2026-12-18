options(stringsAsFactors = FALSE)

# ============================================================
# Analyze_Leucegene_TP53_ALDH1A1_v1.R
# Version: 1.0.1
# Purpose: Execute the prospectively frozen, ALDH1A1-only
#          Leucegene GSE232129 validation.
# Runtime: R 4.6.1
# ============================================================

EXPECTED_R_VERSION <- "4.6.1"
EXPECTED_CONTRACT_SHA256 <- "F05E20B8DD4D46B3528AA74E11642FF6834E1BEF2E7C645909E3DE0325962E9A"
EXPECTED_EXEC_SPEC_SHA256 <- "08FD8E844C1C344B8696320D2D80F8DF7474BCA798BB871816EFE85A82E78C28"
EXPECTED_SERIES_MATRIX_SHA256 <- "9534E262B04E2F1D62C879D480317B8EB76849060CA3527668112D0024A1ADD0"

ROOT <- "E:/Leucegene"
RAW_ROOT <- file.path(ROOT, "GSE232129_RAW")
CONTRACT <- file.path(ROOT, "TP53_ALDH1A1_Leucegene_Validation_Contract_v1.txt")
EXEC_SPEC <- file.path(ROOT, "TP53_ALDH1A1_Leucegene_Execution_Specification_v1.txt")
SERIES_MATRIX <- file.path(ROOT, "GSE232129_series_matrix.txt")
MAPPING_ROOT <- file.path(ROOT, "TP53_OriginalToReanalysis_Mapping_v1")
INVENTORY_ROOT <- file.path(ROOT, "GSE232129_LocalExpressionInventory_v1")
HASH_INVENTORY <- file.path(INVENTORY_ROOT, "GSE232129_LocalExpressionFiles_SHA256_v1.tsv")
OUT_ROOT <- file.path(ROOT, "TP53_ALDH1A1_Leucegene_Analysis_v1")

POSITIVE_LABEL <- "TP53_CURATED_MUTATION_PRESENT"
COMPARISON_LABEL <- "NO_CURATED_TP53_MUTATION_REPORTED_IN_PORTAL"
TARGET_GENE <- "ALDH1A1"

stopf <- function(fmt, ...) stop(sprintf(fmt, ...), call. = FALSE)

assert_file <- function(path, label) {
  if (!file.exists(path) || dir.exists(path)) stopf("STOP: %s is missing: %s", label, path)
  invisible(path)
}

sha256_file <- function(path) {
  assert_file(path, "SHA256 input")
  out <- suppressWarnings(system2(
    "certutil",
    args = c("-hashfile", shQuote(normalizePath(path, winslash = "\\", mustWork = TRUE)), "SHA256"),
    stdout = TRUE,
    stderr = TRUE
  ))
  candidates <- gsub("[[:space:]]", "", out)
  candidates <- candidates[grepl("^[A-Fa-f0-9]{64}$", candidates)]
  if (length(candidates) != 1L) stopf("STOP: could not obtain a unique SHA256 for: %s", path)
  toupper(candidates[[1L]])
}

write_tsv <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE,
              col.names = TRUE, na = "NA", fileEncoding = "UTF-8")
}

summarize_numeric <- function(x) {
  c(
    n = length(x),
    mean = mean(x),
    sd = stats::sd(x),
    median = stats::median(x),
    q1 = unname(stats::quantile(x, 0.25, type = 7)),
    q3 = unname(stats::quantile(x, 0.75, type = 7)),
    min = min(x),
    max = max(x)
  )
}

# ---------------------------
# Identity and environment gates
# ---------------------------
if (as.character(getRversion()) != EXPECTED_R_VERSION) {
  stopf("STOP: R version mismatch. Expected %s; observed %s.", EXPECTED_R_VERSION, as.character(getRversion()))
}

for (item in list(
  c(CONTRACT, "validation contract"),
  c(EXEC_SPEC, "execution specification"),
  c(SERIES_MATRIX, "series matrix"),
  c(HASH_INVENTORY, "local-expression hash inventory")
)) assert_file(item[[1L]], item[[2L]])

if (dir.exists(OUT_ROOT) || file.exists(OUT_ROOT)) {
  stopf("STOP: clean output root is required but already exists: %s", OUT_ROOT)
}
if (!dir.exists(RAW_ROOT)) stopf("STOP: raw expression directory is missing: %s", RAW_ROOT)
if (!dir.exists(MAPPING_ROOT)) stopf("STOP: frozen mapping directory is missing: %s", MAPPING_ROOT)

observed_contract_hash <- sha256_file(CONTRACT)
observed_exec_spec_hash <- sha256_file(EXEC_SPEC)
observed_series_hash <- sha256_file(SERIES_MATRIX)

if (observed_contract_hash != EXPECTED_CONTRACT_SHA256) stopf("STOP: validation contract SHA256 mismatch.")
if (observed_exec_spec_hash != EXPECTED_EXEC_SPEC_SHA256) stopf("STOP: execution specification SHA256 mismatch.")
if (observed_series_hash != EXPECTED_SERIES_MATRIX_SHA256) stopf("STOP: series-matrix SHA256 mismatch.")

# ---------------------------
# Resolve the frozen 55-sample positive mapping
# ---------------------------
mapping_files <- list.files(MAPPING_ROOT, pattern = "\\.tsv$", full.names = TRUE, recursive = FALSE)
if (length(mapping_files) == 0L) stopf("STOP: frozen mapping directory contains no TSV files.")

mapping_candidates <- list()
for (path in mapping_files) {
  tab <- tryCatch(read.delim(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(tab) || nrow(tab) < 55L) next
  gsm_cols <- names(tab)[vapply(tab, function(z) {
    values <- unique(toupper(trimws(as.character(z))))
    values <- values[nzchar(values) & !is.na(values)]
    length(values) == 55L && all(grepl("^GSM[0-9]+$", values)) && sum(grepl("^GSM731", values)) == 55L
  }, logical(1))]
  if (length(gsm_cols) == 1L) {
    mapping_candidates[[length(mapping_candidates) + 1L]] <- list(path = path, table = tab, gsm_col = gsm_cols[[1L]])
  }
}

if (length(mapping_candidates) != 1L) {
  stopf("STOP: expected exactly one frozen 55-row re-analysis-GSM mapping table; found %d.", length(mapping_candidates))
}

mapping_source <- mapping_candidates[[1L]]
positive_gsm <- sort(unique(toupper(trimws(as.character(mapping_source$table[[mapping_source$gsm_col]])))))
positive_gsm <- positive_gsm[grepl("^GSM731[0-9]+$", positive_gsm)]
if (length(positive_gsm) != 55L) stopf("STOP: frozen positive re-analysis GSM set is not exactly 55 unique samples.")

# ---------------------------
# Verify the sealed 452-file RSEM-unstranded family
# ---------------------------
hash_inventory <- read.delim(HASH_INVENTORY, check.names = FALSE, stringsAsFactors = FALSE)
required_hash_cols <- c("Name", "GSM", "SampleID", "Kind", "Bytes", "SHA256")
if (!all(required_hash_cols %in% names(hash_inventory))) {
  stopf("STOP: local-expression hash inventory schema is incomplete.")
}

rsem_inventory <- hash_inventory[tolower(hash_inventory$Kind) == "rsem.unstranded", required_hash_cols, drop = FALSE]
rsem_inventory$GSM <- toupper(trimws(rsem_inventory$GSM))
rsem_inventory$SampleID <- toupper(trimws(rsem_inventory$SampleID))
rsem_inventory$SHA256 <- toupper(trimws(rsem_inventory$SHA256))

if (nrow(rsem_inventory) != 452L) stopf("STOP: expected 452 RSEM-unstranded inventory rows; observed %d.", nrow(rsem_inventory))
if (length(unique(rsem_inventory$GSM)) != 452L) stopf("STOP: RSEM-unstranded GSM identifiers are not one-to-one.")
if (length(unique(rsem_inventory$SampleID)) != 452L) stopf("STOP: RSEM-unstranded sample identifiers are not one-to-one.")
if (!all(positive_gsm %in% rsem_inventory$GSM)) stopf("STOP: one or more frozen TP53-positive samples lack RSEM-unstranded files.")

rsem_inventory$Path <- file.path(RAW_ROOT, rsem_inventory$Name)
missing_files <- rsem_inventory$Path[!file.exists(rsem_inventory$Path)]
if (length(missing_files) != 0L) stopf("STOP: %d frozen RSEM-unstranded files are missing.", length(missing_files))
actual_bytes <- file.info(rsem_inventory$Path)$size
if (any(is.na(actual_bytes)) || any(as.numeric(rsem_inventory$Bytes) != actual_bytes)) {
  stopf("STOP: one or more RSEM-unstranded byte sizes differ from the frozen inventory.")
}

cat("Verifying SHA256 identities for 452 RSEM-unstranded files...\n")
actual_hashes <- character(nrow(rsem_inventory))
for (i in seq_len(nrow(rsem_inventory))) {
  actual_hashes[[i]] <- sha256_file(rsem_inventory$Path[[i]])
  if (actual_hashes[[i]] != rsem_inventory$SHA256[[i]]) {
    stopf("STOP: RSEM-unstranded SHA256 mismatch: %s", rsem_inventory$Name[[i]])
  }
  if (i %% 50L == 0L || i == nrow(rsem_inventory)) cat(sprintf("  verified %d / %d\n", i, nrow(rsem_inventory)))
}

# ---------------------------
# First authorized target opening: exact ALDH1A1 row, TPM only
# ---------------------------
extract_target_tpm <- function(path, expected_gene = "ALDH1A1", expected_ensembl = "ENSG00000165092") {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L, warn = FALSE)
  if (length(header) != 1L) stopf("STOP: missing RSEM header: %s", basename(path))
  columns <- strsplit(header, "\t", fixed = TRUE)[[1L]]
  gene_idx <- match("gene_id", columns)
  tpm_idx <- match("TPM", columns)
  if (is.na(gene_idx) || is.na(tpm_idx)) stopf("STOP: required gene_id/TPM columns absent: %s", basename(path))
  if (gene_idx != 1L) stopf("STOP: gene_id is not the first RSEM column: %s", basename(path))

  hits <- character(0)
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (length(chunk) == 0L) break
    gene_ids <- sub("\t.*$", "", chunk)
    matched <- chunk[grepl(paste0("^", expected_ensembl, "(\\.[0-9]+)?$"), gene_ids)]
    if (length(matched)) hits <- c(hits, matched)
    if (length(hits) > 1L) break
  }
  if (length(hits) != 1L) stopf("STOP: expected one exact ALDH1A1 Ensembl row (%s with optional version suffix) in %s; observed %d.", expected_ensembl, basename(path), length(hits))
  fields <- strsplit(hits[[1L]], "\t", fixed = TRUE)[[1L]]
  if (length(fields) != length(columns)) stopf("STOP: target-row field count mismatch: %s", basename(path))
  if (!grepl(paste0("^", expected_ensembl, "(\\.[0-9]+)?$"), fields[[gene_idx]])) stopf("STOP: non-ALDH1A1 Ensembl target identifier encountered: %s", basename(path))
  value <- suppressWarnings(as.numeric(fields[[tpm_idx]]))
  if (length(value) != 1L || is.na(value) || !is.finite(value) || value < 0) {
    stopf("STOP: invalid ALDH1A1 TPM value in %s", basename(path))
  }
  value
}

cat("Opening the frozen ALDH1A1 TPM endpoint in 452 files...\n")
tpm <- numeric(nrow(rsem_inventory))
for (i in seq_len(nrow(rsem_inventory))) {
  tpm[[i]] <- extract_target_tpm(rsem_inventory$Path[[i]], TARGET_GENE)
  if (i %% 50L == 0L || i == nrow(rsem_inventory)) cat(sprintf("  extracted %d / %d\n", i, nrow(rsem_inventory)))
}

analysis <- data.frame(
  GSM = rsem_inventory$GSM,
  SampleID = rsem_inventory$SampleID,
  PortalTP53Class = ifelse(rsem_inventory$GSM %in% positive_gsm, POSITIVE_LABEL, COMPARISON_LABEL),
  ALDH1A1_TPM = tpm,
  ALDH1A1_log2_TPM_plus_1 = log2(tpm + 1),
  stringsAsFactors = FALSE
)
analysis <- analysis[order(analysis$GSM), , drop = FALSE]

if (nrow(analysis) != 452L || anyDuplicated(analysis$GSM)) stopf("STOP: final endpoint table is not one-row-per-sample for 452 samples.")
if (sum(analysis$PortalTP53Class == POSITIVE_LABEL) != 55L) stopf("STOP: final positive group is not n=55.")
if (sum(analysis$PortalTP53Class == COMPARISON_LABEL) != 397L) stopf("STOP: final comparison group is not n=397.")
if (any(!is.finite(analysis$ALDH1A1_TPM)) || any(analysis$ALDH1A1_TPM < 0)) stopf("STOP: endpoint table contains invalid TPM values.")

pos <- analysis$ALDH1A1_log2_TPM_plus_1[analysis$PortalTP53Class == POSITIVE_LABEL]
cmp <- analysis$ALDH1A1_log2_TPM_plus_1[analysis$PortalTP53Class == COMPARISON_LABEL]
pos_tpm <- analysis$ALDH1A1_TPM[analysis$PortalTP53Class == POSITIVE_LABEL]
cmp_tpm <- analysis$ALDH1A1_TPM[analysis$PortalTP53Class == COMPARISON_LABEL]

if (length(pos) != 55L || length(cmp) != 397L) stopf("STOP: analysis group sizes differ from the frozen 55/397 population.")

# ---------------------------
# Frozen primary and robustness analyses
# ---------------------------
delta_mean <- mean(pos) - mean(cmp)
ratio_scale <- 2^delta_mean
welch_one <- stats::t.test(pos, cmp, alternative = "greater", var.equal = FALSE, conf.level = 0.95)
welch_two <- stats::t.test(pos, cmp, alternative = "two.sided", var.equal = FALSE, conf.level = 0.95)
wilcox_one <- suppressWarnings(stats::wilcox.test(pos, cmp, alternative = "greater", exact = FALSE, correct = TRUE))
auc_probability_superiority <- unname(wilcox_one$statistic) / (length(pos) * length(cmp))

pos_summary <- summarize_numeric(pos)
cmp_summary <- summarize_numeric(cmp)
pos_tpm_summary <- summarize_numeric(pos_tpm)
cmp_tpm_summary <- summarize_numeric(cmp_tpm)

pos_detect_n <- sum(pos_tpm > 0)
cmp_detect_n <- sum(cmp_tpm > 0)
pos_detect_fraction <- mean(pos_tpm > 0)
cmp_detect_fraction <- mean(cmp_tpm > 0)
detect_fraction_difference <- pos_detect_fraction - cmp_detect_fraction

loo <- vector("list", length(pos))
pos_ids <- analysis$GSM[analysis$PortalTP53Class == POSITIVE_LABEL]
for (i in seq_along(pos)) {
  reduced <- pos[-i]
  tt <- stats::t.test(reduced, cmp, alternative = "greater", var.equal = FALSE)
  loo[[i]] <- data.frame(
    OmittedGSM = pos_ids[[i]],
    PositiveN = length(reduced),
    ComparisonN = length(cmp),
    DeltaMean = mean(reduced) - mean(cmp),
    WelchOneSidedP = unname(tt$p.value),
    stringsAsFactors = FALSE
  )
}
loo <- do.call(rbind, loo)

interpretation <- if (delta_mean < 0) {
  "OPPOSITE_DIRECTION"
} else if (is.finite(welch_one$p.value) && welch_one$p.value < 0.05) {
  "SUPPORTIVE"
} else {
  "NON_SUPPORTIVE"
}

# ---------------------------
# Write sealed outputs only after all gates and analyses pass
# ---------------------------
dir.create(OUT_ROOT, recursive = FALSE, showWarnings = FALSE)
if (!dir.exists(OUT_ROOT)) stopf("STOP: could not create analysis output root: %s", OUT_ROOT)

sample_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_SampleLevel_v1.tsv")
primary_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_PrimaryResult_v1.tsv")
group_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_GroupSummaries_v1.tsv")
robust_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_RobustnessSummary_v1.tsv")
loo_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_LeaveOnePositiveOut_v1.tsv")
qc_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_ExecutionQC_v1.tsv")
provenance_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_InputProvenance_v1.tsv")
result_file <- file.path(OUT_ROOT, "Leucegene_ALDH1A1_Result_v1.txt")
manifest_file <- file.path(OUT_ROOT, "SHA256SUMS_Leucegene_ALDH1A1_Analysis_v1.txt")

write_tsv(analysis, sample_file)

primary <- data.frame(
  Candidate_ID = "LEUCEGENE_GSE232129",
  Endpoint = "ALDH1A1",
  Representation = "RSEM unstranded TPM",
  Transformation = "log2(TPM + 1)",
  PositiveLabel = POSITIVE_LABEL,
  PositiveN = length(pos),
  ComparisonLabel = COMPARISON_LABEL,
  ComparisonN = length(cmp),
  DeltaMean = delta_mean,
  RatioScale_2PowDeltaMean = ratio_scale,
  WelchOneSidedP = unname(welch_one$p.value),
  WelchTwoSidedP = unname(welch_two$p.value),
  WelchTwoSidedCI95_Lower = unname(welch_two$conf.int[[1L]]),
  WelchTwoSidedCI95_Upper = unname(welch_two$conf.int[[2L]]),
  WelchT = unname(welch_one$statistic),
  WelchDF = unname(welch_one$parameter),
  PrespecifiedDirection = "positive minus comparison > 0",
  Interpretation = interpretation,
  stringsAsFactors = FALSE
)
write_tsv(primary, primary_file)

group_summaries <- rbind(
  data.frame(Group = POSITIVE_LABEL, Scale = "log2(TPM + 1)", as.list(pos_summary), stringsAsFactors = FALSE),
  data.frame(Group = COMPARISON_LABEL, Scale = "log2(TPM + 1)", as.list(cmp_summary), stringsAsFactors = FALSE),
  data.frame(Group = POSITIVE_LABEL, Scale = "raw TPM", as.list(pos_tpm_summary), stringsAsFactors = FALSE),
  data.frame(Group = COMPARISON_LABEL, Scale = "raw TPM", as.list(cmp_tpm_summary), stringsAsFactors = FALSE)
)
write_tsv(group_summaries, group_file)

robustness <- data.frame(
  WilcoxonOneSidedP = unname(wilcox_one$p.value),
  WilcoxonW = unname(wilcox_one$statistic),
  ProbabilityOfSuperiority = auc_probability_superiority,
  RawTPMMeanDifference = mean(pos_tpm) - mean(cmp_tpm),
  RawTPMMedianDifference = stats::median(pos_tpm) - stats::median(cmp_tpm),
  PositiveDetectedN = pos_detect_n,
  PositiveDetectionFraction = pos_detect_fraction,
  ComparisonDetectedN = cmp_detect_n,
  ComparisonDetectionFraction = cmp_detect_fraction,
  DetectionFractionDifference = detect_fraction_difference,
  LOOIterations = nrow(loo),
  LOOMinDeltaMean = min(loo$DeltaMean),
  LOOMaxDeltaMean = max(loo$DeltaMean),
  LOOPositiveDirectionCount = sum(loo$DeltaMean > 0),
  LOOWelchOneSidedPBelow0_05_Count = sum(loo$WelchOneSidedP < 0.05),
  stringsAsFactors = FALSE
)
write_tsv(robustness, robust_file)
write_tsv(loo, loo_file)

qc <- data.frame(
  Metric = c(
    "RVersion", "ContractSHA256", "ExecutionSpecificationSHA256", "SeriesMatrixSHA256",
    "MappingSource", "MappingGSMColumn", "RSEMUnstrandedFiles", "RSEMHashesVerified",
    "EndpointRows", "PositiveN", "ComparisonN", "ExactALDH1A1RowsPerFile", "MissingTPM",
    "OutputInterpretation", "OtherGenesReported", "ComplementCalledTP53WT"
  ),
  Value = c(
    as.character(getRversion()), observed_contract_hash, observed_exec_spec_hash, observed_series_hash,
    basename(mapping_source$path), mapping_source$gsm_col, nrow(rsem_inventory), length(actual_hashes),
    nrow(analysis), length(pos), length(cmp), "1", sum(is.na(analysis$ALDH1A1_TPM)),
    interpretation, "NO", "NO"
  ),
  stringsAsFactors = FALSE
)
write_tsv(qc, qc_file)

provenance <- data.frame(
  Input = c("ValidationContract", "ExecutionSpecification", "SeriesMatrix", "PositiveMapping", "ExpressionHashInventory"),
  Path = c(CONTRACT, EXEC_SPEC, SERIES_MATRIX, mapping_source$path, HASH_INVENTORY),
  SHA256 = c(observed_contract_hash, observed_exec_spec_hash, observed_series_hash,
             sha256_file(mapping_source$path), sha256_file(HASH_INVENTORY)),
  stringsAsFactors = FALSE
)
write_tsv(provenance, provenance_file)

result_lines <- c(
  "TP53-ALDH1A1 LEUCEGENE ANALYSIS RESULT v1",
  "",
  sprintf("Interpretation: %s", interpretation),
  sprintf("Positive group: %s (n=%d)", POSITIVE_LABEL, length(pos)),
  sprintf("Comparison group: %s (n=%d)", COMPARISON_LABEL, length(cmp)),
  "Comparison group called TP53_WT: NO",
  "Expression endpoint: ALDH1A1 RSEM-unstranded TPM",
  "Transformation: log2(TPM + 1)",
  sprintf("Delta_mean: %.17g", delta_mean),
  sprintf("2^Delta_mean: %.17g", ratio_scale),
  sprintf("Welch one-sided p: %.17g", welch_one$p.value),
  sprintf("Welch two-sided p: %.17g", welch_two$p.value),
  sprintf("Welch two-sided 95%% CI: [%.17g, %.17g]", welch_two$conf.int[[1L]], welch_two$conf.int[[2L]]),
  sprintf("Wilcoxon one-sided p: %.17g", wilcox_one$p.value),
  sprintf("LOO positive-direction iterations: %d / 55", sum(loo$DeltaMean > 0)),
  sprintf("LOO one-sided p<0.05 iterations: %d / 55", sum(loo$WelchOneSidedP < 0.05)),
  "",
  "END OF TP53-ALDH1A1 LEUCEGENE ANALYSIS RESULT v1"
)
writeLines(result_lines, con = result_file, useBytes = TRUE)

output_files <- c(sample_file, primary_file, group_file, robust_file, loo_file, qc_file, provenance_file, result_file)
output_hashes <- vapply(output_files, sha256_file, character(1))
manifest_lines <- sprintf("%s  %s", output_hashes, basename(output_files))
writeLines(manifest_lines, con = manifest_file, useBytes = TRUE)

# Independent output-hash verification.
manifest_read <- readLines(manifest_file, warn = FALSE)
output_hash_mismatches <- 0L
for (line in manifest_read) {
  m <- regexec("^([A-Fa-f0-9]{64})  (.+)$", line)
  parts <- regmatches(line, m)[[1L]]
  if (length(parts) != 3L) {
    output_hash_mismatches <- output_hash_mismatches + 1L
    next
  }
  path <- file.path(OUT_ROOT, parts[[3L]])
  if (!file.exists(path) || sha256_file(path) != toupper(parts[[2L]])) {
    output_hash_mismatches <- output_hash_mismatches + 1L
  }
}
if (output_hash_mismatches != 0L) stopf("STOP: %d output hash mismatch(es) detected.", output_hash_mismatches)

cat("\n=== LEUCEGENE TP53-ALDH1A1 ANALYSIS COMPLETE ===\n\n")
print(data.frame(
  Candidate_ID = "LEUCEGENE_GSE232129",
  Endpoint = TARGET_GENE,
  PositiveN = length(pos),
  ComparisonN = length(cmp),
  DeltaMean = delta_mean,
  RatioScale_2PowDeltaMean = ratio_scale,
  WelchOneSidedP = unname(welch_one$p.value),
  WelchTwoSidedP = unname(welch_two$p.value),
  WilcoxonOneSidedP = unname(wilcox_one$p.value),
  LOOPositiveDirection = sprintf("%d/55", sum(loo$DeltaMean > 0)),
  LOOSignificant = sprintf("%d/55", sum(loo$WelchOneSidedP < 0.05)),
  Interpretation = interpretation,
  ComplementCalledTP53WT = "NO",
  OutputHashMismatches = output_hash_mismatches,
  OutputRoot = OUT_ROOT,
  check.names = FALSE
), row.names = FALSE)

cat("\nPASS: frozen Leucegene ALDH1A1-only analysis executed and sealed.\n")
