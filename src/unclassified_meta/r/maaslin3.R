#!/usr/bin/env Rscript
# Differential abundance with MaAsLin 3 (maaslin3::maaslin3) for `unclassified-meta da-robustness`.
#
# Usage: Rscript maaslin3.R --counts counts.tsv --metadata metadata.tsv --group group --outdir out \
#          [--formula "group + batch"] [--reference-level control] [--rand-formula "(1|unit)"]
#          [--alpha 0.05] [--p-adjust BH] [--threads 1] [--seed 1] [--zero-threshold 0]
#          [--small-random-effects]
#
# Writes outdir/results.tsv (feature_id, term, effect, se, ci_low, ci_high, stat, p, q, effect_definition)
# containing the ABUNDANCE (linear) component for cross-method concordance, plus outdir/maaslin3_all_results.tsv
# preserving both abundance and prevalence (logistic) components, session_info.txt, and warnings.txt.
#
# What the numbers are: MaAsLin 3 (TSS normalization + log2 transform on raw counts > --zero-threshold;
# raw counts <= --zero-threshold are zeroed before TSS so zero_threshold = 0 can be passed to maaslin3 without
# re-applying the raw threshold to TSS proportions) fits linear / linear-mixed abundance models and logistic
# prevalence models. Median comparison is enabled for abundance models (median_comparison_abundance = TRUE,
# subtract_median = TRUE). The coefficient and individual p-value refer to the median contrast.
# The package reports stderr for the original coefficient. Its contrast variance is unavailable.
# MaAsLin 3's own feature filters are off (min_abundance = 0, min_prevalence = 0, min_variance = 0) because
# da-robustness applies one shared prevalence filter in Python. maaslin3() runs with correction = "BH" and
# per-term q-values in results.tsv are adjusted with p.adjust(..., --p-adjust) across the abundance component
# (matching aldex2.R and linda.R); joint abundance+prevalence statistics remain in maaslin3_all_results.tsv.

um_r_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE)) else "."
})
source(file.path(um_r_dir, "batch.R"), local = TRUE)

args <- commandArgs(trailingOnly = TRUE)
um_check_supports_batch(args)

defaults <- list(counts = NULL, metadata = NULL, group = NULL, formula = NULL, `reference-level` = NULL,
                 alpha = "0.05", `p-adjust` = "BH", threads = "1", outdir = "maaslin3",
                 `rand-formula` = NULL, seed = "1", `zero-threshold` = "0",
                 `small-random-effects` = FALSE, batch = NULL)
bool_keys <- c("small-random-effects")
required <- c("counts", "metadata", "group")
opt <- um_parse_args(args, defaults, bool_keys, required)
um_load_packages("maaslin3")

run_one <- function(opt) {
  dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
  warn <- character(0)
  one_line <- function(x) gsub("\\s+", " ", trimws(x))
  note <- function(...) { m <- one_line(paste0(...)); warn <<- c(warn, m); message("WARNING: ", m) }

  inp <- um_prepare_inputs(opt, note)
  mat <- inp$mat; meta <- inp$meta; group <- inp$group; formula <- inp$formula
  rvars <- inp$rvars; n_group <- inp$n_group; fml <- inp$fml
  if (nrow(mat) < 2) stop("fewer than 2 features; nothing to test")

  p_adj_method <- match.arg(opt$`p-adjust`, p.adjust.methods)
  zero_thr <- suppressWarnings(as.numeric(opt$`zero-threshold`))
  if (!is.finite(zero_thr) || zero_thr < 0)
    stop("--zero-threshold must be a finite number >= 0, got ", opt$`zero-threshold`)
  # Apply --zero-threshold in raw-count space before TSS so maaslin3::maaslin_filter() does not re-apply it to [0, 1] proportions (#22).
  if (zero_thr > 0) {
    n_zeroed <- sum(mat > 0 & mat <= zero_thr)
    mat[mat <= zero_thr] <- 0
    if (n_zeroed > 0L)
      note("zeroed ", n_zeroed, " count entry(ies) <= --zero-threshold (", zero_thr, ") before TSS normalization")
  }
  if (!any(rowSums(mat > 0) > 0))
    stop("no non-zero counts remain after applying --zero-threshold ", zero_thr, "; nothing to test")
  all_zero_f <- rowSums(mat > 0) == 0
  if (any(all_zero_f))
    note(sum(all_zero_f), " feature(s) have all-zero counts",
         if (zero_thr > 0) paste0(" after applying --zero-threshold ", zero_thr) else "",
         ": ", paste(head(rownames(mat)[all_zero_f], 10), collapse = ", "),
         if (sum(all_zero_f) > 10) ", ..." else "")

  small_re <- isTRUE(opt$`small-random-effects`)
  if (!small_re && length(rvars)) {
    min_avg <- min(vapply(rvars, function(u) nrow(meta) / max(1L, nlevels(factor(meta[[u]]))), numeric(1)))
    if (min_avg < 4) {
      small_re <- TRUE
      note("auto-enabled small_random_effects=TRUE because average observations per random-effect level (",
           sprintf("%.2f", min_avg), ") < 4")
    }
  }

  raw_dir <- file.path(opt$outdir, "maaslin3_raw")
  dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
  input_df <- as.data.frame(t(mat), check.names = FALSE)
  meta_df <- as.data.frame(meta, check.names = FALSE)
  ref_arg <- paste0(group, ",", levels(meta[[group]])[1])

  set.seed(as.integer(opt$seed))
  fit <- withCallingHandlers(
    suppressMessages(maaslin3::maaslin3(
      input_data = input_df,
      input_metadata = meta_df,
      output = raw_dir,
      formula = fml,
      reference = ref_arg,
      min_abundance = 0,
      min_prevalence = 0,
      max_prevalence = 1.01,
      zero_threshold = 0,
      min_variance = 0,
      max_significance = as.numeric(opt$alpha),
      normalization = "TSS",
      transform = "LOG",
      correction = "BH",
      median_comparison_abundance = TRUE,
      median_comparison_prevalence = FALSE,
      subtract_median = TRUE,
      small_random_effects = small_re,
      warn_prevalence = FALSE,
      plot_summary_plot = FALSE,
      plot_associations = FALSE,
      save_models = FALSE,
      cores = as.integer(opt$threads),
      verbosity = "ERROR"
    )),
    warning = function(w) {
      warn <<- c(warn, one_line(paste0("MaAsLin 3: ", conditionMessage(w))))
      invokeRestart("muffleWarning")
    }
  )

  all_raw <- file.path(raw_dir, "all_results.tsv")
  if (file.exists(all_raw)) {
    file.copy(all_raw, file.path(opt$outdir, "maaslin3_all_results.tsv"), overwrite = TRUE)
  } else {
    parts <- Filter(Negate(is.null), list(fit$fit_data_abundance$results, fit$fit_data_prevalence$results))
    if (length(parts)) {
      write.table(do.call(rbind, parts), file.path(opt$outdir, "maaslin3_all_results.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
    }
  }
  unlink(raw_dir, recursive = TRUE)

  ab <- if (!is.null(fit$fit_data_abundance) && !is.null(fit$fit_data_abundance$results)) {
    fit$fit_data_abundance$results
  } else {
    stop("MaAsLin 3 returned no abundance fit results")
  }

  mm <- model.matrix(as.formula(paste("~", formula)), meta)
  mm_terms <- setdiff(colnames(mm), "(Intercept)")

  # Map MaAsLin 3 (name, metadata, value) to R model.matrix column names cleanly.
  term_col <- if ("name" %in% names(ab)) as.character(ab$name) else paste0(ab$metadata, ab$value)
  mapped_term <- vapply(seq_len(nrow(ab)), function(i) {
    cand1 <- term_col[i]
    if (cand1 %in% mm_terms) return(cand1)
    cand2 <- paste0(ab$metadata[i], ab$value[i])
    if (cand2 %in% mm_terms) return(cand2)
    cand3 <- as.character(ab$metadata[i])
    if (cand3 %in% mm_terms) return(cand3)
    cand1
  }, character(1))
  ab$.term <- mapped_term
  ab <- ab[ab$.term %in% mm_terms, , drop = FALSE]
  if (!nrow(ab)) stop("MaAsLin 3 returned no abundance coefficients for model terms ", paste(mm_terms, collapse = ", "))

  # Preserve small_random_effects informational note while masking real fitting errors.
  err_col <- if ("error" %in% names(ab)) as.character(ab$error) else rep(NA_character_, nrow(ab))
  soft_msg <- "small_random_effects=TRUE"
  is_err <- !is.na(err_col) & nzchar(trimws(err_col)) & !grepl(soft_msg, err_col, fixed = TRUE)

  p_raw <- suppressWarnings(as.numeric(if ("pval_individual" %in% names(ab)) ab$pval_individual else ab$pval))
  coef_raw <- suppressWarnings(as.numeric(ab$coef))
  if (!"null_hypothesis" %in% names(ab))
    stop("MaAsLin 3 abundance results are missing the tested median (null_hypothesis)")
  tested_median <- suppressWarnings(as.numeric(ab$null_hypothesis))
  unassessed <- is_err | !is.finite(tested_median) | !is.finite(p_raw) | !is.finite(coef_raw)
  coef_raw[unassessed] <- NA_real_
  p_raw[unassessed] <- NA_real_

  def <- paste0("MaAsLin 3 linear abundance coefficient (log2 TSS + median comparison, subtract_median=TRUE; ",
                "raw count zero_threshold=", zero_thr, "). Median contrast variance unavailable; ",
                "SE, statistic and confidence limits unassessed.")
  rows <- list()
  for (t in mm_terms) {
    mask <- ab$.term == t
    if (!any(mask)) next
    sub_df <- ab[mask, , drop = FALSE]
    eff <- coef_raw[mask]
    pv <- p_raw[mask]
    qv <- rep(NA_real_, length(pv))
    fin_p <- is.finite(pv)
    if (any(fin_p)) qv[fin_p] <- p.adjust(pv[fin_p], method = p_adj_method)
    rows[[t]] <- data.frame(
      feature_id = as.character(sub_df$feature),
      term = t,
      effect = eff,
      se = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      stat = NA_real_,
      p = pv,
      q = qv,
      effect_definition = def,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }
  missing_terms <- setdiff(mm_terms, names(rows))
  if (length(missing_terms)) note("MaAsLin 3 reported no coefficient for term(s) ", paste(missing_terms, collapse = ", "))
  if (!length(rows)) stop("MaAsLin 3 returned no coefficients for model terms ", paste(mm_terms, collapse = ", "))
  res <- do.call(rbind, rows)
  write.table(res, file.path(opt$outdir, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  header <- c(
    paste0("# MaAsLin 3, maaslin3 ", as.character(packageVersion("maaslin3")), ", ", R.version.string),
    paste0("# formula: ", fml, "; group: ", group, " (reference level: ", levels(meta[[group]])[1],
           "); samples per group: ", paste(names(n_group), n_group, sep = "=", collapse = ", ")),
    paste0("# features: ", nrow(mat), "; zero_threshold=", zero_thr, "; normalization=TSS; transform=LOG; ",
           "median_comparison_abundance=TRUE; subtract_median=TRUE; small_random_effects=", small_re,
           "; p.adjust=", p_adj_method, "; alpha=", opt$alpha)
  )
  writeLines(c(header, "", capture.output(sessionInfo())), file.path(opt$outdir, "session_info.txt"))
  writeLines(if (length(warn)) warn else "none", file.path(opt$outdir, "warnings.txt"))
  message("results: ", file.path(opt$outdir, "results.tsv"))
  invisible(file.path(opt$outdir, "results.tsv"))
}

if (!is.null(opt$batch)) {
  um_run_batch(opt$batch, defaults, bool_keys, required, run_one)
} else {
  run_one(opt)
}
