#!/usr/bin/env Rscript
# Differential abundance with ALDEx2 (aldex.clr + aldex.glm) for `unclassified-meta da-robustness`.
#
# Usage: Rscript aldex2.R --counts counts.tsv --metadata metadata.tsv --group group --outdir out \
#          [--formula "group + batch"] [--reference-level control] [--alpha 0.05] [--p-adjust BH]
#          [--mc-samples 128] [--seed 1] [--threads 1] [--rand-formula "(1|unit)"]
#
# Writes outdir/results.tsv (feature_id, term, effect, se, ci_low, ci_high, stat, p, q, effect_definition),
# session_info.txt and warnings.txt.
#
# What the numbers are: aldex.clr draws --mc-samples Dirichlet Monte-Carlo instances of each sample's composition
# (the sampling of reads given an INTEGER table), takes the centred log-ratio (log2, denom = "all") of each, and
# aldex.glm fits the model-matrix glm to every instance. effect / se / stat / p are ALDEx2's means over the
# instances (p is the mean of the per-instance glm t-test p-values, as ALDEx2 reports it; it is not a pooled test).
# q = p.adjust(p, --p-adjust) within each term.
# Limits, written to warnings.txt when they apply:
#  - counts are rounded to integers (EM expected counts are fractional; the Dirichlet model needs integers);
#    read-assignment uncertainty therefore does not enter ALDEx2 itself, only through the bootstrap / realization
#    tables that da-robustness refits;
#  - aldex.glm has no random effects: --rand-formula is ignored and the fixed-effects formula alone is fitted
#    (repeated samples of one unit are then treated as independent; the report says so);
#  - no prevalence filter here: da-robustness filters the features in Python, once, for all methods.

um_r_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE)) else "."
})
source(file.path(um_r_dir, "batch.R"), local = TRUE)

args <- commandArgs(trailingOnly = TRUE)
um_check_supports_batch(args)

defaults <- list(counts = NULL, metadata = NULL, group = NULL, formula = NULL, `reference-level` = NULL,
                 alpha = "0.05", `p-adjust` = "BH", threads = "1", outdir = "aldex2",
                 `rand-formula` = NULL, seed = "1", `mc-samples` = "128", batch = NULL)
bool_keys <- character(0)
required <- c("counts", "metadata", "group")
opt <- um_parse_args(args, defaults, bool_keys, required)
um_load_packages("ALDEx2")

run_one <- function(opt) {
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
warn <- character(0)
one_line <- function(x) gsub("\\s+", " ", trimws(x))
note <- function(...) { m <- one_line(paste0(...)); warn <<- c(warn, m); message("WARNING: ", m) }

inp <- um_prepare_inputs(opt, note, allow_random = FALSE, ignore_random_label = "ALDEx2 (aldex.glm)")
mat <- inp$mat; meta <- inp$meta; group <- inp$group; formula <- inp$formula; n_group <- inp$n_group

if (any(abs(mat - round(mat)) > 1e-9))
  note("counts were rounded to integers for ALDEx2 (EM expected counts are fractional; the Dirichlet Monte Carlo ",
       "models read sampling of an integer table and not the read-assignment uncertainty)")
reads <- round(mat)
keep <- rowSums(reads) > 0
if (any(!keep)) note(sum(!keep), " feature(s) with no reads after rounding were not tested: ",
                     paste(head(rownames(reads)[!keep], 10), collapse = ", "), if (sum(!keep) > 10) ", ..." else "")
reads <- reads[keep, , drop = FALSE]
if (nrow(reads) < 2) stop("fewer than 2 features with reads; nothing to test")
storage.mode(reads) <- "integer"
mm <- model.matrix(as.formula(paste("~", formula)), meta)
mc <- as.integer(opt$`mc-samples`)
set.seed(as.integer(opt$seed))
catch <- function(expr) withCallingHandlers(expr, warning = function(w) {
  warn <<- c(warn, one_line(paste0("ALDEx2: ", conditionMessage(w)))); invokeRestart("muffleWarning") })
clr <- catch(aldex.clr(as.data.frame(reads), mm, mc.samples = mc, denom = "all", verbose = FALSE,
                       useMC = as.integer(opt$threads) > 1))
# a data frame that keeps aldex.glm's (partly duplicated) column names; [[ ]] takes the first of a name
glm_res <- as.data.frame(catch(aldex.glm(clr)), check.names = FALSE)   # the design comes from clr (aldex.clr(..., mm))

# aldex.glm column names differ between releases: "term:Est", "term:SE", "term:t.val", "term:pval" in 1.42 (that
# "term:pval" is ALDEx2's two-sided p from the Monte-Carlo-averaged one-sided p-values; "term:pval.padj" is its own
# adjustment, not used), "term::Est" in some releases, "model.term Estimate" in older ones
pick <- function(term, new, old) {
  for (nm in c(paste0(term, ":", new), paste0(term, "::", new), paste0("model.", term, " ", old)))
    if (nm %in% names(glm_res)) return(glm_res[[nm]])
  NULL
}
terms <- setdiff(colnames(mm), "(Intercept)")
alpha <- as.numeric(opt$alpha)
# aldex.glm's per-instance tests are lm t tests with the residual df of the model matrix: the interval uses the
# same t reference, so it agrees with p (a normal quantile would be too narrow with few samples)
tq <- qt(0.975, max(1, nrow(mm) - qr(mm)$rank))
def <-"ALDEx2 aldex.glm coefficient on the CLR scale (log2; mean over Monte-Carlo Dirichlet instances)"
rows <- list()
for (t in terms) {
  est <- pick(t, "Est", "Estimate"); se <- pick(t, "SE", "Std. Error")
  st <- pick(t, "t.val", "t value"); p <- pick(t, "pval", "Pr(>|t|)")
  if (is.null(est) || is.null(p)) {
    note("aldex.glm reported no coefficient for term '", t, "' (columns: ", paste(head(names(glm_res), 12), collapse = ", "), ")")
    next
  }
  if (is.null(se)) se <- rep(NA_real_, length(est))
  if (is.null(st)) st <- rep(NA_real_, length(est))
  rows[[t]] <- data.frame(feature_id = rownames(glm_res), term = t, effect = est, se = se,
                          ci_low = est - tq * se, ci_high = est + tq * se,
                          stat = st, p = p, q = p.adjust(p, method = opt$`p-adjust`), effect_definition = def,
                          check.names = FALSE, stringsAsFactors = FALSE)
}
if (!length(rows)) stop("aldex.glm returned no coefficients for the model terms ", paste(terms, collapse = ", "))
res <- do.call(rbind, rows)
write.table(res, file.path(opt$outdir, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
header <- c(paste0("# ALDEx2 ", as.character(packageVersion("ALDEx2")), ", ", R.version.string),
            paste0("# formula: ~ ", formula, "; group: ", group, " (reference level: ", levels(meta[[group]])[1],
                   "); samples per group: ", paste(names(n_group), n_group, sep = "=", collapse = ", ")),
            paste0("# features tested: ", nrow(reads), "; mc.samples=", mc, "; denom=all; seed=", opt$seed,
                   "; p.adjust=", opt$`p-adjust`, "; alpha=", alpha))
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
