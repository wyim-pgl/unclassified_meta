#!/usr/bin/env Rscript
# Differential abundance with LinDA (MicrobiomeStat::linda) for `unclassified-meta da-robustness`.
#
# Usage: Rscript linda.R --counts counts.tsv --metadata metadata.tsv --group group --outdir out \
#          [--formula "group + batch"] [--reference-level control] [--rand-formula "(1|unit)"]
#          [--alpha 0.05] [--p-adjust BH] [--threads 1] [--seed 1]
#
# Writes outdir/results.tsv (feature_id, term, effect, se, ci_low, ci_high, stat, p, q, effect_definition),
# session_info.txt and warnings.txt.
#
# What the numbers are: LinDA fits a linear (or, with --rand-formula, linear mixed) model to the CLR of the counts
# (zeros handled with LinDA's pseudo-count, adaptive), then removes the compositional bias from the coefficients
# (mode of the coefficient distribution). effect = log2FoldChange (the bias-corrected CLR-scale coefficient, log2),
# se = lfcSE, stat, p = pvalue and q = padj with --p-adjust, all as LinDA reports them; ci = effect +- t(0.975, df) se.
# LinDA's own filters are switched off (prev.filter = 0, mean.abund.filter = 0, max.abund.filter = 0):
# da-robustness filters the features once, in Python, for all methods. Fractional (EM expected) counts are
# accepted as they are (feature.dat.type = "count"); LinDA's winsorization of outliers (is.winsor, default) stays on.

um_r_dir <- local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f)) dirname(gsub("~+~", " ", sub("^--file=", "", f[1]), fixed = TRUE)) else "."
})
source(file.path(um_r_dir, "batch.R"), local = TRUE)

args <- commandArgs(trailingOnly = TRUE)
um_check_supports_batch(args)

defaults <- list(counts = NULL, metadata = NULL, group = NULL, formula = NULL, `reference-level` = NULL,
                 alpha = "0.05", `p-adjust` = "BH", threads = "1", outdir = "linda",
                 `rand-formula` = NULL, seed = "1", batch = NULL)
bool_keys <- character(0)
required <- c("counts", "metadata", "group")
opt <- um_parse_args(args, defaults, bool_keys, required)
um_load_packages("MicrobiomeStat")

run_one <- function(opt) {
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
warn <- character(0)
one_line <- function(x) gsub("\\s+", " ", trimws(x))
note <- function(...) { m <- one_line(paste0(...)); warn <<- c(warn, m); message("WARNING: ", m) }

inp <- um_prepare_inputs(opt, note)
mat <- inp$mat; meta <- inp$meta; group <- inp$group; formula <- inp$formula; n_group <- inp$n_group; fml <- inp$fml
if (nrow(mat) < 2) stop("fewer than 2 features; nothing to test")
lin_args <- list(feature.dat = mat, meta.dat = meta, formula = fml, feature.dat.type = "count",
                 prev.filter = 0, mean.abund.filter = 0, max.abund.filter = 0,
                 alpha = as.numeric(opt$alpha), p.adj.method = opt$`p-adjust`, n.cores = as.integer(opt$threads),
                 verbose = FALSE)
lin_args <- lin_args[names(lin_args) %in% names(formals(MicrobiomeStat::linda))]
# a linda() without p.adj.method would silently use its own adjustment: then q is computed here from its p values
own_adjust <- !"p.adj.method" %in% names(lin_args)
if (own_adjust) note("this MicrobiomeStat linda() has no p.adj.method; q = p.adjust(pvalue, '", opt$`p-adjust`,
                     "') computed by linda.R")
set.seed(as.integer(opt$seed))
fit <- withCallingHandlers(suppressMessages(do.call(MicrobiomeStat::linda, lin_args)),
                           warning = function(w) { warn <<- c(warn, one_line(paste0("LinDA: ", conditionMessage(w))))
                                                   invokeRestart("muffleWarning") })
mm_terms <- setdiff(colnames(model.matrix(as.formula(paste("~", formula)), meta)), "(Intercept)")
def <- "LinDA bias-corrected CLR-scale coefficient (log2)"
rows <- list()
for (t in names(fit$output)) {
  d <- fit$output[[t]]
  if (!t %in% mm_terms) next
  df_t <- if ("df" %in% names(d)) d$df else rep(Inf, nrow(d))
  tq <- qt(0.975, df_t)
  rows[[t]] <- data.frame(feature_id = rownames(d), term = t, effect = d$log2FoldChange, se = d$lfcSE,
                          ci_low = d$log2FoldChange - tq * d$lfcSE, ci_high = d$log2FoldChange + tq * d$lfcSE,
                          stat = d$stat, p = d$pvalue,
                          q = if (own_adjust) p.adjust(d$pvalue, method = opt$`p-adjust`) else d$padj,
                          effect_definition = def,
                          check.names = FALSE, stringsAsFactors = FALSE)
}
missing_terms <- setdiff(mm_terms, names(rows))
if (length(missing_terms)) note("LinDA reported no coefficient for term(s) ", paste(missing_terms, collapse = ", "))
if (!length(rows)) stop("LinDA returned no coefficients for the model terms ", paste(mm_terms, collapse = ", "))
res <- do.call(rbind, rows)
write.table(res, file.path(opt$outdir, "results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
header <- c(paste0("# LinDA, MicrobiomeStat ", as.character(packageVersion("MicrobiomeStat")), ", ", R.version.string),
            paste0("# formula: ", fml, "; group: ", group, " (reference level: ", levels(meta[[group]])[1],
                   "); samples per group: ", paste(names(n_group), n_group, sep = "=", collapse = ", ")),
            paste0("# features: ", nrow(mat), "; prev.filter=0; mean.abund.filter=0; p.adj.method=", opt$`p-adjust`,
                   "; alpha=", opt$alpha))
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
