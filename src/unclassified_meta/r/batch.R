# Shared CLI parsing, input preparation, and persistent single-process batch runner for R DA workers.

um_check_supports_batch <- function(args) {
  if ("--supports-batch" %in% args) {
    cat("BATCH_OK\n")
    quit(save = "no", status = 0)
  }
}

# Exit 78 identifies failure before any fit has read its job-specific data.
um_load_packages <- function(packages) {
  tryCatch(
    suppressPackageStartupMessages(for (pkg in packages) library(pkg, character.only = TRUE)),
    error = function(e) {
      message("R package initialization failed: ", conditionMessage(e))
      quit(save = "no", status = 78L)
    }
  )
}

um_parse_args <- function(args, defaults, bool_keys = character(0), required = character(0)) {
  opt <- defaults
  if (!"batch" %in% names(opt)) opt$batch <- NULL
  i <- 1L
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (key %in% bool_keys) {
      opt[[key]] <- TRUE
      i <- i + 1L
      next
    }
    if (i == length(args)) stop("option --", key, " needs a value")
    opt[[key]] <- args[i + 1L]
    i <- i + 2L
  }
  if (!is.null(opt$batch)) {
    if (!file.exists(opt$batch)) stop("batch manifest not found: ", opt$batch)
  } else {
    for (need in required) {
      if (is.null(opt[[need]])) stop("missing required option --", need)
    }
  }
  opt
}

um_run_batch <- function(batch_path, defaults, bool_keys, required, run_one) {
  jobs <- read.delim(batch_path, check.names = FALSE, stringsAsFactors = FALSE,
                     colClasses = "character", na.strings = character(0))
  n <- nrow(jobs)
  job_ids <- if ("job_id" %in% names(jobs)) jobs$job_id else as.character(seq_len(n))
  cols <- setdiff(names(jobs), "job_id")
  col_keys <- gsub("_", "-", cols, fixed = TRUE)

  status_path <- paste0(batch_path, ".status.tsv")
  tmp_path <- paste0(status_path, ".tmp")
  writeLines("job_id\tstatus\tmessage", tmp_path)
  file.rename(tmp_path, status_path)

  for (idx in seq_len(n)) {
    row_opt <- defaults
    for (j in seq_along(cols)) {
      key <- col_keys[j]
      val <- jobs[[cols[j]]][idx]
      if (key %in% bool_keys) {
        row_opt[[key]] <- toupper(trimws(val)) %in% c("TRUE", "1", "YES")
      } else if (nzchar(val)) {
        row_opt[[key]] <- val
      }
    }
    res <- tryCatch({
      for (need in required) {
        if (is.null(row_opt[[need]])) stop("missing required option --", need)
      }
      run_one(row_opt)
      list(status = "ok", message = "")
    }, error = function(e) {
      list(status = "failed", message = gsub("[\r\n\t]+", " ", trimws(conditionMessage(e))))
    })
    while (dev.cur() > 1L) try(dev.off(), silent = TRUE)
    jid <- gsub("[\r\n\t]+", " ", as.character(job_ids[idx]))
    if (is.na(jid)) jid <- ""
    msg <- if (length(res$message) && !is.na(res$message[1])) gsub("[\r\n\t]+", " ", res$message[1]) else ""
    con <- file(status_path, open = "at")
    tryCatch({
      writeLines(paste(jid, res$status, msg, sep = "\t"), con)
      flush(con)
    }, finally = close(con))
    if (idx %% 8L == 0L) gc(FALSE)
  }

  invisible(status_path)
}

um_prepare_inputs <- function(opt, note, allow_random = TRUE, ignore_random_label = "This method") {
  # identifiers are text ("01" stays "01"); a sample called "NA" stays a name (as in ancombc2.R)
  counts <- read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = c(feature_id = "character"))
  meta <- read.delim(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE,
                     colClasses = c(sample = "character"), na.strings = character(0))
  if (!"sample" %in% names(meta)) stop("metadata needs a 'sample' column")
  if (names(counts)[1] != "feature_id") stop("the first column of the counts table must be 'feature_id'")
  group <- opt$group
  if (!group %in% names(meta)) stop("metadata has no column '", group, "'")
  mat <- as.matrix(counts[, -1, drop = FALSE]); rownames(mat) <- counts[[1]]
  if (any(!is.finite(mat)) || any(mat < 0)) stop("counts must be finite and non-negative")
  if (any(duplicated(meta$sample))) stop("duplicate sample names in the metadata")
  miss <- setdiff(meta$sample, colnames(mat))
  if (length(miss)) stop("samples in the metadata without counts: ", paste(miss, collapse = ", "))
  extra <- setdiff(colnames(mat), meta$sample)
  if (length(extra)) note("samples with counts but not in the metadata were left out: ", paste(extra, collapse = ", "))
  mat <- mat[, match(meta$sample, colnames(mat)), drop = FALSE]
  rownames(meta) <- meta$sample

  formula <- if (is.null(opt$formula)) group else opt$formula
  fvars <- tryCatch(all.vars(as.formula(paste("~", formula))), error = function(e) stop("--formula '", formula,
                    "' is not a valid model formula: ", conditionMessage(e)))
  miss_f <- setdiff(fvars, names(meta))
  if (length(miss_f)) stop("--formula uses column(s) not in the metadata: ", paste(miss_f, collapse = ", "))
  if (!group %in% fvars) stop("the group variable '", group, "' is not in --formula '", formula, "'")

  rand <- NULL
  rvars <- character(0)
  if (!is.null(opt$`rand-formula`)) {
    if (!isTRUE(allow_random)) {
      note(ignore_random_label, " has no random effects: --rand-formula '", opt$`rand-formula`,
           "' was ignored and only the fixed effects (", formula,
           ") were fitted; repeated samples of one unit are treated as independent")
    } else {
      rand <- gsub("\\s+", "", opt$`rand-formula`)
      if (!grepl("^\\([^()]*\\|[^()]*\\)(\\+\\([^()]*\\|[^()]*\\))*$", rand))
        stop("--rand-formula must look like '(1|unit)' or '(1|unit)+(1|batch)', not '", opt$`rand-formula`, "'")
      rvars <- all.vars(as.formula(paste("~", gsub("\\|", "+", rand))))
      miss_r <- setdiff(rvars, names(meta))
      if (length(miss_r)) stop("--rand-formula uses column(s) not in the metadata: ", paste(miss_r, collapse = ", "))
    }
  }
  model_vars <- unique(c(fvars, rvars))
  is_missing <- function(x) is.na(x) | trimws(as.character(x)) %in% c("", "NA")
  na_rows <- Reduce(`|`, lapply(model_vars, function(v) is_missing(meta[[v]])))
  if (any(na_rows)) {
    note(sum(na_rows), " sample(s) with missing values in ", paste(model_vars, collapse = ", "), " were left out: ",
         paste(meta$sample[na_rows], collapse = ", "))
    meta <- meta[!na_rows, , drop = FALSE]
    mat <- mat[, meta$sample, drop = FALSE]
  }
  # the same variable coding as ancombc2.R, so the model-matrix column (term) names agree across the methods
  for (v in setdiff(fvars, group)) {
    num <- suppressWarnings(as.numeric(meta[[v]]))
    meta[[v]] <- if (!anyNA(num)) num else factor(meta[[v]])
  }
  for (u in setdiff(rvars, fvars)) meta[[u]] <- factor(meta[[u]])
  meta[[group]] <- factor(meta[[group]])
  if (!is.null(opt$`reference-level`)) {
    if (!opt$`reference-level` %in% levels(meta[[group]])) stop("reference level not in column ", group)
    meta[[group]] <- relevel(meta[[group]], ref = opt$`reference-level`)
  }
  n_group <- table(meta[[group]])
  if (nlevels(meta[[group]]) < 2) stop("column ", group, " needs at least two groups")
  if (any(n_group < 2)) stop("every group needs at least 2 samples; found ",
                             paste(names(n_group), n_group, sep = "=", collapse = ", "))
  for (u in setdiff(rvars, fvars)) {
    if (nlevels(meta[[u]]) >= nrow(meta))
      stop("random effect '", u, "' has one sample per unit: a unit effect cannot be separated from the residual")
    if (nlevels(meta[[u]]) < 2) stop("random effect '", u, "' has a single unit")
  }
  fml <- paste("~", formula, if (!is.null(rand)) paste("+", gsub("\\)\\+\\(", ") + (", rand)) else "")
  list(mat = mat, meta = meta, group = group, formula = formula, fvars = fvars,
       rand = rand, rvars = rvars, n_group = n_group, fml = fml)
}
