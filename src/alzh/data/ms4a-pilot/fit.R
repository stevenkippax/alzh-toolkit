# Fit both traits on the same variants using signed correlations in each study.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) stop("Expected aligned TSV, two LD files, two sample sizes, sentinel and prior grid.")
for (pkg in c("coloc", "susieR", "jsonlite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg, " for the LD analysis.")
}
rows <- read.delim(args[1], check.names = FALSE)
sentinel <- args[6]
priors <- as.numeric(strsplit(args[7], ",", fixed = TRUE)[[1]])

read_signed_ld <- function(path) {
  r <- as.matrix(read.delim(path, header = TRUE, row.names = 1L, check.names = FALSE))
  if (!is.numeric(r) || nrow(r) != ncol(r) || !identical(rownames(r), colnames(r))) {
    stop(basename(path), " must be a numeric square matrix with identical ordered row and column IDs.")
  }
  parts <- strsplit(sub("^chr", "", rownames(r)), ":", fixed = TRUE)
  if (any(lengths(parts) != 4L)) stop("LD IDs must be chromosome:position:counted_allele:other_allele.")
  ids <- do.call(rbind, parts)
  letters <- c("A", "C", "G", "T")
  if (any(ids[, 1] != "11") || any(!grepl("^[0-9]+$", ids[, 2])) ||
      any(!ids[, 3] %in% letters | !ids[, 4] %in% letters | ids[, 3] == ids[, 4])) {
    stop("LD IDs must use forward GRCh38 chr11 coordinates and distinct A/C/G/T alleles.")
  }
  flipped <- ids[, 3] > ids[, 4]
  canonical <- paste(ids[, 1], as.integer(ids[, 2]), pmin(ids[, 3], ids[, 4]),
                     pmax(ids[, 3], ids[, 4]), sep = ":")
  if (anyDuplicated(canonical)) stop("Duplicate LD variant identities after allele alignment.")
  dimnames(r) <- list(canonical, canonical)
  list(r = r, sign = setNames(ifelse(flipped, -1, 1), canonical))
}

prepare_ld <- function(ld, variants) {
  r <- ld$r[variants, variants, drop = FALSE]
  if (any(!is.finite(r)) || max(abs(r)) > 1.000001 ||
      max(abs(diag(r) - 1)) > 1e-6 || max(abs(r - t(r))) > 1e-6) {
    stop("Selected LD must be finite, symmetric, within [-1, 1], with a unit diagonal.")
  }
  r <- (r + t(r)) / 2 * outer(ld$sign[variants], ld$sign[variants])
  values <- eigen(r, symmetric = TRUE, only.values = TRUE)$values
  if (min(values) < -1e-5) stop("Selected LD is not positive semidefinite. Use unrounded signed correlations.")
  r
}

first <- read_signed_ld(args[2])
second <- read_signed_ld(args[3])
rows <- rows[rows$variant_id %in% intersect(rownames(first$r), rownames(second$r)), , drop = FALSE]
variants <- rows$variant_id
report <- list(
  method = "coloc.susie",
  versions = list(R = as.character(getRversion()), coloc = as.character(packageVersion("coloc")),
                  susieR = as.character(packageVersion("susieR"))),
  n_shared = length(variants), retained_variants = I(variants), anchor_retained = sentinel %in% variants,
  fits_converged = FALSE, ld_mismatch = c(), max_abs_z = c(), disease_sets = 0L,
  csf_sets = 0L, pairs = data.frame()
)

fit_pair <- function() {
  if (length(variants) < 2L) return(report)
  disease <- list(snp = variants, type = "cc", N = as.integer(args[4]),
                  beta = rows$beta_disease, varbeta = rows$se_disease^2,
                  LD = prepare_ld(first, variants))
  csf <- list(snp = variants, type = "quant", sdY = 1, N = as.integer(args[5]),
              beta = rows$beta_csf, varbeta = rows$se_csf^2, LD = prepare_ld(second, variants))
  datasets <- list(disease, csf)
  z <- lapply(datasets, function(d) d$beta / sqrt(d$varbeta))
  report$max_abs_z <- vapply(z, function(score) max(abs(score)), numeric(1))
  report$ld_mismatch <- vapply(seq_along(datasets), function(i) {
    susieR::estimate_s_rss(z[[i]], datasets[[i]]$LD, n = datasets[[i]]$N)
  }, numeric(1))
  if (!all(is.finite(report$ld_mismatch))) stop("The LD consistency estimate is not finite.")
  fits <- tryCatch(lapply(datasets, function(d) {
    coloc::runsusie(d, L = 5, maxit = 1000, coverage = 0.95, min_abs_corr = 0.5,
                    repeat_until_convergence = FALSE, estimate_residual_variance = FALSE)
  }), error = function(e) e)
  if (inherits(fits, "error")) {
    report$fit_error <- conditionMessage(fits)
    return(report)
  }
  report$fits_converged <- all(vapply(fits, function(fit) isTRUE(fit$converged), logical(1)))
  sets <- lapply(fits, function(fit) {
    setNames(lapply(fit$sets$cs, function(set) variants[set]), fit$sets$cs_index)
  })
  report$disease_sets <- length(sets[[1]])
  report$disease_anchor_sets <- sum(vapply(sets[[1]], function(set) sentinel %in% set, logical(1)))
  report$csf_sets <- length(sets[[2]])
  report$credible_sets <- setNames(sets, c("disease", "csf"))
  if (report$disease_sets == 0L || report$csf_sets == 0L) return(report)
  report$pairs <- do.call(rbind, lapply(priors, function(prior) {
    summary <- coloc::coloc.susie(fits[[1]], fits[[2]], p1 = 1e-4, p2 = 1e-4, p12 = prior)$summary
    columns <- c("idx1", "idx2", "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf")
    if (is.null(summary) || !all(columns %in% names(summary))) return(data.frame())
    summary <- summary[is.finite(summary[["PP.H4.abf"]]), ]
    data.frame(
      p12 = prior, disease_signal = summary$idx1, csf_signal = summary$idx2,
      disease_lead = summary$hit1, csf_lead = summary$hit2,
      disease_anchor = vapply(as.character(summary$idx1), function(i) sentinel %in% sets[[1]][[i]], logical(1)),
      csf_anchor = vapply(as.character(summary$idx2), function(i) sentinel %in% sets[[2]][[i]], logical(1)),
      h0 = summary[["PP.H0.abf"]], h1 = summary[["PP.H1.abf"]], h2 = summary[["PP.H2.abf"]],
      h3 = summary[["PP.H3.abf"]], h4 = summary[["PP.H4.abf"]]
    )
  }))
  report
}

warnings <- character()
result <- withCallingHandlers(fit_pair(), warning = function(w) {
  warnings <<- c(warnings, conditionMessage(w))
  invokeRestart("muffleWarning")
})
result$warnings <- unique(warnings)
cat(jsonlite::toJSON(result, auto_unbox = TRUE, digits = NA, na = "null"))
