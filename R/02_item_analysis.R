# Run from the repository root. Step 01 scores the raw data once.
args <- commandArgs(trailingOnly = TRUE)
prep <- new.env()
prep$require_ids <- TRUE
sys.source("R/01_data_preparation.R", envir = prep)
out <- prep$dest
items <- prep$items
dat <- prep$scored[items$variable]
limits <- lapply(strsplit(items$values, "|", fixed = TRUE), function(x) range(as.numeric(x)))
names(limits) <- names(dat)

describe <- function(x, bounds) {
  missing <- sum(is.na(x))
  x <- x[!is.na(x)]
  n <- length(x)
  s <- sd(x)
  g1 <- g2 <- NA_real_
  if (n >= 3 && s > 0) {
    z <- (x - mean(x))/s
    g1 <- n*sum(z^3)/((n-1)*(n-2))
    if (n >= 4) {
      g2 <- n*(n+1)*sum(z^4)/((n-1)*(n-2)*(n-3)) - 3*(n-1)^2/((n-2)*(n-3))
    }
  }
  data.frame(n = n, missing = missing, mean = if (n) mean(x) else NA_real_,
             sd = s, min = if (n) min(x) else NA_real_, max = if (n) max(x) else NA_real_,
             skew = g1, excess_kurtosis = g2,
             floor_pct = if (n) 100*mean(x == bounds[1]) else NA_real_,
             ceiling_pct = if (n) 100*mean(x == bounds[2]) else NA_real_)
}

alpha_raw <- function(x) {
  k <- ncol(x)
  if (k < 2 || nrow(x) < 2) return(NA_real_)
  v <- var(rowSums(x))
  if (v == 0) return(NA_real_)
  k/(k-1)*(1-sum(vapply(x, var, numeric(1)))/v)
}

pearson <- function(x, y) {
  valid <- complete.cases(x, y)
  if (sum(valid) < 2 || sd(x[valid]) == 0 || sd(y[valid]) == 0) return(NA_real_)
  cor(x[valid], y[valid])
}

details <- scales <- list()
for (f in unique(items$factor)) {
  keys <- items$variable[items$factor == f]
  block <- dat[keys]
  full <- block[complete.cases(block), , drop = FALSE]
  scales[[f]] <- data.frame(factor = f, k = length(keys),
      describe(rowSums(block), Reduce("+", limits[keys])), alpha_raw = alpha_raw(full))
  for (k in keys) {
    rest <- full[setdiff(keys, k)]
    r <- if (ncol(rest)) pearson(full[[k]], rowSums(rest)) else NA_real_
    details[[k]] <- data.frame(factor = f, item = k, describe(dat[[k]], limits[[k]]),
        n_complete = nrow(full), item_rest = r, alpha_deleted = alpha_raw(rest))
  }
}
save_report <- function(x, file) {
  write.csv(x, file.path(out, paste0(file, ".csv")), row.names = FALSE,
            na = "", fileEncoding = "UTF-8")
}
save_report(do.call(rbind, details), "items")
save_report(do.call(rbind, scales), "subscales")
mat <- matrix(NA_real_, ncol(dat), ncol(dat), dimnames = list(names(dat), names(dat)))
for (a in names(dat)) for (b in names(dat)) mat[a,b] <- pearson(dat[[a]], dat[[b]])
save_report(data.frame(variable = names(dat), mat, check.names = FALSE), "correlations")
save_report(data.frame(variable = names(dat), crossprod(!is.na(dat)), check.names = FALSE), "pair_n")
cat("Reports:", out, "\n")
