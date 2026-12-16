# Run from the repository root with Rscript. No packages required.
args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1] else "psychometrics-demo"
read_input <- function(file) {
  path <- file.path(folder, file)
  widths <- count.fields(path, sep = ",", quote = '"', comment.char = "",
                         blank.lines.skip = FALSE)
  if (length(widths) < 2 || any(widths != widths[1])) stop("Check row lengths")
  x <- read.csv(path, colClasses = "character", check.names = FALSE,
                fileEncoding = "UTF-8-BOM", na.strings = NULL, row.names = NULL)
  if (!nrow(x) || anyDuplicated(names(x)) || any(names(x) == "")) stop("Check headers")
  x[] <- lapply(x, trimws)
  x
}
raw <- read_input("demo_responses.csv")
book <- read_input("demo_codebook.csv")
stopifnot(all(c("variable","factor","reverse","values") %in% names(book)),
          "id" %in% names(raw), !anyDuplicated(book$variable),
          setequal(names(raw), book$variable))
meta <- book$variable %in% c("id", "group")
stopifnot(all((book$factor == "") == meta))
items <- book[!meta, ]
factors <- unique(items$factor)
stopifnot(nrow(items) > 0, all(items$reverse %in% c("yes", "no")),
          !any(paste0("sum_", factors) %in% names(raw)))
scored <- raw
# Parse Arabic-Indic and Persian item digits and zero-only decimal suffixes.
# The raw CSV, IDs and group labels are left untouched.
response_code <- function(value) {
  text <- chartr("\u0660\u0661\u0662\u0663\u0664\u0665\u0666\u0667\u0668\u0669\u06f0\u06f1\u06f2\u06f3\u06f4\u06f5\u06f6\u06f7\u06f8\u06f9\u066b", "01234567890123456789.", enc2utf8(value))
  candidate <- sub("[.]0+$", "", text)
  ifelse(grepl("^-?[0-9]+[.]0+$",text),candidate,text)
}
normalized <- raw[items$variable]
flags <- function(mask, variable, issue) {
  idx <- which(mask)
  data.frame(record = idx, variable = rep(variable, length(idx)), issue = rep(issue, length(idx)))
}
ids <- raw$id
issues <- list(flags(ids == "", "id", "missing_id"),
               flags(ids != "" & (duplicated(ids) | duplicated(ids, fromLast = TRUE)),
                     "id", "duplicate_id"))
for (i in seq_len(nrow(items))) {
  k <- items$variable[i]
  levels <- strsplit(items$values[i], "|", fixed = TRUE)[[1]]
  values <- as.numeric(levels)
  stopifnot(length(values) >= 2, all(is.finite(values)), all(values == floor(values)),
            all(diff(values) == 1), paste(values, collapse = "|") == items$values[i])
  x <- response_code(raw[[k]])
  normalized[[k]] <- x
  missing <- x %in% c("", "NA")
  valid <- x %in% levels
  issues <- c(issues, list(flags(missing, k, "missing"), flags(!valid & !missing, k, "invalid")))
  y <- values[match(x, levels)]
  if (items$reverse[i] == "yes") y <- min(values) + max(values) - y
  scored[[k]] <- y
}
constant <- apply(normalized, 1, function(x) length(unique(x)) == 1)
issues <- rbind(do.call(rbind, issues),
                flags(constant & complete.cases(scored[items$variable]), "*", "constant_raw"))
for (f in factors) {
  keys <- items$variable[items$factor == f]
  scored[[paste0("sum_", f)]] <- rowSums(scored[keys], na.rm = FALSE)
}
dir.create("outputs", showWarnings = FALSE)
dest <- tempfile("R_", tmpdir = "outputs")
stopifnot(dir.create(dest))
write.csv(scored, file.path(dest, "scored.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
write.csv(issues, file.path(dest, "issues.csv"), row.names = FALSE, fileEncoding = "UTF-8")
if (isTRUE(get0("require_ids",inherits=FALSE,ifnotfound=FALSE)) &&
    any(issues$issue %in% c("missing_id","duplicate_id"))) {
  stop("Resolve missing or duplicate IDs before analysis. Review ",file.path(dest,"issues.csv"))
}
cat(nrow(raw), "records,", nrow(issues), "flags.", dest, "\n")
