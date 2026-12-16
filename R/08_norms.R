# Empirical, unweighted subscale conversions. Run from the repository root.
run08 <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args)>3) stop("Expected folder, pooled/group/strata and minimum n")
  opt <- c("psychometrics-demo","pooled","30")
  opt[seq_along(args)] <- args
  mode <- opt[2]
  minimum <- as.numeric(opt[3])
  stopifnot(mode %in% c("pooled","group","strata"),is.finite(minimum),
            minimum>=2,minimum==floor(minimum))
  prep <- new.env()
  sys.source("R/01_data_preparation.R",envir=prep)
  rows <- prep$scored
  ids <- rows$id
  stopifnot(!anyDuplicated(ids),!any(ids %in% c("","NA")))
  if (mode=="pooled") {
    labels <- rep("ALL",nrow(rows))
  } else if (mode=="group") {
    labels <- rows[["group"]]
  } else {
    meta <- prep$read_input("strata.csv")
    stopifnot(all(c("id","stratum") %in% names(meta)),!anyDuplicated(meta$id),setequal(ids,meta$id))
    labels <- meta$stratum[match(ids,meta$id)]
  }
  stopifnot(length(labels)==nrow(rows),!anyNA(labels),!any(labels %in% c("","NA")))
  cuts <- c(4,11,23,40,60,77,89,96)
  summaries <- people <- lookups <- list()
  for (label in unique(labels)) {
    block <- rows[labels==label,,drop=FALSE]
    for (f in unique(prep$items$factor)) {
      levels <- strsplit(prep$items$values[prep$items$factor==f],"|",fixed=TRUE)
      bounds <- Reduce("+",lapply(levels,function(y) range(as.numeric(y))))
      raw <- block[[paste0("sum_",f)]]
      valid <- raw[!is.na(raw)]
      n <- length(valid)
      mu <- if (n) mean(valid) else NA_real_
      s <- sd(valid)
      status <- if (n<minimum) "insufficient_n" else if (s==0) "constant" else "ok"
      summaries[[length(summaries)+1]] <- data.frame(mode=mode,stratum=label,factor=f,
        total=length(raw),missing=length(raw)-n,min_n=minimum,
        possible_min=bounds[1],possible_max=bounds[2],n=n,mean=mu,sd=s,
        observed_min=if(n) min(valid) else NA_real_,observed_max=if(n) max(valid) else NA_real_,
        status=status)
      person <- data.frame(id=block$id,mode=mode,stratum=label,factor=f,raw=raw,
        z=NA_real_,t_score=NA_real_,percentile_rank=NA_real_,stanine=NA_integer_,
        status=ifelse(is.na(raw),"missing",status))
      if (status=="ok") {
        scores <- seq(bounds[1],bounds[2])
        frequency <- tabulate(match(valid,scores),nbins=length(scores))
        below <- cumsum(frequency)-frequency
        numerator <- 50*(2*below+frequency)
        stanine <- 1L+findInterval(numerator,cuts*n)
        z <- (scores-mu)/s
        support <- ifelse(frequency>0,"observed","gap")
        outside <- scores<min(valid) | scores>max(valid)
        support[outside] <- "outside_observed"
        tab <- data.frame(mode=mode,stratum=label,factor=f,n=n,raw=scores,
          frequency=frequency,below=below,z=z,t_score=50+10*z,percentile_rank=numerator/n,
          stanine=stanine,support=support)
        columns <- c("z","t_score","percentile_rank","stanine")
        tab[outside,columns] <- NA
        person[columns] <- tab[match(raw,scores),columns,drop=FALSE]
        lookups[[length(lookups)+1]] <- tab
      }
      people[[length(people)+1]] <- person
    }
  }
  save <- function(file,x) write.csv(x,file.path(prep$dest,paste0(file,".csv")),
                                     row.names=FALSE,na="",fileEncoding="UTF-8")
  save("reference",do.call(rbind,summaries))
  empty <- data.frame(mode=character(),stratum=character(),factor=character(),n=integer(),
    raw=integer(),frequency=integer(),below=integer(),z=numeric(),t_score=numeric(),
    percentile_rank=numeric(),stanine=integer(),support=character())
  save("conversion",if(length(lookups)) do.call(rbind,lookups) else empty)
  save("individual",do.call(rbind,people))
  cat("NORMS_OUTPUT=",normalizePath(prep$dest,winslash="/"),"\n",sep="")
}
run08()
