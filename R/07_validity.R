# Run in the project root. Inputs are unedited outputs of 05_cfa.
run07 <- function(args=commandArgs(trailingOnly=TRUE)) {
  if (length(args)>3) stop("Expected CFA output folder, bootstrap count, optional external folder")
  if (!length(args)) {
    log <- capture.output(sys.source("R/05_cfa.R",envir=new.env()))
    src <- sub("^CFA_OUTPUT=","",grep("^CFA_OUTPUT=",log,value=TRUE))
    if (length(src)!=1) stop("Check step 05")
  } else src <- args[1]
  B <- if (length(args)>1) as.numeric(args[2]) else 1000
  stopifnot(is.finite(B),B==floor(B),B>=200)
  read <- function(name,folder=src) read.csv(file.path(folder,paste0(name,".csv")),
      colClasses="character",na.strings=NULL,check.names=FALSE,fileEncoding="UTF-8-BOM")
  fit <- read("fit")[1,]
  ld <- read("loadings")
  phi <- read("factor_correlations")
  d <- read("scored")
  f <- unique(ld$factor)
  keys <- ld$item
  ord <- fit$estimator=="WLSMV"
  if (fit$group!="ALL") d <- d[d$group==fit$group,,drop=FALSE]
  stopifnot(fit$model=="target",length(f)>=2,!anyDuplicated(keys),all(keys %in% names(d)),
            identical(phi[[1]],f),identical(names(phi)[-1],f),all(table(ld$factor)>=3))
  phi <- as.matrix(phi[-1])
  storage.mode(phi) <- "double"
  stopifnot(all(is.finite(phi)),isSymmetric(unname(phi)),max(abs(diag(phi)-1))<1e-6)
  x <- as.matrix(d[keys])
  x[x==""] <- NA
  storage.mode(x) <- "double"
  ok <- complete.cases(x)
  ids <- d$id[ok]
  x <- x[ok,,drop=FALSE]
  n <- nrow(x)
  stopifnot(n==as.integer(fit$n),!anyDuplicated(ids),all(nzchar(ids)),all(is.finite(x)))
  groups <- lapply(f,function(k) which(ld$factor==k))
  lambda <- as.numeric(ld$std)
  stopifnot(all(is.finite(lambda)),all(abs(lambda)<1))
  ave <- sapply(groups,function(i) mean(lambda[i]^2))
  cr <- sapply(groups,function(i) sum(lambda[i])^2/(sum(lambda[i])^2+sum(1-lambda[i]^2)))
  summary <- data.frame(factor=f,n=n,estimator=fit$estimator,ave=ave,sqrt_ave=sqrt(ave),
             cr_std=cr,mixed_sign=sapply(groups,function(i) any(lambda[i]<0)&any(lambda[i]>0)))
  pairs <- combn(seq_along(f),2)
  a <- pairs[1,]; b <- pairs[2,]
  htmt <- function(r) {
    r <- abs(r)
    within <- sapply(groups,function(i) {
      v <- r[i,i]
      mean(v[lower.tri(v)])
    })
    sapply(seq_along(a),function(k) {
      den <- sqrt(within[a[k]]*within[b[k]])
      if (is.finite(den) && den>1e-12) mean(r[groups[[a[k]]],groups[[b[k]]]])/den else NA_real_
    })
  }
  observed <- htmt(cor(x))
  ordinal <- rep(NA_real_,length(a))
  if (ord) {
    ordinal <- tryCatch({
      xx <- as.data.frame(x)
      names(xx) <- paste0("X",seq_len(ncol(xx)))
      r <- lavaan::lavCor(xx,ordered=names(xx),output="cor")
      if (min(eigen(r,symmetric=TRUE,only.values=TRUE)$values)<=1e-8) stop("Nonpositive matrix")
      htmt(r)
    },error=function(e) {
      warning("Ordinal HTMT unavailable: ",conditionMessage(e))
      rep(NA_real_,length(a))
    })
  }
  # Paired row resampling. The same stream is used in Python.
  interval <- function(data,fun,m) {
    state <- 20261217
    size <- nrow(data)
    boot <- matrix(NA_real_,B,m)
    for (k in seq_len(B)) {
      idx <- integer(size)
      for (i in seq_len(size)) {
        state <- (state*16807) %% 2147483647
        idx[i] <- 1+floor(state*size/2147483647)
      }
      boot[k,] <- suppressWarnings(fun(data[idx,,drop=FALSE]))
    }
    t(vapply(seq_len(m),function(j) {
      v <- boot[is.finite(boot[,j]),j]
      c(length(v),if (length(v)>=.95*B) quantile(v,c(.025,.975),names=FALSE) else c(NA,NA))
    },numeric(3)))
  }
  ci <- interval(x,function(z) htmt(cor(z)),length(a))
  ci[!is.finite(observed),2:3] <- NA
  rho <- phi[cbind(a,b)]
  pairs_out <- data.frame(first=f[a],second=f[b],latent_r=rho,shared=rho^2,
      fl_both=as.integer(pmin(ave[a],ave[b])>rho^2),htmt_pearson=observed,
      lower95=ci[,2],upper95=ci[,3],valid_B=ci[,1],requested_B=B,htmt_polychoric=ordinal)
  diag(phi) <- sqrt(ave)
  fl <- data.frame(factor=f,phi,check.names=FALSE)
  names(fl) <- c("factor",f)
  if (length(args)==3) {
    ext <- read("external",args[3])
    hyp <- read("hypotheses",args[3])
    stopifnot(nrow(hyp)>0,all(c("factor","variable","direction","method") %in% names(hyp)),
       "id" %in% names(ext),all(nzchar(ext$id)),!anyDuplicated(ext$id),!anyDuplicated(names(ext)),
       all(hyp$factor %in% f),all(hyp$variable %in% setdiff(names(ext),"id")),
       all(hyp$direction %in% c("positive","negative")),all(hyp$method %in% c("pearson","spearman")))
    results <- lapply(seq_len(nrow(hyp)),function(i) {
      y <- ext[[hyp$variable[i]]][match(ids,ext$id)]
      y[y %in% c("","NA")] <- NA
      z <- as.numeric(y)
      if (any(!is.na(y) & !is.finite(z))) stop("Non-numeric external values")
      score <- rowSums(x[,groups[[match(hyp$factor[i],f)]],drop=FALSE])
      dat <- cbind(score,z)[is.finite(z),,drop=FALSE]
      if (nrow(dat)<4 || any(apply(dat,2,sd)==0)) stop("Too few pairs or constant scores")
      method <- hyp$method[i]
      test <- cor.test(dat[,1],dat[,2],method=method,exact=FALSE,continuity=FALSE)
      ci <- interval(dat,function(v) cor(v[,1],v[,2],method=method),1)
      data.frame(hyp[i,],n=nrow(dat),unmatched_or_missing=n-nrow(dat),r=unname(test$estimate),
           lower95=ci[1,2],upper95=ci[1,3],valid_B=ci[1,1],requested_B=B,p_two=test$p.value)
    })
    results <- do.call(rbind,results)
    results$p_holm <- p.adjust(results$p_two,"holm")
    results$direction_match <- as.integer(ifelse(results$direction=="positive",results$r>0,results$r<0))
  }
  dir.create("outputs",showWarnings=FALSE)
  out <- tempfile("validity_R_",tmpdir="outputs")
  stopifnot(dir.create(out))
  save <- function(name,tab) write.csv(tab,file.path(out,paste0(name,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
  save("constructs",summary)
  save("pairs",pairs_out)
  save("fornell_larcker",fl)
  if (length(args)==3) save("external_tests",results)
  writeLines(c(paste("CFA",src),paste("Group",fit$group),"Seed 20261217",readLines(file.path(src,"warnings.txt"),warn=FALSE)),
             file.path(out,"source.txt"))
  cat("VALIDITY_OUTPUT=",normalizePath(out,winslash="/"),"\n",sep="")
}
run07()
