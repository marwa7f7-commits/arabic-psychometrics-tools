# From repository root. Uses only base R and stats.
nodes <- local({
  i <- 1:47
  a <- matrix(0,48,48)
  a[cbind(i,i+1)] <- i/sqrt(4*i^2-1)
  eig <- eigen(a+t(a), symmetric=TRUE)
  list(x=eig$values,w=2*eig$vectors[1,]^2)
})

alpha <- function(s) {
  k <- nrow(s)
  if (k<2 || sum(s)<=1e-10) return(NA_real_)
  k/(k-1)*(1-sum(diag(s))/sum(s))
}

polychor <- function(x,y) {
  counts <- table(x,y)
  if (min(dim(counts))<2 || max(dim(counts))>10) return(NA_real_)
  p <- head(cumsum(rowSums(counts)),-1)/length(x)
  q <- head(cumsum(colSums(counts)),-1)/length(x)
  d <- as.vector(outer(qnorm(p)^2,qnorm(q)^2,"+"))
  e <- as.vector(outer(qnorm(p),qnorm(q)))
  loss <- function(rho) {
    t <- rho*(nodes$x+1)/2
    u <- 1-t^2
    integral <- exp(outer(e,t/u)-outer(d,0.5/u)) %*% (nodes$w/sqrt(u))
    z <- outer(c(0,p,1),c(0,q,1))
    i <- seq_along(p)+1
    j <- seq_along(q)+1
    z[i,j] <- outer(p,q)+rho/(4*pi)*matrix(integral,length(p))
    cells <- t(diff(t(diff(z))))
    -sum(counts*log(pmax(cells,1e-300)))
  }
  r <- optimize(loss,c(-.995,.995),tol=1e-8)$minimum
  if (abs(r)<.99499) r else NA_real_
}

ordinal <- function(x) {
  r <- diag(ncol(x))
  for (i in 2:ncol(x)) for (j in seq_len(i-1)) {
    r[i,j] <- r[j,i] <- polychor(x[,i],x[,j])
  }
  if (anyNA(r) || min(eigen(r,symmetric=TRUE,only.values=TRUE)$values)<=1e-8) return(NA_real_)
  alpha(r)
}

coefficients03 <- function(x, ordered=TRUE) {
  v <- rep(NA_real_,5)
  k <- ncol(x)
  n <- nrow(x)
  result <- function(status,rms=NA_real_) list(v=v,status=status,rms=rms)
  if (n<2 || k<2) return(result("insufficient"))
  s <- cov(x)
  scales <- sqrt(diag(s))
  if (any(scales==0)) return(result("constant_item"))
  r <- cov2cor(s)
  v[1:2] <- c(alpha(s),alpha(r))
  if (is.finite(v[1]) && v[1]>=0 && v[1]<=1) v[4] <- sqrt(sum(s)*(1-v[1]))
  if (ordered) v[5] <- ordinal(x)
  if (k<3 || n<=k || min(eigen(r,symmetric=TRUE,only.values=TRUE)$values)<=1e-8)
    return(result("insufficient_or_singular"))
  residual <- function(l) {
    mat <- outer(l,l)-r
    diag(mat) <- 0
    mat
  }
  fit <- optim(rep(.6,k),function(l) sum(residual(l)^2)/2,
               function(l) as.vector(2*residual(l)%*%l),
               method="BFGS",control=list(reltol=1e-13,maxit=200))
  l <- fit$par
  rms <- sqrt(fit$value/choose(k,2))
  if (fit$convergence!=0 || any(l<=0 | l>=1)) return(result("inadmissible",rms))
  common <- sum(l*scales)^2
  v[3] <- common/(common+sum(scales^2*(1-l^2)))
  result("review_fit",rms)
}

hierarchy <- function(path) {
  z <- read.csv(path,check.names=FALSE,fileEncoding="UTF-8-BOM",colClasses="character")
  stopifnot(ncol(z)>=4,nrow(z)>=3,!anyDuplicated(z$item),
            identical(names(z)[1:3],c("item","general","residual")))
  z <- as.matrix(z[-1])
  storage.mode(z) <- "double"
  stopifnot(all(is.finite(z)),all(z[,2]>0))
  g <- sum(z[,1])^2
  common <- g+sum(colSums(z[,-(1:2),drop=FALSE])^2)
  denom <- common+sum(z[,2])
  data.frame(omega_h=g/denom,omega_total=common/denom)
}

run03 <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  B <- if (length(args)>=2) as.integer(args[2]) else 1000L
  stopifnot(B>0)
  prep <- new.env()
  prep$require_ids <- TRUE
  sys.source("R/01_data_preparation.R",envir=prep)
  metrics <- c("alpha_raw","alpha_standardized","omega_total","sem_alpha","alpha_ordinal")
  reports <- list()
  for (f in unique(prep$items$factor)) {
    keys <- prep$items$variable[prep$items$factor==f]
    x <- as.matrix(prep$scored[keys])
    x <- x[complete.cases(x),,drop=FALSE]
    n <- nrow(x)
    point <- coefficients03(x)
    boot <- matrix(NA_real_,B,5)
    state <- 20261217
    if (n>1) for (b in seq_len(B)) {
      idx <- integer(n)
      for (j in seq_len(n)) {
        state <- (16807*state) %% 2147483647
        idx[j] <- 1+floor(state*n/2147483647)
      }
      boot[b,] <- coefficients03(x[idx,,drop=FALSE],FALSE)$v
    }
    for (i in 1:5) {
      est <- point$v[i]
      vals <- boot[is.finite(boot[,i]),i]
      flag <- if (i==3) point$status else "ok"
      if (!is.finite(est) && i!=3) flag <- "undefined"
      if (is.finite(est) && i==5) flag <- "latent_point_only"
      if (is.finite(est) && i<3 && est<0) flag <- "negative_alpha"
      ci <- c(NA_real_,NA_real_)
      if (i!=5 && is.finite(est)) {
        if (B>=200 && length(vals)>=.95*B) ci <- unname(quantile(vals,c(.025,.975)))
        else flag <- paste0(flag,"_ci_unavailable")
      }
      reports[[length(reports)+1]] <- data.frame(factor=f,k=ncol(x),n=n,
        excluded=nrow(prep$scored)-n,metric=metrics[i],estimate=est,
        lower95=ci[1],upper95=ci[2],valid_B=length(vals),requested_B=if(i==5) 0 else B,
        status=flag,omega_rms=if(i==3) point$rms else NA_real_)
    }
  }
  write.csv(do.call(rbind,reports),file.path(prep$dest,"reliability.csv"),na="",row.names=FALSE)
  if (length(args)>2) write.csv(hierarchy(args[3]),file.path(prep$dest,"bifactor.csv"),row.names=FALSE)
}
run03()
