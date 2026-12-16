# Common factor EFA. Run from the repository root.
# Import only the quadrature and polychoric estimator, without running step 03.
for (expr in parse("R/03_reliability.R")) {
  if (is.call(expr) && identical(expr[[1]],as.name("<-")) &&
      as.character(expr[[2]]) %in% c("nodes","polychor")) eval(expr)
}
cor_matrix <- function(x,method) {
  if (method=="pearson") return(cor(x))
  a <- diag(ncol(x))
  for (i in 2:ncol(x)) for (j in seq_len(i-1))
    a[i,j] <- a[j,i] <- polychor(x[,i],x[,j])
  a
}
reduced <- function(a) {
  if (any(!is.finite(a)) || min(eigen(a,symmetric=TRUE,only.values=TRUE)$values)<=1e-7)
    stop("Undefined or non-positive-definite matrix. Review categories and redundant items.")
  a-diag(1/diag(solve(a)))
}
spectrum04 <- function(a) eigen(reduced(a),symmetric=TRUE,only.values=TRUE)$values
parallel04 <- function(x,method,reps) {
  state <- 20261217
  n <- nrow(x)
  p <- ncol(x)
  null <- matrix(0,reps,p)
  for (b in seq_len(reps)) {
    y <- x
    for (j in seq_len(p)) for (i in n:2) {
      state <- (state*16807) %% 2147483647
      k <- 1+floor(state*i/2147483647)
      y[c(i,k),j] <- y[c(k,i),j]
    }
    null[b,] <- spectrum04(cor_matrix(y,method))
  }
  apply(null,2,quantile,probs=.95,names=FALSE)
}
extract04 <- function(a,m,method) {
  h <- diag(reduced(a))
  loadings <- function(u) {
    eig <- eigen(a-diag(u),symmetric=TRUE)
    sweep(eig$vectors[,seq_len(m),drop=FALSE],2,sqrt(pmax(eig$values[seq_len(m)],0)),"*")
  }
  if (method=="paf") {
    for (i in 1:1000) {
      l <- loadings(1-h)
      new <- rowSums(l*l)
      if (max(abs(new-h))<1e-8) return(l)
      h <- new
    }
    stop("PAF failed to converge")
  }
  residual <- function(u) a-diag(u)-tcrossprod(loadings(u))
  fit <- optim(1-h,function(u) sum(residual(u)^2)/2,function(u) -diag(residual(u)),
               method="BFGS",control=list(reltol=1e-13,maxit=500))
  if (fit$convergence!=0 || max(abs(diag(residual(fit$par))))>1e-6) stop("MINRES failed to converge")
  loadings(fit$par)
}
rotate04 <- function(l,method) {
  m <- ncol(l)
  Tm <- diag(m)
  if (m==1) return(list(z=l,phi=Tm))
  old <- 0
  for (i in 1:1000) {
    z <- l%*%Tm
    fit <- svd(crossprod(l,z^3-sweep(z,2,colMeans(z*z),"*")))
    Tm <- tcrossprod(fit$u,fit$v)
    if (abs(sum(fit$d)-old)<1e-12) break
    if (i==1000) stop("Varimax did not converge")
    old <- sum(fit$d)
  }
  normcols <- function(x) sweep(x,2,sqrt(colSums(x*x)),"/")
  if (method=="promax") {
    z <- l%*%Tm
    b <- qr.solve(z,z*abs(z)^3)
    Tm <- normcols(Tm%*%t(solve(b)))
  } else {
    step <- function(Q) {
      inv <- solve(Q)
      z <- tcrossprod(l,inv)
      w <- rowSums(z*z)-z*z
      g <- -t(inv)%*%crossprod(z*w,z)
      list(f=sum(z*z*w)/4,g=g-sweep(Q,2,colSums(Q*g),"*"))
    }
    rate <- 1
    for (i in 1:2000) {
      cur <- step(Tm)
      g <- cur$g
      if (sqrt(sum(g*g))<1e-7) break
      if (i==2000) stop("Oblimin did not converge")
      rate <- rate*2
      for (j in 1:40) {
        trial <- normcols(Tm-rate*g)
        if (kappa(trial,exact=TRUE)<1e7 && step(trial)$f<=cur$f-.25*rate*sum(g*g)) {
          Tm <- trial
          break
        }
        if (j==40) stop("Oblimin step failed")
        rate <- rate/2
      }
    }
  }
  list(z=tcrossprod(l,solve(Tm)),phi=crossprod(Tm))
}

run04 <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  opts <- c("psychometrics-demo","A","polychoric","minres","oblimin","100","auto")
  opts[seq_along(args)] <- args
  group <- opts[2]; method <- opts[3]; est <- opts[4]; rot <- opts[5]
  reps <- as.integer(opts[6])
  stopifnot(length(args)<=7,method %in% c("pearson","polychoric"),est %in% c("minres","paf"),
            rot %in% c("oblimin","promax"),reps>=20)
  prep <- new.env()
  prep$require_ids <- TRUE
  sys.source("R/01_data_preparation.R",envir=prep)
  out <- prep$dest
  save <- function(file,x) write.csv(x,file.path(out,paste0(file,".csv")),row.names=FALSE,na="")
  keys <- prep$items$variable
  rows <- prep$scored
  if (group!="ALL") {
    if (!"group" %in% names(rows)) stop("No group column. Specify ALL.")
    rows <- rows[rows[["group"]]==group,,drop=FALSE]
  }
  x <- as.matrix(rows[keys])
  x <- x[complete.cases(x),,drop=FALSE]
  n <- nrow(x); p <- ncol(x)
  if (p<3 || n<=p || any(apply(x,2,sd)==0)) stop("Check group, sample size and constant items")
  a <- cor_matrix(x,method)
  colnames(a) <- keys
  obs <- spectrum04(a)
  partial <- -cov2cor(solve(a))
  r2 <- colSums(a*a)-1
  s2 <- colSums(partial*partial)-1
  msa <- ifelse(r2+s2>1e-12,r2/(r2+s2),NA_real_)
  kmo <- if (sum(r2+s2)>1e-12) sum(r2)/sum(r2+s2) else NA_real_
  pearson <- cor(x)
  reduced(pearson)
  stat <- -(n-1-(2*p+5)/6)*as.numeric(determinant(pearson)$modulus)
  df <- p*(p-1)/2
  save("matrix",data.frame(item=keys,a,check.names=FALSE))
  save("msa",data.frame(item=keys,msa=msa))
  cut <- parallel04(x,method,reps)
  keep <- sum(cumprod(obs>pmax(cut,0)))
  m <- if (opts[7]=="auto") keep else as.integer(opts[7])
  save("diagnostics",data.frame(group=group,n=n,excluded=nrow(rows)-n,method=method,
       extraction=est,rotation=rot,reps=reps,kmo=kmo,bartlett_pearson=stat,df=df,
       p_value=pchisq(stat,df,lower.tail=FALSE),suggested=keep,requested=m))
  save("parallel",data.frame(rank=seq_len(p),observed=obs,null95=cut))
  png(file.path(out,"scree.png"),width=1280,height=720,res=150)
  plot(seq_len(p),obs,type="b",pch=16,col="#006e69",ylim=range(c(obs,cut,0)),
       xlab="Rank",ylab="Eigenvalue",main="Parallel analysis | Reduced correlation matrix")
  lines(seq_len(p),cut,col="#bc521c",lty=2,lwd=2)
  abline(h=0,col="grey")
  legend("topright",c("Observed","Permutation 95th percentile"),col=c("#006e69","#bc521c"),lty=1:2,bty="n")
  dev.off()
  if (m==0 && opts[7]=="auto") return(message("No factors retained"))
  if (m<1 || (p-m)^2<p+m || m>=p) stop("Review factor count and model degrees of freedom")
  l <- extract04(a,m,est)
  h <- rowSums(l*l)
  if (any(h>=1) || qr(l)$rank<m) stop("Heywood or rank-deficient solution; review model")
  model <- rotate04(l,rot)
  z <- model$z
  signs <- apply(z,2,function(v) if (v[which.max(abs(v))]<0) -1 else 1)
  ord <- order(apply(z,2,function(v) min(c(which(abs(v)>=.30),p+1))))
  z <- sweep(z,2,signs,"*")[,ord,drop=FALSE]
  phi <- (model$phi*outer(signs,signs))[ord,ord,drop=FALSE]
  labels <- paste0("E",seq_len(m))
  colnames(z) <- colnames(phi) <- labels
  save("pattern",data.frame(label=keys,z))
  save("structure",data.frame(label=keys,z%*%phi))
  save("phi",data.frame(label=labels,phi))
  hits <- rowSums(abs(z)>=.30)
  save("items_efa",data.frame(item=keys,h2=h,u2=1-h,salient_count=hits,cross_loading=as.integer(hits>=2)))
  ss <- colSums(l*l)
  save("variance",data.frame(unrotated=seq_len(m),ss=ss,pct_total=100*ss/p))
  cat("Suggested:",keep,"Extracted:",m,"Common variance %:",100*mean(h),"\n")
}
run04()
