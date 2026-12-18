# Run from the repo root with Rscript tests/reference_review.R (no arguments).
# Only use with the original synthetic dataset. Never modify it.
for (pkg in c("psych","GPArotation","lavaan","semTools"))
  stopifnot(requireNamespace(pkg,quietly=TRUE))
options(mc.cores=1)
run <- function(file) {
  log <- capture.output(sys.source(file.path("R",file),envir=new.env()))
  after <- trimws(sub("^.*flags[.] ","",grep("flags[.] ",log,value=TRUE)))
  if (any(startsWith(log,"VALIDITY_OUTPUT="))) return(sub("VALIDITY_OUTPUT=","",grep("^VALIDITY_OUTPUT=",log,value=TRUE)))
  stopifnot(length(after)==1)
  after
}
read <- function(d,file) read.csv(file.path(d,paste0(file,".csv")),check.names=FALSE)
results <- list()
compare <- function(label,x,y,tolerance) {
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
  error <- max(abs(as.numeric(x)-as.numeric(y)))
  results[[label]] <<- data.frame(check=label,max_abs_error=error,limit=tolerance,pass=error<=tolerance)
  cat(label,error,"\n")
}
dir.create("outputs",showWarnings=FALSE)
raw <- read("psychometrics-demo","demo_responses")
X <- raw[3:17]
X[c(5,10,15)] <- 6-X[c(5,10,15)]
blocks <- split(names(X),rep(paste0("F",1:3),each=5))
A <- X[raw$group=="A",]
B <- X[raw$group=="B",]
d <- run("02_item_analysis.R")
compare("01 scored items",as.matrix(read(d,"scored")[names(X)]),as.matrix(X),0)
it <- read(d,"items")
alpha <- lapply(blocks,function(k) psych::alpha(X[k],n.iter=1,warnings=FALSE))
compare("02 item-rest",it$item_rest,unlist(lapply(alpha,function(a) a$item.stats$r.drop)),1e-9)
compare("02 deleted alpha",it$alpha_deleted,unlist(lapply(alpha,function(a) a$alpha.drop$raw_alpha)),1e-9)
rel <- read(run("03_reliability.R"),"reliability")
metric <- function(m) rel$estimate[rel$metric==m]
compare("03 raw alpha",metric("alpha_raw"),sapply(alpha,function(a) a$total$raw_alpha),1e-9)
compare("03 standardized alpha",metric("alpha_standardized"),sapply(alpha,function(a) a$total$std.alpha),1e-9)
poly <- function(x) as.matrix(lavaan::lavCor(x,ordered=names(x),output="cor"))
compare("03 ordinal alpha",metric("alpha_ordinal"),sapply(blocks,function(k) psych::alpha(poly(X[k]),n.obs=nrow(X))$total$std.alpha),1e-5)
omega <- function(k) {
  s <- sapply(X[k],sd)
  l <- as.vector(psych::fa(X[k],nfactors=1,fm="minres",rotate="none",scores="none")$loadings)
  sum(l*s)^2/(sum(l*s)^2+sum((1-l*l)*s^2))
}
compare("03 omega ULS",metric("omega_total"),sapply(blocks,omega),1e-4)
d <- run("04_efa.R")
r <- poly(A)
compare("04 polychoric",as.matrix(read(d,"matrix")[-1]),r,1e-5)
compare("04 KMO",read(d,"diagnostics")$kmo,psych::KMO(r)$MSA,1e-5)
compare("04 Bartlett",read(d,"diagnostics")$bartlett_pearson,psych::cortest.bartlett(cor(A),nrow(A))$chisq,1e-7)
base <- psych::fa(r,nfactors=3,n.obs=300,fm="minres",rotate="none",scores="none")
L <- as.matrix(read(d,"pattern")[-1])
P <- as.matrix(read(d,"phi")[-1])
compare("04 common matrix",L%*%P%*%t(L),tcrossprod(unclass(base$loadings)),1e-4)
rot <- GPArotation::quartimin(unclass(base$loadings),eps=1e-7,maxit=2000)
cc <- psych::factor.congruence(L,rot$loadings,digits=9)
j <- apply(abs(cc),1,which.max)
stopifnot(!anyDuplicated(j))
compare("04 quartimin",L,sweep(rot$loadings[,j],2,sign(diag(cc[,j])),"*"),.001)
syntax <- paste(sapply(names(blocks),function(f) paste(f,"=~",paste(blocks[[f]],collapse=" + "))),collapse="\n")
fit <- lavaan::cfa(syntax,data=B,ordered=names(B),std.lv=TRUE,estimator="WLSMV")
d <- run("05_cfa.R")
compare("05 direct lavaan",as.numeric(read(d,"fit")[1,c("chisq","cfi","rmsea","srmr")]),
        lavaan::fitMeasures(fit,c("chisq.scaled","cfi.scaled","rmsea.scaled","srmr")),1e-6)
d <- run("06_invariance.R")
fd <- read(d,"fit")
compare("06 df increments",diff(fd$df),c(30,12,12,15),0)
multi <- lavaan::cfa(syntax,data=data.frame(X,grp=raw$group),group="grp",ordered=names(X),
                     std.lv=TRUE,parameterization="theta",estimator="WLSMV")
compare("06 configural lavaan",fd$chisq[1],lavaan::fitMeasures(multi,"chisq.scaled"),1e-4)
d <- run("07_validity.R")
constructs <- read(d,"constructs")
pairs <- read(d,"pairs")
compare("07 AVE",constructs$ave,semTools::AVE(fit,obs.var=FALSE),1e-7)
compare("07 CR",constructs$cr_std,unlist(semTools::compRelSEM(fit,ord.scale=FALSE,obs.var=FALSE)),1e-7)
for (ord in c(FALSE,TRUE)) {
  h <- semTools::htmt(syntax,data=B,ordered=if(ord) names(B) else NULL,htmt2=FALSE,absolute=TRUE)
  compare(paste("07 HTMT ordinal",ord),if(ord) pairs$htmt_polychoric else pairs$htmt_pearson,h[lower.tri(h)],1e-6)
}
person <- read(run("08_norms.R"),"individual")
totals <- lapply(blocks,function(k) rowSums(X[k]))
compare("08 Z",person$z,unlist(lapply(totals,scale)),1e-9)
compare("08 PR",person$percentile_rank,unlist(lapply(totals,function(s) (rank(s)-.5)*100/length(s))),1e-9)
dest <- tempfile("review_",tmpdir="outputs")
dir.create(dest)
write.csv(do.call(rbind,results),file.path(dest,"benchmarks.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(dest,"versions.txt"))
cat(dest,"\n")
stopifnot(all(sapply(results,function(t) t$pass)))
