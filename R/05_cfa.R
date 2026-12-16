# Confirmatory factor analysis of simple-structure scales, run from repository root.
if (!requireNamespace("lavaan", quietly=TRUE))
  stop('Install lavaan in R: install.packages("lavaan")')

draw_model <- function(load, phi, path, estimator, n) {
  factors <- unique(load$factor)
  p <- nrow(load)
  png(path, width=1350, height=round(360+65*p+50*length(factors)), res=150)
  on.exit(dev.off())
  par(mar=rep(0,4),family="sans")
  plot.new()
  plot.window(xlim=c(0,100),ylim=c(-2-length(factors)*.77,p+3),xaxs="i",yaxs="i")
  text(5,p+2.15,"Confirmatory factor analysis",adj=0,font=2,cex=1.42,col="#12354b")
  text(5,p+1.28,sprintf("%s   |   n = %d   |   Standardized loadings",estimator,n),adj=0,col="#406077")
  cols <- c("#086b66","#37549b","#874337","#6a4786")
  pos <- p
  for (i in seq_along(factors)) {
    block <- load[load$factor==factors[i],]
    col <- cols[(i-1)%%length(cols)+1]
    yy <- pos-seq_len(nrow(block))+1
    center <- mean(yy)
    rect(5,center-.52,27,center+.52,col=col,border=NA)
    text(16,center,factors[i],col="white",font=2,cex=min(1,14/nchar(factors[i])))
    for (j in seq_along(yy)) {
      y <- yy[j]
      arrows(27,center,57,y,length=.075,col=col,lwd=1.35)
      text(62,y,sprintf("%.3f",block$std[j]),col=col,font=2,cex=.85)
      rect(69,y-.36,95,y+.36,col="#eef3f7",border=NA)
      text(82,y,block$item[j],col="#12354b",cex=min(.86,17/nchar(block$item[j])))
    }
    pos <- pos-length(yy)
  }
  if (length(factors)>1) {
    text(5,-.17,"Factor correlations",adj=0,font=2,col="#12354b")
    for (i in 2:length(factors)) {
      line <- paste(sprintf("%s / %s  %.3f",factors[i],factors[1:(i-1)],phi[i,1:(i-1)]),collapse="      ")
      text(5,-.4-.75*(i-1),line,adj=0,cex=min(.86,76/nchar(line)),col="#264858")
    }
  }
}

run_cfa <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  opts <- c("psychometrics-demo","B","WLSMV")
  if (length(args)>3) stop("Expected folder, group, estimator")
  opts[seq_along(args)] <- args
  group <- opts[2]
  method <- toupper(opts[3])
  stopifnot(method %in% c("ML","MLR","WLSMV"))
  prep <- new.env()
  sys.source("R/01_data_preparation.R",envir=prep)
  out <- prep$dest
  save <- function(name,x) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,
                                     na="",fileEncoding="UTF-8")
  items <- prep$items
  factors <- unique(items$factor)
  if (any(table(items$factor)<3)) stop("This workflow requires at least three items per factor")
  use <- prep$scored
  if (group!="ALL") {
    if (!"group" %in% names(use)) stop("No group column. Specify ALL.")
    use <- use[use$group==group,,drop=FALSE]
  }
  complete <- complete.cases(use[items$variable])
  selected <- use[complete,,drop=FALSE]
  x <- selected[items$variable]
  n <- nrow(x)
  p <- ncol(x)
  if (n<=p || any(vapply(x,function(y) length(unique(y))<2,logical(1))))
    stop("Review group, sample size, missingness and constant items")
  if (any(selected$id=="") || anyDuplicated(selected$id)) stop("Missing or duplicate IDs")
  if (qr(cor(x))$rank<p) stop("Singular item matrix")
  if (method=="WLSMV" && any(vapply(x,function(y) length(unique(y))>10,logical(1))))
    stop("Review response levels before ordinal analysis")
  names(x) <- paste0("X",seq_len(p))
  f <- paste0("L",seq_along(factors))
  syntax <- function(fac,keys) paste(fac,"=~",paste(keys,collapse=" + "))
  target <- paste(vapply(seq_along(f),function(i)
    syntax(f[i],names(x)[items$factor==factors[i]]),character(1)),collapse="\n")
  models <- list(target=target)
  if (length(f)>1) models$single <- syntax("L1",names(x))
  warnings_seen <- character()
  capture <- function(expr) withCallingHandlers(expr,warning=function(w) {
    warnings_seen <<- unique(c(warnings_seen,conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  on.exit(writeLines(if(length(warnings_seen)) warnings_seen else "No warnings recorded",
                     file.path(out,"warnings.txt")),add=TRUE)
  summaries <- list()
  for (label in names(models)) {
    fit <- capture(lavaan::cfa(models[[label]],data=x,std.lv=TRUE,estimator=method,
             ordered=if(method=="WLSMV") names(x) else NULL,missing="listwise"))
    if (!lavaan::lavInspect(fit,"converged")) stop(label,": estimation failed")
    phi <- as.matrix(lavaan::lavInspect(fit,"cor.lv"))
    if (!capture(lavaan::lavInspect(fit,"post.check")) ||
        min(eigen(phi,symmetric=TRUE,only.values=TRUE)$values)<1e-7 ||
        any(diag(lavaan::lavInspect(fit,"theta"))<=0))
      stop(label,": inadmissible solution, check factor correlations and residuals")
    fm <- capture(lavaan::fitMeasures(fit,rmsea.ci.level=.90))
    getfit <- function(key) if (key %in% names(fm)) unname(fm[key]) else NA_real_
    scaled <- function(key) getfit(if (method=="ML") key else paste0(key,".scaled"))
    summaries[[label]] <- data.frame(model=label,group=group,n=n,excluded=sum(!complete),
      estimator=method,version=as.character(packageVersion("lavaan")),
      family=if(method=="ML") "standard" else "scaled",
      chisq=scaled("chisq"),df=scaled("df"),p=scaled("pvalue"),cfi=scaled("cfi"),tli=scaled("tli"),
      rmsea=scaled("rmsea"),lower90=scaled("rmsea.ci.lower"),upper90=scaled("rmsea.ci.upper"),
      srmr=getfit("srmr"),aic=getfit("aic"),bic=getfit("bic"))
    if (label!="target") next
    ss <- capture(lavaan::standardizedSolution(fit,type="std.all",level=.95))
    ld <- ss[ss$op=="=~",]
    load <- data.frame(factor=factors[match(ld$lhs,f)],item=items$variable[match(ld$rhs,names(x))],
                       std=ld$est.std,se=ld$se,lower95=ld$ci.lower,upper95=ld$ci.upper,
                       r_squared=ld$est.std^2)
    if (any(!is.finite(load$std)) || any(abs(load$std)>=1)) stop("Check standardized loadings")
    if (any(!is.finite(load$se))) warnings_seen <- c(warnings_seen,"Missing loading standard errors")
    save("loadings",load)
    dimnames(phi) <- list(factors,factors)
    save("factor_correlations",data.frame(factor=factors,phi,check.names=FALSE))
    if (method=="WLSMV") {
      pe <- lavaan::parameterEstimates(fit)
      th <- pe[pe$op=="|",]
      save("thresholds",data.frame(item=items$variable[match(th$lhs,names(x))],
            threshold=th$rhs,estimate=th$est,se=th$se))
    }
    mi <- tryCatch(capture(lavaan::modindices(fit,sort.=TRUE)),error=function(e) {
      warnings_seen <<- c(warnings_seen,conditionMessage(e))
      NULL
    })
    if (!is.null(mi)) {
      map <- setNames(c(items$variable,factors),c(names(x),f))
      mi <- mi[mi$op %in% c("=~","~~") & is.finite(mi$mi),c("lhs","op","rhs","mi","epc","sepc.all")]
      mi$lhs <- unname(map[mi$lhs])
      mi$rhs <- unname(map[mi$rhs])
      save("modification_indices",mi)
    }
    draw_model(load,phi,file.path(out,"cfa.png"),method,n)
  }
  save("fit",do.call(rbind,summaries))
  cat("CFA_OUTPUT=",normalizePath(out,winslash="/"),"\n",sep="")
}
run_cfa()
