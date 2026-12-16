# Multigroup CFA. Run from the project root. Documentation: docs/ar/06_invariance.md
for (pkg in c("lavaan","semTools")) {
  if (!requireNamespace(pkg,quietly=TRUE)) stop("Install missing package: ",pkg)
}

run06 <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  opt <- c("psychometrics-demo","WLSMV","none")
  if (length(args)>3) stop("Expected folder, estimator and optional release")
  opt[seq_along(args)] <- args
  method <- toupper(opt[2])
  stopifnot(method %in% c("ML","MLR","WLSMV"))
  ordinal <- method=="WLSMV"
  e <- new.env()
  sys.source("R/01_data_preparation.R",envir=e)
  out <- e$dest
  save <- function(name,x) write.csv(x,file.path(out,paste0(name,".csv")),na="",row.names=FALSE,fileEncoding="UTF-8")
  notes <- character()
  stage <- "input"
  record <- function(expr) withCallingHandlers(expr,warning=function(w) {
    notes <<- unique(c(notes,paste(stage,conditionMessage(w))))
    invokeRestart("muffleWarning")
  })
  on.exit(writeLines(if(length(notes)) notes else "No warnings recorded",file.path(out,"warnings.txt")),add=TRUE)
  items <- e$items
  fac <- unique(items$factor)
  if (any(table(items$factor)<3)) stop("At least three items per factor required")
  g <- e$scored$group
  if (is.null(g) || any(g %in% c("","NA")) || length(unique(g))<2)
    stop("Provide at least two nonmissing groups")
  if (anyDuplicated(e$scored$id) || any(e$scored$id=="")) stop("Independent groups require unique nonempty IDs")
  groups <- unique(g)
  raw <- e$scored[items$variable]
  ok <- complete.cases(raw)
  counts <- function(x) as.integer(table(factor(x,levels=groups)))
  sizes <- data.frame(group=groups,total=counts(g),included=counts(g[ok]),excluded=counts(g[!ok]))
  save("group_sizes",sizes)
  p <- nrow(items)
  if (any(sizes$included<=p)) stop("Too few complete cases in a group")
  x <- raw[ok,,drop=FALSE]
  names(x) <- keys <- paste0("X",seq_len(p))
  x$grp <- factor(g[ok],levels=groups)
  for (gr in groups) {
    block <- x[x$grp==gr,keys,drop=FALSE]
    if (any(vapply(block,sd,numeric(1))==0) || qr(cor(block))$rank<p)
      stop("Constant item or singular matrix in group ",gr)
  }
  if (ordinal) {
    freq <- lapply(seq_len(p),function(i) {
      lv <- as.numeric(strsplit(items$values[i],"|",fixed=TRUE)[[1]])
      a <- table(group=x$grp,category=factor(x[[i]],levels=lv))
      data.frame(item=items$variable[i],as.data.frame(a))
    })
    freq <- do.call(rbind,freq)
    save("categories",freq)
    if (any(freq$Freq==0)) stop("A declared response category is absent. Review categories.csv")
    if (any(freq$Freq<5)) notes <- c(notes,"Sparse response categories. Inspect categories.csv")
    ncat <- vapply(x[keys],function(y) length(unique(y)),integer(1))
    if (any(ncat<4 | ncat>10)) stop("This ordinal sequence requires 4 to 10 observed categories per item")
  }
  latent <- paste0("L",seq_along(fac))
  index <- match(items$factor,fac)
  model <- paste(vapply(seq_along(fac),function(j)
    paste(latent[j],"=~",paste(keys[index==j],collapse=" + ")),character(1)),collapse="\n")
  lookup <- setNames(c(items$variable,fac),c(keys,latent))
  save("key",data.frame(internal=names(lookup),original=unname(lookup)))
  steps <- c(configural="",thresholds="thresholds",metric="loadings",scalar="intercepts",strict="residuals")
  if (!ordinal) steps <- steps[names(steps)!="thresholds"]
  release <- ""
  release_at <- Inf
  if (opt[3]!="none") {
    token <- strsplit(opt[3],":",fixed=TRUE)[[1]]
    if (length(token)<2 || !token[1] %in% names(steps)[-1]) stop("Check release stage")
    i <- match(token[2],items$variable)
    if (is.na(i)) stop("Unknown item")
    k <- keys[i]
    release_at <- match(token[1],names(steps))
    if (token[1]=="thresholds") {
      if (length(token)!=3 || !token[3] %in% paste0("t",3:(ncat[i]-1)))
        stop("Only t3 and higher may be released, leaving two anchors")
      release <- paste0(k,"|",token[3])
    } else {
      if (length(token)!=2) stop("Specify stage:item")
      release <- switch(token[1],metric=paste0(latent[index[i]],"=~",k),
                        scalar=paste0(k,"~1"),strict=paste0(k,"~~",k))
    }
  }
  fit_rows <- comparisons <- params <- list()
  fit_one <- function(i,name,free="") {
    stage <<- name
    eq <- if (i==1) "" else unname(steps[2:i])
    ord <- if (ordinal) keys else NULL
    syntax <- record(semTools::measEq.syntax(configural.model=model,data=x,group="grp",
       ordered=ord,parameterization="theta",ID.fac="std.lv",ID.cat="Wu.Estabrook.2016",
       group.equal=eq,group.partial=free))
    txt <- as.character(syntax)
    writeLines(txt,file.path(out,paste0(name,".lav")))
    fit <- record(lavaan::cfa(txt,data=x,group="grp",group.label=groups,ordered=ord,
                             parameterization="theta",estimator=method,meanstructure=TRUE))
    if (!lavaan::lavInspect(fit,"converged") || !record(lavaan::lavInspect(fit,"post.check")))
      stop(name,": check convergence and admissibility")
    for (a in lavaan::lavInspect(fit,"cov.lv"))
      if (min(eigen(a,symmetric=TRUE,only.values=TRUE)$values)<=1e-8) stop(name,": singular latent covariance")
    pe <- record(lavaan::parameterEstimates(fit,standardized=TRUE))
    if (any(pe$op=="~~" & pe$lhs==pe$rhs & pe$est<=0)) stop(name,": nonpositive variance")
    params[[name]] <<- data.frame(model=name,group=groups[pe$group],
                   pe[,c("lhs","op","rhs","est","se","std.all")])
    fm <- record(lavaan::fitMeasures(fit))
    val <- function(s) unname(fm[if(method=="ML") s else paste0(s,".scaled")])
    row <- data.frame(model=name,estimator=method,family=if(method=="ML") "standard" else "scaled",
          chisq=val("chisq"),df=val("df"),p=val("pvalue"),cfi=val("cfi"),tli=val("tli"),
          rmsea=val("rmsea"),srmr=unname(fm["srmr"]),release=if(nzchar(free)) opt[3] else "")
    if (any(!is.finite(as.matrix(row[4:10])))) stop(name,": missing fit index")
    fit_rows[[name]] <<- row
    fit
  }
  compare <- function(a,b,from,to) {
    stage <<- paste(from,to)
    rule <- switch(method,WLSMV="satorra.2000",MLR="satorra.bentler.2001",ML="standard")
    tab <- record(lavaan::lavTestLRT(a,b,method=rule))
    delta <- function(k) fit_rows[[to]][[k]]-fit_rows[[from]][[k]]
    stat <- tab[["Chisq diff"]][2]
    df <- tab[["Df diff"]][2]
    prob <- tab[["Pr(>Chisq)"]][2]
    if (!is.finite(df) || df<=0) stop("Non-increasing df: ",stage)
    if (!is.finite(stat) || stat<0 || !is.finite(prob)) {
      notes <<- c(notes,paste(stage,"Difference test unavailable. Do not interpret p."))
      prob <- NA_real_
    }
    comparisons[[length(comparisons)+1]] <<- data.frame(from=from,to=to,
        delta_cfi=delta("cfi"),delta_rmsea=delta("rmsea"),delta_srmr=delta("srmr"),
        difference_test=rule,chisq_diff=stat,df_diff=df,p_diff=prob)
  }
  full <- list()
  for (i in seq_along(steps)) {
    name <- names(steps)[i]
    full[[i]] <- fit_one(i,name)
    if (i>1) compare(full[[i-1]],full[[i]],names(steps)[i-1],name)
  }
  save("fit",do.call(rbind,fit_rows))
  save("comparisons",do.call(rbind,comparisons))
  if (is.finite(release_at)) {
    prev <- full[[release_at-1]]
    prev_name <- names(steps)[release_at-1]
    for (i in release_at:length(steps)) {
      name <- paste0("partial_",names(steps)[i])
      partial <- fit_one(i,name,release)
      if (fit_rows[[names(steps)[i]]]$df-fit_rows[[name]]$df!=length(groups)-1)
        stop("Unexpected df after release. Inspect model identification.")
      compare(prev,partial,prev_name,name)
      compare(partial,full[[i]],name,names(steps)[i])
      prev <- partial
      prev_name <- name
    }
    save("fit",do.call(rbind,fit_rows))
    save("comparisons",do.call(rbind,comparisons))
  }
  save("parameters",do.call(rbind,params))
  writeLines(c(R.version.string,paste("lavaan",packageVersion("lavaan")),
               paste("semTools",packageVersion("semTools"))),file.path(out,"versions.txt"))
  cat("MI_OUTPUT=",normalizePath(out,winslash="/"),"\n",sep="")
}
run06()
