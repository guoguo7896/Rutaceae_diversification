# Four models; ONE optimization per model; state-specific sampling; AICc only.
# Rscript MuHiSSE_parallel20_once.R check|run|summarize [Leaves|Geo|Fruit|Thorn|Kop]
options(stringsAsFactors=FALSE, warn=1)
ROOT <- Sys.getenv("RUTACEAE_ROOT", "/path")
DATA <- file.path(ROOT,"/data")
OUT <- Sys.getenv("MUHISSE_OUT",file.path(ROOT,"MuHiSSE","results_parallel20_once_state_sampling"))
TOTAL <- 2207L
TRAITS <- c("Leaves","Geo","Fruit","Thorn","Kop")
MODELS <- c("trait_only","regime_only","additive_H2","joint_full_H2")
NSTART <- 1L
MAXEVAL <- as.integer(Sys.getenv("MUHISSE_MAXEVAL","100000"))
WORKERS <- as.integer(Sys.getenv("MUHISSE_WORKERS","20"))
SEED <- 123456
VERSION <- "parallel20-independent-once-state-sampling-v1"
args <- commandArgs(TRUE)
MODE <- if(length(args)) args[1] else "check"
stopifnot(MODE %in% c("check","run","summarize"),MAXEVAL>0,WORKERS>=1)
selected <- if(length(args)>=2) args[2] else TRAITS
if(!all(selected %in% TRAITS)) stop("Unknown trait")
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
if(length(script_arg)!=1) stop("Run this file using Rscript")
SCRIPT <- normalizePath(sub("^--file=","",script_arg),mustWork=TRUE)
REF_PATH <- file.path(dirname(SCRIPT),"../data/MuHiSSE_sampling_reference.csv")
if(!file.exists(REF_PATH)) stop("Missing companion reference: ",REF_PATH)
SCRIPT_MD5 <- unname(tools::md5sum(SCRIPT))
# Order: regime first, trait second; 00,01,10,11.
# Denominators include only species with BOTH variables known, NOT all 2207.
SAMPLE_N <- list(Leaves=c(303,357,34,58),Geo=c(290,350,52,38),
 Fruit=c(518,140,63,30),Thorn=c(597,69,65,27),Kop=c(400,222,66,22))
POP_KNOWN_N <- list(Leaves=c(958,997,47,86),Geo=c(762,1058,71,56),
 Fruit=c(1520,458,83,51),Thorn=c(1764,191,91,42),Kop=c(990,720,93,31))
REF_COL <- c(Leaves="leaves",Geo="Geo",Fruit="fruit",Thorn="thorn",Kop="Kop")
SAMPLING <- Map(function(n,N)n/N,SAMPLE_N,POP_KNOWN_N)
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
 VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1")
for(p in c("hisse","ape","nloptr"))
 if(!requireNamespace(p,quietly=TRUE)) stop("Missing R package: ",p)
HISSE_VERSION <- as.character(utils::packageVersion("hisse"))
if(!HISSE_VERSION %in% c("2.1.11","2.1.13")) stop("Revalidate adapter for hisse ",HISSE_VERSION)
if(HISSE_VERSION=="2.1.13") message("hisse 2.1.13: checking likelihood adapter at runtime.")
for(d in c("audit","fits","tables","plots","logs"))
 dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
csv <- function(x,path) write.csv(x,path,row.names=FALSE,na="")
atomic_save <- function(x,path) {
 tmp<-paste0(path,".tmp");saveRDS(x,tmp)
 if(!file.rename(tmp,path)) stop("Cannot save: ",path)
}
hash_object <- function(x) {
 p<-tempfile();on.exit(unlink(p));saveRDS(x,p,version=3);unname(tools::md5sum(p))
}
read_table <- function(path) {
 x<-read.csv(path,check.names=FALSE,fileEncoding="UTF-8-BOM",na.strings=c("","NA","NaN","?"))
 if(!"Species" %in% names(x)) stop("Species column missing: ",path)
 x$Species<-trimws(as.character(x$Species))
 if(anyNA(x$Species)||any(!nzchar(x$Species))||anyDuplicated(x$Species)) stop("Invalid species names: ",path)
 x
}
binary <- function(x,label) {
 z<-suppressWarnings(as.numeric(as.character(x)))
 if(any(!is.na(x)&is.na(z))||any(!is.na(z)&!z %in% 0:1)) stop(label," must be 0,1,NA")
 z
}
reference_key <- function(x) gsub("-","",gsub("[[:space:]]+","_",trimws(x)),fixed=TRUE)
prepare <- function() {
 files<-c("path/rutaceae_time.tre",file.path(DATA,c("../data/species_traits.csv","../data/regime_observed_764.csv")))
 if(any(!file.exists(files))) stop("Missing inputs: ",paste(files[!file.exists(files)],collapse="; "))
 phy<-ape::read.tree(files[1]);tr<-read_table(files[2]);reg<-read_table(files[3])
 if(inherits(phy,"multiPhylo")) stop("Supply one dated tree")
 if(anyNA(phy$tip.label)||anyDuplicated(phy$tip.label)||any(!nzchar(phy$tip.label))) stop("Invalid tree tip names")
 if(ape::Ntip(phy)!=764L) stop("Sampling reference requires original 764-tip tree")
 if(!"Fruit" %in% names(tr)&&"Fruits" %in% names(tr)) tr$Fruit<-tr$Fruits
 if(!"regime" %in% names(reg)&&"n_areas" %in% names(reg)) {
  ar<-suppressWarnings(as.numeric(as.character(reg$n_areas)))
  if(any(!is.na(reg$n_areas)&is.na(ar))||any(!is.na(ar)&(ar<1|ar!=floor(ar)))) stop("Invalid n_areas")
  reg$regime<-ifelse(is.na(ar),NA_integer_,as.integer(ar>=2))
 }
 if(!all(TRAITS %in% names(tr))||!"regime" %in% names(reg)) stop("Missing trait/regime columns")
 for(t in TRAITS) tr[[t]]<-binary(tr[[t]],t)
 reg$regime<-binary(reg$regime,"regime")
 ref<-read.csv(REF_PATH,check.names=FALSE,na.strings=c("","NA"))
 stopifnot(nrow(ref)==764L,all(c("taxon","species","regime",REF_COL) %in% names(ref)))
 rk<-reference_key(ref$taxon);pk<-reference_key(ref$species)
 if(anyDuplicated(rk)||anyDuplicated(pk)) stop("Ambiguous reference keys")
 qi<-match(reference_key(phy$tip.label),rk)
 missing<-is.na(qi);qi[missing]<-match(reference_key(phy$tip.label[missing]),pk)
 if(anyNA(qi)||anyDuplicated(qi)) stop("Tree species differ from audited reference")
 ti<-match(phy$tip.label,tr$Species);ri<-match(phy$tip.label,reg$Species)
 # Exact tree-to-input matching. Reference punctuation matches are separately audited.
 csv(data.frame(tree_name=phy$tip.label,reference_taxon=ref$taxon[qi]),file.path(OUT,"audit","reference_name_matches.csv"))
 csv(data.frame(Species=setdiff(tr$Species,phy$tip.label)),file.path(OUT,"audit","trait_species_not_in_tree.csv"))
 csv(data.frame(Species=setdiff(reg$Species,phy$tip.label)),file.path(OUT,"audit","regime_species_not_in_tree.csv"))
 rv<-reg$regime[ri]
 if(anyNA(rv)||any(rv!=ref$regime[qi])) stop("Regime differs from audited nine-region reference")
 inputs<-list();audits<-counts<-list()
 for(t in TRAITS) {
  tv<-tr[[t]][ti];refv<-ref[[REF_COL[[t]]]][qi]
  agree<-(is.na(tv)&is.na(refv))|(!is.na(tv)&!is.na(refv)&tv==refv)
  if(!all(agree)) stop("Trait values/missingness differ from reference: ",t)
  ok<-!is.na(tv)&!is.na(rv)
  csv(data.frame(Species=phy$tip.label[!ok],reason=rep("missing_trait",sum(!ok))),file.path(OUT,"audit",paste0(t,"_excluded.csv")))
  tree<-ape::keep.tip(phy,phy$tip.label[ok]);tree$node.label<-NULL
  if(!ape::is.rooted(tree)||!ape::is.binary(tree)||!ape::is.ultrametric(tree)||
   any(!is.finite(tree$edge.length))||any(tree$edge.length<=0)) stop("Invalid dated extant tree: ",t)
  j<-match(tree$tip.label,phy$tip.label)
  dat<-data.frame(Species=tree$tip.label,regime=rv[j],trait=tv[j])
  ct<-tabulate(2*dat$regime+dat$trait+1,nbins=4)
  if(!identical(as.integer(ct),as.integer(SAMPLE_N[[t]]))) stop("Joint counts differ from reference: ",t)
  balanced<-all(ct>=20)&&min(table(dat$regime))>=.1*nrow(dat)
  if(!balanced) warning(t,": small/unbalanced cells; inspect audit")
  z<-list(phy=tree,data=dat,f=unname(SAMPLING[[t]]),trait=t)
  z$fingerprint<-hash_object(list(z,VERSION,SCRIPT_MD5,HISSE_VERSION,MAXEVAL,SEED,
   unname(tools::md5sum(c(files,REF_PATH)))))
  inputs[[t]]<-z
  csv(transform(dat,state=2*regime+trait),file.path(OUT,"audit",paste0(t,"_combined_4state.csv")))
  atomic_save(z,file.path(OUT,"audit",paste0(t,"_input.rds")))
  audits[[t]]<-data.frame(trait=t,n_tree=ape::Ntip(phy),n_analyzed=nrow(dat),n_excluded=sum(!ok),
   f00=z$f[1],f01=z$f[2],f10=z$f[3],f11=z$f[4],
   full_known_joint=sum(POP_KNOWN_N[[t]]),full_unknown_joint=TOTAL-sum(POP_KNOWN_N[[t]]),balance_screen_pass=balanced)
  counts[[t]]<-data.frame(trait=t,state=c("00","01","10","11"),tree_n=ct,full_known_N=POP_KNOWN_N[[t]],f=z$f)
 }
 csv(do.call(rbind,audits),file.path(OUT,"audit","sampling_and_missingness.csv"))
 csv(do.call(rbind,counts),file.path(OUT,"audit","four_state_sampling_counts.csv"))
 csv(data.frame(file=c(files,REF_PATH,SCRIPT),md5=unname(tools::md5sum(c(files,REF_PATH,SCRIPT)))),file.path(OUT,"audit","input_checksums.csv"))
 capture.output(sessionInfo(),file=file.path(OUT,"audit","sessionInfo.txt"))
 inputs
}


# Obtain the package's *unchanged* negative log-likelihood and prepared data.
# A local function environment intercepts the optimizer once; the installed
# namespace and its likelihood are never altered. This is version dependent.
context <- function(input,model) {
  tau<-switch(model,trait_only=c(1,2,1,2,3,4,3,4),regime_only=c(1,1,2,2,3,3,4,4),1:8)
  tm<-hisse::TransMatMakerMuHiSSE(hidden.traits=1,make.null=TRUE)
  cap<-new.env(parent=emptyenv())
  env<-new.env(parent=asNamespace("hisse"))
  env$nloptr<-function(x0,eval_f,ub,lb,opts,...) {
    cap$args<-list(...);cap$fn<-eval_f
    list(solution=x0,objective=do.call(eval_f,c(list(x0),cap$args)))
  }
  fun<-hisse::MuHiSSE;environment(fun)<-env
  fit<-fun(phy=input$phy,data=input$data,f=input$f,turnover=tau,eps=rep(1,8),hidden.states=TRUE,
    trans.rate=tm,sann=FALSE,starting.vals=c(.1,.1,.01),root.type="madfitz",condition.on.survival=TRUE,dt.threads=1)
  if(is.null(cap$fn)) stop("Likelihood adapter incompatible with installed hisse")
  objective<-function(p) do.call(cap$fn,c(list(p),cap$args))
  ids<-fit$index.par
  # hisse appends a fixed-zero sentinel (including psi for extant-only trees).
  # It has an index but is not a free optimization parameter.
  theta<-vapply(seq_along(fit$lower.bounds),function(k) log(fit$solution[which(ids==k)[1]]),numeric(1))
  if(abs(objective(theta)+fit$loglik)>1e-6) stop("Likelihood adapter identity check failed")
  list(fit=fit,fn=objective,theta=theta,lower=fit$lower.bounds,upper=fit$upper.bounds,ids=ids,tm=tm)
}
full_theta <- function(fit) vapply(seq_along(fit$lower.bounds),function(k)
  log(fit$solution[which(fit$index.par==k)[1]]),numeric(1))

# Additivity is defined on the turnover (and, at shared eps, raw net-rate) scale:
# tau11H = tau01H + tau10H - tau00H for H=A,B. Positive derived rates enforced.
# No-interaction is a two-constraint null, NOT trait-only or regime-only.
mapping <- function(ctx,additive=FALSE) {
  if(!additive) return(list(expand=identity,reduce=identity,lower=ctx$lower,upper=ctx$upper))
  stopifnot(identical(as.integer(ctx$ids[1:4]),1:4))
  keep<-setdiff(seq_along(ctx$theta),c(4,8))
  expand<-function(z) {
    p<-numeric(length(ctx$theta));p[keep]<-z
    for(i in c(1,5)) {
      a<-exp(p[i+1])+exp(p[i+2])-exp(p[i])
      if(!is.finite(a)||a<=exp(ctx$lower[i+3])||a>=exp(ctx$upper[i+3])) return(NULL)
      p[i+3]<-log(a)
    };p
  }
  list(expand=expand,reduce=function(p)p[keep],lower=ctx$lower[keep],upper=ctx$upper[keep])
}
make_fit <- function(ctx,p,k,objective) {
  f<-ctx$fit;idx<-f$index.par;s<-numeric(length(idx));pos<-idx>0 & idx<=length(p)
  s[pos]<-exp(p[idx[pos]]);names(s)<-names(f$solution);f$solution<-s
  f$loglik<- -objective;f$AIC<-2*objective+2*k
  n<-ape::Ntip(f$phy);f$AICc<-if(n>k+1) f$AIC+2*k*(k+1)/(n-k-1) else Inf
  f$n_free<-k;f
}


# Independent, reproducible ONE starting vector for each trait/model task.
single_start <- function(input,model,ctx,mp) {
 set.seed(SEED+match(input$trait,TRAITS)*1000+match(model,MODELS)*100)
 p<-ctx$theta+rnorm(length(ctx$theta),sd=.35)
 p<-pmin(ctx$upper-1e-7,pmax(ctx$lower+1e-7,p))
 if(model=="additive_H2") {
  # Construct a positive additive point directly, without retries or prior fits.
  # Effects are small enough that tau01+tau10-tau00 remains positive.
  for(i in c(1L,5L)) {
   base<-ctx$theta[i]+.25*rnorm(1)
   p[i]<-base
   p[i+1]<-base+.12*tanh(rnorm(1))
   p[i+2]<-base+.12*tanh(rnorm(1))
  }
 }
 z<-mp$reduce(p);q<-mp$expand(z)
 if(is.null(q)||any(q<ctx$lower|q>ctx$upper)) stop("Invalid independent starting point: ",model)
 z
}
fit_model <- function(input,model) {
 path<-file.path(OUT,"fits",paste0(input$trait,"_",model,".rds"))
 if(file.exists(path)) {
  old<-readRDS(path)
  if(!identical(old$fingerprint,input$fingerprint)) stop("Stale fit/input mismatch: ",path,"; use a new output directory")
  cat("CACHED_FIT",input$trait,model,"; no optimization repeated\n")
  return(old)
 }
 ctx<-context(input,model);mp<-mapping(ctx,model=="additive_H2")
 fn<-function(z) {
  p<-mp$expand(z);if(is.null(p)) return(1e50)
  ans<-tryCatch(ctx$fn(p),error=function(e)1e50)
  if(length(ans)!=1||!is.finite(ans)) 1e50 else ans
 }
 z<-single_start(input,model,ctx,mp);start_obj<-fn(z)
 if(!is.finite(start_obj)||start_obj>1e40) stop("Invalid starting likelihood: ",model)
 cat("OPTIMIZE_ONCE",input$trait,model,"start_nll",start_obj,"\n");flush.console()
 ans<-nloptr::nloptr(x0=z,eval_f=fn,lb=mp$lower,ub=mp$upper,
  opts=list(algorithm="NLOPT_LN_SBPLX",maxeval=MAXEVAL,ftol_rel=1e-10,xtol_rel=1e-7))
 good<-is.finite(ans$objective)&&ans$objective<1e40&&ans$status>0
 runs<-data.frame(start=1L,initial_objective=start_obj,objective=ans$objective,
  optimizer_status=ans$status,message=ans$message)
 csv(runs,file.path(OUT,"logs",paste0(input$trait,"_",model,"_starts.csv")))
 if(!good) stop("Single optimization failed: ",model,"; ",ans$message)
 use_initial<-ans$objective>start_obj
 chosen_z<-if(use_initial)z else ans$solution
 objective<-if(use_initial)start_obj else ans$objective
 p<-mp$expand(chosen_z)
 if(is.null(p)) stop("Invalid final additive mapping")
 verified<-ctx$fn(p)
 if(!is.finite(verified)||abs(verified-objective)>1e-5) stop("Final likelihood check failed")
 record<-list(fingerprint=input$fingerprint,model=model,
  fit=make_fit(ctx,p,length(chosen_z),verified),theta=p,optimizer_status=ans$status,
  solution_source=if(use_initial)"initial_point_retained" else "optimizer",
  near_bounds=min(p-ctx$lower,ctx$upper-p)<.02,
  optimizer_limit=ans$status %in% c(5L,6L),runs=runs)
 atomic_save(record,path)
 cat("MODEL_DONE",model,"logLik",record$fit$loglik,"status",ans$status,"\n");flush.console()
 record
}

rates <- function(input,record) {
  fit<-record$fit;s<-c("00A","01A","10A","11A","00B","01B","10B","11B")
  tau<-unname(fit$solution[paste0("turnover",s)]);eps<-unname(fit$solution[paste0("eps",s)])
  if(any(!is.finite(c(tau,eps)))) stop("Invalid state rate names/values")
  tab<-data.frame(state=s,hidden_class=rep(c("A","B"),each=4),turnover=tau,eps=eps,
    speciation=tau/(1+eps),extinction=tau*eps/(1+eps),net_diversification=tau*(1-eps)/(1+eps))
  csv(tab,file.path(OUT,"tables",paste0(input$trait,"_joint_state_rates.csv")))
  con<-do.call(rbind,lapply(c("A","B"),function(h) {
    r<-tab$net_diversification[tab$hidden_class==h]
    data.frame(hidden_class=h,trait_effect_single=r[2]-r[1],trait_effect_multiple=r[4]-r[3],
      difference_in_differences=r[4]-r[3]-r[2]+r[1],state11_strictly_highest=all(r[4]>r[1:3]))
  }))
  csv(con,file.path(OUT,"tables",paste0(input$trait,"_descriptive_contrasts.csv")))
  recon<-hisse::MarginReconMuHiSSE(phy=input$phy,data=input$data,f=input$f,pars=fit$solution,
    hidden.states=1,condition.on.survival=TRUE,root.type="madfitz",AIC=fit$AIC,
    get.tips.only=TRUE,verbose=FALSE,n.cores=1,dt.threads=1)
  rr<-hisse::GetModelAveRates(recon,type="tips");j<-match(rr$taxon,input$data$Species)
  stopifnot(!anyNA(j),all(is.finite(rr$net.div)))
  rr$state<-2*input$data$regime[j]+input$data$trait[j]
  csv(rr,file.path(OUT,"tables",paste0(input$trait,"_joint_tip_rates.csv")))
  agg<-aggregate(rr[,c("net.div","speciation","extinction")],list(state=rr$state),mean)
  csv(agg,file.path(OUT,"tables",paste0(input$trait,"_joint_rate_means.csv")))
  pdf(file.path(OUT,"plots",paste0(input$trait,"_joint_tip_rate_boxplot.pdf")))
  tryCatch(boxplot(net.div~state,data=rr,xlab="Joint state (range, trait): 00,01,10,11",ylab="Net diversification / tree time unit",
    main=paste(input$trait,"conditional full-model rates")),finally=dev.off())
  atomic_save(recon,file.path(OUT,"fits",paste0(input$trait,"_reconstruction.rds")))
}


# Parent-process aggregation only: no optimization or automatic refitting here.
collect_trait <- function(t) {
 ip<-file.path(OUT,"audit",paste0(t,"_input.rds"))
 if(!file.exists(ip)) return(NULL)
 input<-readRDS(ip)
 fits<-setNames(lapply(MODELS,function(m) {
  p<-file.path(OUT,"fits",paste0(t,"_",m,".rds"))
  if(!file.exists(p)) return(NULL)
  z<-readRDS(p)
  if(!identical(z$fingerprint,input$fingerprint)) return(NULL)
  z
 }),MODELS)
 if(any(vapply(fits,is.null,logical(1)))) return(NULL)
 cmp<-do.call(rbind,lapply(MODELS,function(m) {
  z<-fits[[m]];data.frame(trait=t,model=m,n=nrow(input$data),k=z$fit$n_free,
   logLik=z$fit$loglik,AIC=z$fit$AIC,AICc=z$fit$AICc,optimizer_status=z$optimizer_status,
   optimizer_limit=z$optimizer_limit,near_bounds=z$near_bounds,solution_source=z$solution_source)
 }))
 gap1<-fits$additive_H2$fit$loglik-max(fits$trait_only$fit$loglik,fits$regime_only$fit$loglik)
 gap2<-fits$joint_full_H2$fit$loglik-fits$additive_H2$fit$loglik
 nested_ok<-gap1>=-1e-5&&gap2>=-1e-5
 nest<-data.frame(trait=t,additive_minus_best_reduced_logLik=gap1,
  full_minus_additive_logLik=gap2,nesting_check_pass=nested_ok)
 csv(nest,file.path(OUT,"tables",paste0(t,"_nesting_check.csv")))
 status<-if(!nested_ok) "review_nested_likelihood_violation" else if(any(cmp$optimizer_limit))
  "review_optimizer_limit" else if(any(cmp$solution_source=="initial_point_retained"))
  "review_initial_point_retained" else "basic_optimization_checks_passed"
 cmp$nesting_check_pass<-nested_ok
 cmp$comparison_status<-status
 # Keep numerical rankings for audit even if diagnostic flags require review.
 cmp$delta_AICc<-cmp$AICc-min(cmp$AICc)
 w<-exp(-cmp$delta_AICc/2);cmp$AICc_weight<-w/sum(w)
 cmp$fingerprint<-input$fingerprint
 csv(cmp,file.path(OUT,"tables",paste0(t,"_model_comparison.csv")))
 comp<-data.frame(trait=t,AICc_additive=fits$additive_H2$fit$AICc,
  AICc_full=fits$joint_full_H2$fit$AICc,
  delta_AICc_full_minus_additive=fits$joint_full_H2$fit$AICc-fits$additive_H2$fit$AICc,
  best_model=cmp$model[which.min(cmp$AICc)],nesting_check_pass=nested_ok,
  any_optimizer_limit=any(cmp$optimizer_limit),any_near_bounds=any(cmp$near_bounds),
  any_initial_point_retained=any(cmp$solution_source=="initial_point_retained"),
  comparison_status=status,fingerprint=input$fingerprint)
 csv(comp,file.path(OUT,"tables",paste0(t,"_full_vs_additive.csv")))
 list(cmp=cmp,comp=comp)
}
summarize <- function() {
 collected<-lapply(TRAITS,collect_trait)
 ready<-!vapply(collected,is.null,logical(1))
 cmps<-if(any(ready)) do.call(rbind,lapply(collected[ready],`[[`,"cmp")) else data.frame()
 comps<-if(any(ready)) do.call(rbind,lapply(collected[ready],`[[`,"comp")) else data.frame()
 csv(cmps,file.path(OUT,"MuHiSSE_model_comparison.csv"))
 csv(comps,file.path(OUT,"MuHiSSE_full_vs_additive.csv"))
 if(nrow(comps)) print(comps)
 jobs<-expand.grid(trait=TRAITS,model=MODELS,stringsAsFactors=FALSE)
 jobs$fit_saved<-jobs$task_completed<-FALSE
 for(i in seq_len(nrow(jobs))) {
  t<-jobs$trait[i];m<-jobs$model[i]
  q<-file.path(OUT,"audit",paste0(t,"_input.rds"))
  if(!file.exists(q)) next
  fp<-readRDS(q)$fingerprint
  p<-file.path(OUT,"fits",paste0(t,"_",m,".rds"))
  jobs$fit_saved[i]<-file.exists(p)&&identical(readRDS(p)$fingerprint,fp)
  p<-file.path(OUT,"logs",paste0(t,"_",m,"_completed.csv"))
  jobs$task_completed[i]<-file.exists(p)&&identical(read.csv(p)$fingerprint,fp)
 }
 csv(jobs,file.path(OUT,"task_status.csv"))
 writeLines(c(paste("Updated:",Sys.time()),paste("Fits saved:",sum(jobs$fit_saved),"of 20"),
  paste("Tasks completed (including full-model rates):",sum(jobs$task_completed),"of 20"),
  paste("Traits with four fits:",sum(ready),"of 5"),
  "20 independent model tasks; each model has ONE optimization. No automatic retries.",
  "No fitted parameters are passed between models; all can launch concurrently.",
  "AICc only; no LRT p-values, Holm or BH tests.",
  "Negative delta_AICc_full_minus_additive favours full; positive favours additive.",
  "A ranking with review_nested_likelihood_violation needs optimization review before interpretation.",
  "Inspect optimizer_limit, near_bounds, solution_source and comparison_status.",
  "One-start optimization and a passed nesting check do not establish global maxima.",
  "Sampling denominators are known-joint-state counts; unknown states are not imputed.",
  "Full-model tip rates/contrasts are descriptive conditional estimates.",
  "Regime describes present-day range breadth, not directly historical ecological opportunity."),
  file.path(OUT,"STATUS.txt"))
 invisible(collected)
}

adapter_check <- function() {
  # A version number alone does not establish compatibility with private APIs.
  required<-c("phy","data","f","turnover","eps","hidden.states","trans.rate","sann","starting.vals","dt.threads")
  if(!all(required %in% names(formals(hisse::MuHiSSE)))) stop("Incompatible MuHiSSE function arguments")
  had_seed<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had_seed) oldseed<-get(".Random.seed",envir=.GlobalEnv)
  on.exit({if(had_seed)assign(".Random.seed",oldseed,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  set.seed(907L);phy<-ape::rcoal(24);phy$tip.label<-paste0("adapter_tip_",1:24)
  dat<-data.frame(Species=phy$tip.label,regime=rep(c(0,0,1,1),6),trait=rep(c(0,1,0,1),6))
  inp<-list(phy=phy,data=dat,f=c(.3,.4,.7,.6),trait="adapter_test")
  reports<-list()
  for(m in MODELS) {
    ctx<-context(inp,m);expected<-if(m %in% c("trait_only","regime_only"))14L else 18L
    if(length(ctx$theta)!=expected||length(ctx$lower)!=expected||length(ctx$upper)!=expected)
      stop("Free-parameter layout changed in hisse ",HISSE_VERSION,": ",m)
    if(!identical(dim(ctx$tm),c(8L,8L))) stop("Transition matrix layout changed")
    states<-c("00A","01A","10A","11A","00B","01B","10B","11B")
    loc<-match(paste0("turnover",states),names(ctx$fit$solution))
    epsloc<-match(paste0("eps",states),names(ctx$fit$solution))
    if(anyNA(c(loc,epsloc))) stop("Rate parameter names changed")
    expected_tau<-switch(m,trait_only=c(1,2,1,2,3,4,3,4),regime_only=c(1,1,2,2,3,3,4,4),1:8)
    if(any(ctx$ids[loc]!=expected_tau)||length(unique(ctx$ids[epsloc]))!=1)
      stop("Rate sharing/index layout changed")
    mp<-mapping(ctx,m=="additive_H2")
    p<-ctx$theta
    for(k in seq_len(3L)) {
      z<-mp$reduce(p)+sin(seq_along(mp$lower)+k)*.03
      q<-mp$expand(z)
      if(is.null(q)||any(!is.finite(q)))stop("Additive mapping failed")
      val<-ctx$fn(q)
      if(length(val)!=1||!is.finite(val)||abs(val)>1e30)stop("Likelihood test failed")
      fit<-make_fit(ctx,q,length(z),val)
      if(max(abs(full_theta(fit)-q))>1e-10)stop("Parameter mapping round-trip failed")
      if(m=="additive_H2")for(i in c(1L,5L))
        if(abs(exp(q[i+3])-exp(q[i+1])-exp(q[i+2])+exp(q[i]))>1e-9)stop("Additive constraint failed")
    }
    reports[[m]]<-data.frame(hisse_version=HISSE_VERSION,model=m,free_parameters=length(mp$lower),
      likelihood=val,status="runtime_interface_checks_passed")
    if(m=="joint_full_H2") {
      rec<-hisse::MarginReconMuHiSSE(phy=phy,data=dat,f=inp$f,pars=fit$solution,hidden.states=1,
        AIC=fit$AIC,get.tips.only=TRUE,verbose=FALSE,n.cores=1,dt.threads=1)
      rr<-hisse::GetModelAveRates(rec,type="tips")
      if(nrow(rr)!=24||!setequal(rr$taxon,phy$tip.label)||any(!is.finite(rr$net.div)))
        stop("Tip reconstruction interface check failed")
    }
  }
  csv(do.call(rbind,reports),file.path(OUT,"audit","adapter_compatibility.csv"))
  cat("ADAPTER INTERFACE CHECK PASSED: hisse",HISSE_VERSION,"\n")
  invisible(TRUE)
}


if(MODE=="check") {
 adapter_check();x<-prepare()
 cat("INPUT CHECK PASSED. No production models optimized.\n")
}
if(MODE=="run") {
 adapter_check();x<-prepare()
 jobs<-expand.grid(trait=selected,model=MODELS,stringsAsFactors=FALSE)
 nworkers<-min(WORKERS,nrow(jobs))
 if(.Platform$OS.type=="windows"&&nworkers>1) {
  warning("Windows uses serial execution; Linux supports 20 parallel model tasks")
  nworkers<-1L
 }
 task<-function(i) {
  t<-jobs$trait[i];m<-jobs$model[i];tag<-paste(t,m,sep="_")
  log<-file(file.path(OUT,"logs",paste0(tag,"_worker.log")),open="at")
  sink(log);sink(log,type="message")
  on.exit({sink(type="message");sink();close(log)},add=TRUE)
  tryCatch({
   cat("TASK_START",tag,format(Sys.time()),"\n")
   record<-fit_model(x[[t]],m)
   if(m=="joint_full_H2") rates(x[[t]],record)
   csv(data.frame(trait=t,model=m,fingerprint=x[[t]]$fingerprint),
    file.path(OUT,"logs",paste0(tag,"_completed.csv")))
   cat("TASK_FINISHED",tag,format(Sys.time()),"\n")
   list(trait=t,model=m,ok=TRUE,error="")
  },error=function(e) {message(conditionMessage(e));list(trait=t,model=m,ok=FALSE,error=conditionMessage(e))})
 }
 cat("Launching",nrow(jobs),"independent model tasks with",nworkers,
  "single-threaded workers; ONE optimization per model.\n")
 outcomes<-if(nworkers>1) parallel::mclapply(seq_len(nrow(jobs)),task,mc.cores=nworkers,
  mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(seq_len(nrow(jobs)),task)
 failed<-list()
 for(i in seq_along(outcomes)) {
  a<-outcomes[[i]]
  if(!is.list(a)||!isTRUE(a$ok)) failed[[length(failed)+1L]]<-data.frame(
   trait=jobs$trait[i],model=jobs$model[i],
   error=if(is.list(a)&&!is.null(a$error)) a$error else "Worker terminated without a result")
 }
 failures<-if(length(failed)) do.call(rbind,failed) else
  data.frame(trait=character(),model=character(),error=character())
 csv(failures,file.path(OUT,"logs","run_failures.csv"))
 summarize()
 if(nrow(failures)) stop("Some tasks failed; inspect logs/run_failures.csv")
 cat("PARALLEL MODEL TASKS COMPLETE; inspect STATUS.txt and comparison_status.\n")
}
if(MODE=="summarize") summarize()

