# Targeted repair of independent one-start fits. No change to data or models.
# Rscript refit_MuHiSSE_nested_once.R check|run|summarize
options(stringsAsFactors=FALSE,warn=1)
ROOT<-Sys.getenv("RUTACEAE_ROOT","path/")
SOURCE<-Sys.getenv("MUHISSE_REFIT_SOURCE",file.path(ROOT,"MuHiSSE","results_parallel20_once_state_sampling"))
OUT<-Sys.getenv("MUHISSE_REFIT_OUT",file.path(ROOT,"MuHiSSE","results_targeted_refit_once_state_sampling"))
if(normalizePath(SOURCE,mustWork=FALSE)==normalizePath(OUT,mustWork=FALSE)) stop("Source and output must differ")
TRAITS<-c("Leaves","Geo","Fruit","Thorn","Kop")
MODELS<-c("trait_only","regime_only","additive_H2","joint_full_H2")
MAXEVAL<-as.integer(Sys.getenv("MUHISSE_REFIT_MAXEVAL","100000"))
WORKERS<-as.integer(Sys.getenv("MUHISSE_REFIT_WORKERS","5"))
args<-commandArgs(TRUE);MODE<-if(length(args))args[1] else "check"
stopifnot(MODE %in% c("check","run","summarize"),MAXEVAL>0,WORKERS>=1)
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
 VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1")
for(p in c("hisse","ape","nloptr")) if(!requireNamespace(p,quietly=TRUE))stop("Missing R package: ",p)
HISSE_VERSION<-as.character(utils::packageVersion("hisse"))
if(!HISSE_VERSION %in% c("2.1.11","2.1.13"))stop("Revalidate hisse interface: ",HISSE_VERSION)
for(d in c("audit","fits","tables","plots","logs"))dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
csv<-function(x,path)write.csv(x,path,row.names=FALSE,na="")
atomic_save<-function(x,path){tmp<-paste0(path,".tmp");saveRDS(x,tmp);if(!file.rename(tmp,path))stop("Cannot save ",path)}
SAMPLE_N<-list(Leaves=c(303,357,34,58),Geo=c(290,350,52,38),Fruit=c(518,140,63,30),Thorn=c(597,69,65,27),Kop=c(400,222,66,22))
POP_KNOWN_N<-list(Leaves=c(958,997,47,86),Geo=c(762,1058,71,56),Fruit=c(1520,458,83,51),Thorn=c(1764,191,91,42),Kop=c(990,720,93,31))
load_record<-function(t,m,folder=OUT)readRDS(file.path(folder,"fits",paste0(t,"_",m,".rds")))
validate_source<-function(check_likelihood=TRUE){
 verfile<-file.path(SOURCE,"audit","adapter_compatibility.csv")
 if(!file.exists(verfile))stop("Missing source adapter/version audit")
 v<-read.csv(verfile)
 if(!identical(unique(as.character(v$hisse_version)),HISSE_VERSION))stop("Use the SAME hisse version as the source fits")
 inputs<-list();manifest<-list()
 for(t in TRAITS){
  p<-file.path(SOURCE,"audit",paste0(t,"_input.rds"))
  if(!file.exists(p))stop("Missing source input ",p)
  x<-readRDS(p)
  stopifnot(identical(x$trait,t),identical(x$phy$tip.label,as.character(x$data$Species)),
   all(x$data$regime %in% 0:1),all(x$data$trait %in% 0:1),length(x$f)==4L)
  ct<-tabulate(2*x$data$regime+x$data$trait+1,nbins=4)
  if(any(ct!=SAMPLE_N[[t]])||max(abs(x$f-SAMPLE_N[[t]]/POP_KNOWN_N[[t]]))>1e-12)
   stop("Source does not use the audited state-specific sampling: ",t)
  for(m in MODELS){
   p<-file.path(SOURCE,"fits",paste0(t,"_",m,".rds"))
   if(!file.exists(p))stop("Missing source fit ",p)
   z<-readRDS(p)
   if(!identical(z$fingerprint,x$fingerprint)||!identical(z$model,m))stop("Source fingerprint/model mismatch: ",p)
   if(check_likelihood){
    ctx<-context(x,m)
    if(length(z$theta)!=length(ctx$theta)||abs(ctx$fn(z$theta)+z$fit$loglik)>1e-5)
     stop("Source likelihood re-evaluation failed: ",t," / ",m)
   }
   manifest[[paste(t,m)]]<-data.frame(trait=t,model=m,path=p,md5=unname(tools::md5sum(p)),fingerprint=x$fingerprint)
  }
  inputs[[t]]<-x
 }
 csv(do.call(rbind,manifest),file.path(OUT,"audit","source_fit_manifest.csv"))
 inputs
}
stage_inputs<-function(inputs){
 for(t in TRAITS){
  atomic_save(inputs[[t]],file.path(OUT,"audit",paste0(t,"_input.rds")))
  for(m in MODELS){
   dest<-file.path(OUT,"fits",paste0(t,"_",m,".rds"))
   baseline<-load_record(t,m,SOURCE)
   if(file.exists(dest)){
    z<-readRDS(dest)
    if(!identical(z$fingerprint,inputs[[t]]$fingerprint)||
       abs(if(is.null(z$source_baseline_logLik))z$fit$loglik-baseline$fit$loglik else z$source_baseline_logLik-baseline$fit$loglik)>1e-8)
     stop("Output contains incompatible prior fits; choose a new output directory")
   }else atomic_save(baseline,dest)
  }
 }
 for(n in c("sampling_and_missingness.csv","four_state_sampling_counts.csv","reference_name_matches.csv","input_checksums.csv")){
  p<-file.path(SOURCE,"audit",n)
  if(file.exists(p))file.copy(p,file.path(OUT,"audit",n),overwrite=TRUE)
 }
 capture.output(sessionInfo(),file=file.path(OUT,"audit","refit_sessionInfo.txt"))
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


embed_fit<-function(ctx,fit){
 v<-fit$solution[match(names(ctx$fit$solution),names(fit$solution))]
 p<-vapply(seq_along(ctx$theta),function(k){
  x<-unname(v[ctx$ids==k])
  if(!length(x)||any(!is.finite(x))||any(x<=0)||max(abs(log(x)-log(x[1])))>1e-7)stop("Invalid nested parameter mapping")
  log(x[1])
 },numeric(1))
 if(any(p<ctx$lower-1e-8|p>ctx$upper+1e-8))stop("Mapped start outside bounds")
 p
}
repair_once<-function(input,model,seed_model){
 t<-input$trait;tag<-paste(t,model,sep="_")
 done<-file.path(OUT,"logs",paste0(tag,"_refit_done.rds"))
 if(file.exists(done)){
  d<-readRDS(done)
  if(!identical(d$fingerprint,input$fingerprint)||!identical(d$maxeval,MAXEVAL))stop("Refit cache/settings mismatch")
  cat("REFIT_ALREADY_DONE",tag,"; not repeated\n");return(load_record(t,model))
 }
 # An interrupted/failed attempted optimization is never silently repeated.
 started<-file.path(OUT,"logs",paste0(tag,"_refit_started.rds"))
 if(file.exists(started))stop("Previous refit attempt incomplete; inspect logs before any new attempt: ",tag)
 old<-load_record(t,model);seed<-load_record(t,seed_model)
 ctx<-context(input,model);mp<-mapping(ctx,model=="additive_H2")
 p0<-embed_fit(ctx,seed$fit);z0<-mp$reduce(p0);p0<-mp$expand(z0)
 if(is.null(p0))stop("Mapped additive start invalid")
 start_obj<-ctx$fn(p0);old_obj<-ctx$fn(old$theta)
 if(abs(start_obj+seed$fit$loglik)>1e-5||abs(old_obj+old$fit$loglik)>1e-5)stop("Likelihood mapping identity failed")
 fn<-function(z){p<-mp$expand(z);if(is.null(p))return(1e50)
  v<-tryCatch(ctx$fn(p),error=function(e)1e50)
  if(length(v)!=1||!is.finite(v))1e50 else v}
 atomic_save(list(fingerprint=input$fingerprint,maxeval=MAXEVAL,seed_model=seed_model),started)
 cat("REFIT_ONCE",tag,"seed",seed_model,"initial logLik",-start_obj,"\n");flush.console()
 ans<-tryCatch(nloptr::nloptr(x0=z0,eval_f=fn,lb=mp$lower,ub=mp$upper,
  opts=list(algorithm="NLOPT_LN_SBPLX",maxeval=MAXEVAL,ftol_rel=1e-10,xtol_rel=1e-7)),error=function(e)e)
 ok<-!inherits(ans,"error")&&is.finite(ans$objective)&&ans$objective<1e40&&ans$status>0
 # Three evaluated candidates; only ONE new optimization.
 objs<-c(previous_best=old_obj,mapped_nested_start=start_obj,
  refit_optimizer=if(ok)ans$objective else Inf)
 selected<-names(which.min(objs));obj<-min(objs)
 if(selected=="previous_best")record<-old else{
  p<-if(selected=="mapped_nested_start")p0 else mp$expand(ans$solution)
  obj<-ctx$fn(p)
  record<-list(fingerprint=input$fingerprint,model=model,
   fit=make_fit(ctx,p,length(z0),obj),theta=p,
   optimizer_status=if(ok)ans$status else NA_integer_,
   optimizer_limit=if(ok)ans$status %in% c(5L,6L) else TRUE,
   near_bounds=min(p-ctx$lower,ctx$upper-p)<.02,
   solution_source=selected,runs=old$runs)
 }
 baseline<-load_record(t,model,SOURCE)$fit$loglik
 record$source_baseline_logLik<-baseline
 record$refit_info<-list(seed_model=seed_model,selected=selected,optimizer_ok=ok,maxeval=MAXEVAL)
 atomic_save(record,file.path(OUT,"fits",paste0(tag,".rds")))
 tab<-data.frame(trait=t,model=model,seed_model=seed_model,old_logLik=-old_obj,
  mapped_start_logLik=-start_obj,optimizer_logLik=if(ok)-ans$objective else NA_real_,
  retained_logLik=record$fit$loglik,selected=selected,
  optimizer_status=if(inherits(ans,"error"))NA_integer_ else ans$status,
  optimizer_ok=ok,message=if(inherits(ans,"error"))conditionMessage(ans) else ans$message)
 csv(tab,file.path(OUT,"logs",paste0(tag,"_refit.csv")))
 atomic_save(list(fingerprint=input$fingerprint,maxeval=MAXEVAL,summary=tab),done)
 if(!ok)stop("Refit optimizer failed; best evaluated candidate saved; inspect ",tag,"_refit.csv")
 record
}
run_repair<-function(input){
 t<-input$trait
 if(t %in% c("Leaves","Geo","Thorn"))repair_once(input,"joint_full_H2","additive_H2")
 if(t=="Kop"){
  a<-load_record(t,"trait_only");b<-load_record(t,"regime_only")
  seed<-if(a$fit$loglik>=b$fit$loglik)"trait_only" else "regime_only"
  add<-repair_once(input,"additive_H2",seed)
  full<-load_record(t,"joint_full_H2")
  if(full$fit$loglik<add$fit$loglik-1e-5)repair_once(input,"joint_full_H2","additive_H2")
 }
 # Regenerate conditional full-model rates for all traits, including unchanged Fruit.
 rates(input,load_record(t,"joint_full_H2"))
 for(m in MODELS)csv(data.frame(trait=t,model=m,fingerprint=input$fingerprint),
  file.path(OUT,"logs",paste0(t,"_",m,"_completed.csv")))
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
  "review_optimizer_limit" else if(any(cmp$solution_source %in% c("initial_point_retained","mapped_nested_start")))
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
  any_initial_point_retained=any(cmp$solution_source %in% c("initial_point_retained","mapped_nested_start")),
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
  "20-model set reused and selectively repaired; each target has ONE additional optimization.",
  "Nested fitted parameters are mapped into targeted starts; Kop full waits for Kop additive if needed.",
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


extra_summary<-function(){
 files<-list.files(file.path(OUT,"logs"),pattern="_refit.csv$",full.names=TRUE)
 if(length(files))csv(do.call(rbind,lapply(files,read.csv)),file.path(OUT,"MuHiSSE_refit_candidates.csv"))
 rows<-list()
 for(t in TRAITS)for(m in MODELS){
  path<-file.path(OUT,"fits",paste0(t,"_",m,".rds"));if(!file.exists(path))next
  z<-readRDS(path);p<-z$theta;f<-z$fit
  if(length(p)!=length(f$lower.bounds))stop("Unexpected parameter layout")
  labels<-vapply(seq_along(p),function(k)paste(names(f$solution)[f$index.par==k],collapse=";"),character(1))
  rows[[paste(t,m)]]<-data.frame(trait=t,model=m,free_index=seq_along(p),parameters=labels,
   value=exp(p),lower=exp(f$lower.bounds),upper=exp(f$upper.bounds),
   log_distance_to_bound=pmin(p-f$lower.bounds,f$upper.bounds-p),
   near_lower=p-f$lower.bounds<.02,near_upper=f$upper.bounds-p<.02)
 }
 if(length(rows)){
  tab<-do.call(rbind,rows)
  csv(tab,file.path(OUT,"MuHiSSE_parameter_bounds.csv"))
  csv(tab[tab$near_lower|tab$near_upper,],file.path(OUT,"MuHiSSE_near_boundary_parameters.csv"))
 }
 writeLines(c(paste("Source:",SOURCE),paste("Refit output:",OUT),
  "Targets: Leaves/Geo/Thorn full; Kop additive; Kop full only if needed.",
  "One additional optimization per target, with mapped nested parameters; no random multi-start.",
  "Unchanged models reused; all final conditional full-model rates regenerated.",
  "Fingerprint identifies original data/model inputs; source manifest and refit logs record repair provenance.",
  "Inspect nesting_check_pass, optimizer_limit and explicit boundary parameter tables.",
  "A mapped start retained without further improvement is not evidence of optimizer convergence."),file.path(OUT,"REFIT_README.txt"))
}
if(MODE=="check"){
 adapter_check();inputs<-validate_source(TRUE)
 cat("REFIT CHECK PASSED. Source fits validated; no new production optimizations.\n")
}
if(MODE=="run"){
 adapter_check();inputs<-validate_source(TRUE);stage_inputs(inputs)
 cores<-min(WORKERS,length(TRAITS))
 if(.Platform$OS.type=="windows")cores<-1L
 task<-function(t){
  log<-file(file.path(OUT,"logs",paste0(t,"_refit_worker.log")),open="at")
  sink(log);sink(log,type="message")
  on.exit({sink(type="message");sink();close(log)},add=TRUE)
  tryCatch({run_repair(inputs[[t]]);list(trait=t,ok=TRUE,error="")},
   error=function(e){message(conditionMessage(e));list(trait=t,ok=FALSE,error=conditionMessage(e))})
 }
 cat("Targeted refit: up to",cores,"trait workers; four mandatory and at most one conditional optimization.\n")
 result<-if(cores>1)parallel::mclapply(TRAITS,task,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(TRAITS,task)
 failures<-list()
 for(i in seq_along(result)){
  z<-result[[i]]
  if(!is.list(z)||!isTRUE(z$ok))failures[[length(failures)+1L]]<-data.frame(trait=TRAITS[i],
   error=if(is.list(z)&&!is.null(z$error))z$error else "Worker terminated")
 }
 csv(if(length(failures))do.call(rbind,failures) else data.frame(trait=character(),error=character()),
  file.path(OUT,"logs","run_failures.csv"))
 summarize();extra_summary()
 if(length(failures))stop("Some repairs/rate outputs failed; inspect logs/run_failures.csv")
 cat("TARGETED REFIT COMPLETE. Inspect updated nesting and boundary diagnostics.\n")
}
if(MODE=="summarize"){summarize();extra_summary()}

