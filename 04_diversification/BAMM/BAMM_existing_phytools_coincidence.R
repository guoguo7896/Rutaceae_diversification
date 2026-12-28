#!/usr/bin/env Rscript
# Standalone analysis of saved phytools simmaps and BAMM posterior events.
# Generated support functions are included below; no make.simmap is called.
args <- commandArgs(TRUE)
opt <- function(k,d) {x<-args[startsWith(args,paste0('--',k,'='))];if(length(x)>1)stop('Duplicate option: ',k);if(length(x))substring(x,nchar(k)+4) else d}
root <- if(length(args)&&!startsWith(args[1],'--')) args[1] else '.'
mode <- 'existing_phytools_coincidence'
burn<-as.numeric(opt('burnin','0.25'));B<-as.integer(opt('draws','500'))
P<-as.integer(opt('perm','1000'));window<-as.numeric(opt('window','2'));seed<-as.integer(opt('seed','42'))
stopifnot(is.finite(burn),burn>=0,burn<1,B>=2,P>=1,is.finite(window),window>0,!is.na(seed))
root<-normalizePath(root,winslash='/',mustWork=TRUE)
need<-function(p)if(!requireNamespace(p,quietly=TRUE))stop('Install package: ',p)
need('ape');need('coda');set.seed(seed)
out<-file.path(root,opt('out','results_existing_phytools_sixtraits_root'));dir.create(out,recursive=TRUE,showWarnings=FALSE)
wc<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE,na='')
writeLines(capture.output(sessionInfo()),file.path(out,paste0('session_',mode,'.txt')))
wc(data.frame(mode,root,burn,draws=B,permutations=P,window_Ma=window,seed),'settings_last_run.csv')
tree_path<-opt('tree',file.path(root,'BAMM/modified_tree_with_map.tre'));if(!file.exists(tree_path))tree_path<-file.path(root,'data/modified_tree_with_map.tre');phy<-ape::read.tree(tree_path)
stopifnot(ape::is.ultrametric(phy),ape::is.binary(phy),!anyDuplicated(phy$tip.label))
H<-max(ape::branching.times(phy));na<-numeric(ape::Ntip(phy)+phy$Nnode)
bt<-ape::branching.times(phy);na[as.integer(names(bt))]<-bt
pa<-na[phy$edge[,1]];ch<-na[phy$edge[,2]];rn<-setdiff(phy$edge[,1],phy$edge[,2])[1]
keys<-c('Leaves','Fruit','Thorn','Life_form')
find_run<-function(prior){
 candidates<-c(file.path(root,paste0('BAMM',prior,'_data')),file.path(root,'prior_runs',paste0('prior_',prior)))
 found<-candidates[dir.exists(candidates)]
 if(length(found)!=1)stop('Need exactly one run directory for prior ',prior,': ',paste(candidates,collapse=', '))
 found
}
find_file<-function(d,kind){
 z<-list.files(d,full.names=TRUE);pattern<-if(kind=='mcmc')'mcmc.*\\.(txt|csv)$' else 'event.*data.*\\.(txt|csv)$'
 z<-z[grepl(pattern,basename(z),ignore.case=TRUE)&!grepl('prior',basename(z),ignore.case=TRUE)]
 if(length(z)!=1)stop('Ambiguous/missing ',kind,' file in ',d,': ',paste(z,collapse=', '));z
}
load_run<-function(prior,events=TRUE){
 d<-find_run(prior);m<-read.csv(find_file(d,'mcmc'));stopifnot(all(c('generation','logLik','N_shifts','logPrior','eventRate')%in%names(m)))
 if(any(!is.finite(as.matrix(m)))||any(diff(m$generation)<=0)||length(unique(diff(m$generation)))!=1)stop('Invalid MCMC samples: ',d)
 post<-m[seq.int(floor(nrow(m)*burn)+1,nrow(m)),];if(nrow(post)<20)stop('Too few retained samples')
 ev<-NULL
 if(events){
 ev<-read.csv(find_file(d,'events'));ev<-ev[ev$generation%in%post$generation,]
 pairs<-unique(ev[,c('leftchild','rightchild')]);tag<-function(x)paste(x$leftchild,x$rightchild,sep='|')
 nodes<-vapply(seq_len(nrow(pairs)),function(i){
 tips<-unique(na.omit(as.character(unlist(pairs[i,],use.names=FALSE))));tips<-tips[nzchar(tips)]
 if(!length(tips)||!all(tips%in%phy$tip.label))stop('Unmatched event tip anchors')
 as.integer(if(length(tips)==1)match(tips,phy$tip.label) else ape::getMRCA(phy,tips))},integer(1))
 ev$node<-nodes[match(tag(ev),tag(pairs))];ev$age<-H-ev$abstime
 ev<-ev[ev$node!=rn,];ev$edge<-match(ev$node,phy$edge[,2])
 if(anyNA(ev$edge)||any(!is.finite(ev$age))||any(ev$age<ch[ev$edge]-1e-3|ev$age>pa[ev$edge]+1e-3))stop('Event branch/time mismatch')
 # BAMM text output rounds event times; clamp only sub-0.001 Ma boundary errors.
ev$age<-pmax(ch[ev$edge],pmin(pa[ev$edge],ev$age))
 counts<-tabulate(match(ev$generation,post$generation),nbins=nrow(post))
 if(any(counts!=post$N_shifts))stop('Event/MCMC counts disagree; check files/tree and generation sampling')
 }
 list(prior=prior,dir=d,m=post,events=ev)
}
ess_table<-function(r){do.call(rbind,lapply(c('logLik','N_shifts','logPrior','eventRate'),function(k){
 x<-r$m[[k]];e<-if(length(unique(x))<2)NA_real_ else as.numeric(coda::effectiveSize(x))
 data.frame(prior=r$prior,parameter=k,ESS=e,status=if(!is.finite(e))'CONSTANT_OR_FAILED' else if(e>=200)'PASS' else 'LOW',retained=length(x))}))}
published<-function(){
 pub_path<-opt('shifts',file.path(root,'data/shifts.csv'));if(!file.exists(pub_path))pub_path<-file.path(root,'results_v2/published_shift_branches.csv');z<-read.csv(pub_path)
 z$edge<-vapply(seq_len(nrow(z)),function(i){e<-which(abs(pa-z$parent_age[i])<=.025&abs(ch-z$child_age[i])<=.025);if(length(e)!=1)stop('Published branch match ambiguous');as.integer(e)},integer(1))
 stopifnot(nrow(z)==9,!anyDuplicated(z$edge),all(z$shift_age>=ch[z$edge]),all(z$shift_age<=pa[z$edge]))
 z
}
# Saved mapping files: provenance/model must be checked against original phytools script.
fruit_model<-toupper(opt('fruit-model','ER')); geo_model<-toupper(opt('geo-model','')); kop_model<-toupper(opt('kop-model',''))
if(any(startsWith(args,'--tropical-model=')))stop('Use separate --geo-model and --kop-model options instead of --tropical-model')
stopifnot(fruit_model%in%c('ER','ARD'))
keys<-strsplit(opt('traits','Leaves,Fruit,Thorn,Life_form,Geo,Kop'),',',fixed=TRUE)[[1]]
files <- c(
  Leaves = "leaves_simmap.rds",

  Fruit = if (fruit_model == "ER") {
    "fruits_simmap.rds"
  } else {
    "fruits_ARD_simmap.rds"
  },

  Thorn = "thorn_simmap.rds",

  Life_form = "life_form_simmap.rds",

  Geo = if (geo_model == "ER") {
    "Geo_ER_simmap.rds"
  } else {
    "Geo_simmap.rds"
  },

  Kop = if (kop_model == "ARD") {
    "Kop_simmap.rds"
  } else {
    "Kop_ER_simmap.rds"
  }
)
if(anyDuplicated(keys)||!all(keys%in%names(files)))stop('Invalid --traits')
if('Geo'%in%keys && !geo_model%in%c('ER','ARD'))stop('Explicitly specify --geo-model=ER or --geo-model=ARD')
if('Kop'%in%keys && !kop_model%in%c('ER','ARD'))stop('Explicitly specify --kop-model=ER or --kop-model=ARD')
mapdir<-opt('maps-dir',file.path(root,'phytools'))
tol<-as.numeric(opt('tree-tolerance','0.00001'));stopifnot(is.finite(tol),tol>0)
norm<-function(x)gsub('-','',sub('^(Aurantioideae|Zanthoxyloideae|Rutoideae|Amyridoideae|Cneoroideae|Haplophylloideae)_','',x))
labels<-norm(phy$tip.label);if(anyDuplicated(labels))stop('Nonunique normalized BAMM labels')
# Every retained map must be a dated subtree of the BAMM tree. Pairwise
# distances validate topology/time independently of internal node numbering.
validate_map<-function(m,k){
 if(!inherits(m,'simmap')||is.null(m$maps)||!ape::is.ultrametric(m))stop('Not a dated simmap: ',k)
 lab<-norm(m$tip.label)
 if(anyDuplicated(lab)||!all(lab%in%labels))stop('Unmatched/nonunique map species: ',k)
 if(length(m$maps)!=nrow(m$edge)||any(m$edge.length<0)||any(!is.finite(m$edge.length)))stop('Invalid map edges: ',k)
 for(e in seq_along(m$maps)){v<-m$maps[[e]];if(!length(v)||is.null(names(v))||any(!is.finite(v))||any(v<0)||abs(sum(v)-m$edge.length[e])>tol)stop('Invalid mapped segments: ',k)}
 full<-phy;full$tip.label<-labels;mm<-m;mm$tip.label<-lab
 sub<-if(length(lab)==length(labels))full else ape::drop.tip(full,setdiff(labels,lab))
 a<-ape::cophenetic.phylo(sub)[lab,lab];b<-ape::cophenetic.phylo(mm)[lab,lab]
 if(max(abs(a-b))>tol)stop('Map is not the same dated subtree as BAMM: ',k)
 invisible(TRUE)
}
# A full-tree edge is observable when it has a retained descendant species,
# and event age is no older than the root of that trait's mapped tree.
observed_edges<-function(lab){
 ans<-rep(FALSE,nrow(phy$edge))
 for(t in match(lab,labels)){n<-t;repeat{e<-match(n,phy$edge[,2]);if(is.na(e))break;ans[e]<-TRUE;n<-phy$edge[e,1]}}
 ans
}
# Project transitions along the full-tree ancestry of one descendant tip.
# Collapsed edges in a pruned mapping tree are split by absolute event age.
transitions<-function(m,k){
 dep<-ape::node.depth.edgelength(m);mh<-max(dep[seq_len(ape::Ntip(m))]);ans<-list()
 child<-split(m$edge[,2],m$edge[,1])
 first_tip<-function(n){while(n>ape::Ntip(m))n<-child[[as.character(n)]][1];n}
 for(e in seq_along(m$maps)){
  v<-m$maps[[e]];if(length(v)<2)next
  ix<-which(names(v)[-1]!=names(v)[-length(v)])
  ages<-mh-dep[m$edge[e,1]]-cumsum(v)[ix]
  tip<-match(norm(m$tip.label[first_tip(m$edge[e,2])]),labels)
  path<-integer();n<-tip;repeat{j<-match(n,phy$edge[,2]);if(is.na(j))break;path<-c(path,j);n<-phy$edge[j,1]}
  for(age in ages){cand<-path[age>=ch[path]-tol & age<=pa[path]+tol]
   if(!length(cand))stop('Cannot project transition onto BAMM tree: ',k)
   # At a node boundary, assign to the descendant-side edge deterministically.
   j<-cand[1];ans[[length(ans)+1]]<-data.frame(edge=j,age=pmax(ch[j],pmin(pa[j],age)),trait=k)
  }
 }
 if(length(ans))do.call(rbind,ans) else data.frame(edge=integer(),age=numeric(),trait=character())
}
all_trans<-list();coverage<-list();audit<-list();selection<-list()
for(k in keys){
 path<-file.path(mapdir,files[[k]]);if(!file.exists(path))stop('Missing map file: ',path)
 obj<-readRDS(path)
 if(inherits(obj,'simmap'))obj<-list(obj)
 if(!is.list(obj)||length(obj)<B||!all(vapply(obj,inherits,logical(1),'simmap')))stop('Need at least ',B,' complete simmaps in ',path)
 ids<-sample.int(length(obj),B,replace=FALSE);selection[[k]]<-data.frame(trait=k,draw=seq_len(B),source_map=ids)
 ref<-obj[[ids[1]]];validate_map(ref,k);lab<-norm(ref$tip.label)
 dep<-ape::node.depth.edgelength(ref);mh<-max(dep[seq_len(ape::Ntip(ref))])
 coverage[[k]]<-list(edges=observed_edges(lab),height=mh)
 all_trans[[k]]<-vector('list',B)
 for(s in seq_len(B)){
  m<-obj[[ids[s]]]
  # All maps in one file must have the same dated tree, including ordering.
  if(!identical(m$edge,ref$edge)||!identical(m$tip.label,ref$tip.label)||!isTRUE(all.equal(m$edge.length,ref$edge.length,tolerance=0)))stop('Trees vary within mapping file: ',k)
  if(length(m$maps)!=nrow(m$edge)||any(vapply(seq_along(m$maps),function(e){v<-m$maps[[e]];is.null(names(v))||any(!is.finite(v))||any(v<0)||abs(sum(v)-m$edge.length[e])>tol},logical(1))))stop('Invalid mapped segments: ',k)
  all_trans[[k]][[s]]<-transitions(m,k)
 }
 audit[[k]]<-data.frame(trait=k,file=normalizePath(path,winslash='/'),md5=unname(tools::md5sum(path)),available_maps=length(obj),selected_maps=B,mapped_tips=length(lab),mapped_crown_age=mh,model=if(k=='Fruit')fruit_model else if(k=='Geo')geo_model else if(k=='Kop')kop_model else 'verify_original_phytools_script')
 rm(obj);gc()
 cat('Imported',k,'maps:',B,'tips:',length(lab),'\n')
}
wc(do.call(rbind,audit),'mapping_input_audit.csv');wc(do.call(rbind,selection),'selected_map_indices.csv')
# Use identical observable branch support for observed events and null events.
eligible<-Reduce('&',lapply(coverage,`[[`,'edges'));maxage<-min(vapply(coverage,`[[`,numeric(1),'height'))
covered<-function(edge,age)eligible[edge]&age<=maxage+tol
wc(data.frame(edge=seq_along(eligible),child_node=phy$edge[,2],observable_in_all_traits=eligible,max_observable_age=maxage),'branch_coverage.csv')
if(!any(eligible))stop('No common observable branches')
metric<-function(z,tt){
 c(branch_count=sum(z$edge%in%tt$edge),temporal_count=sum(vapply(seq_len(nrow(z)),function(i)any(tt$edge==z$edge[i]&abs(tt$age-z$age[i])<=window),logical(1))))
}
pub<-published();wc(pub,'reference_shift_branches.csv')
wc(data.frame(shift_id=pub$shift_id,edge=pub$edge,age=pub$shift_age,included=covered(pub$edge,pub$shift_age)),'reference_shift_coverage.csv')
writeLines(c(paste('Arguments:',paste(args,collapse=' ')),paste('Traits:',paste(keys,collapse=',')),paste('Fruit mapping:',fruit_model),paste('Geo mapping:',geo_model),paste('Kop mapping:',kop_model)),file.path(out,'command_and_traits.txt'))
if(tolower(opt('check-only','false'))=='true'){
 cat('Input checks passed. Inspect mapping_input_audit.csv and reference_shift_coverage.csv.\n')
 quit(save='no',status=0)
}
cores<-as.integer(opt('cores','1'))
if(length(cores)!=1||is.na(cores)||cores<1)stop('--cores must be a positive integer')
if(cores>1 && .Platform$OS.type!='unix')stop('Parallel fork workers require Linux/macOS; use --cores=1 on Windows')
cores<-min(cores,B)
batch_size<-as.integer(opt('batch-size',as.character(max(25L,cores*4L))))
if(is.na(batch_size)||batch_size<1)stop('Invalid --batch-size')
wc(data.frame(cores,batch_size,seed,draws=B,permutations=P,rng='fixed seed per prior/draw; invariant to worker count'),'parallel_settings.csv')
cat('Workers:',cores,'; batch size:',batch_size,'\n')
tests<-intervals<-excluded<-branch_traits<-list()
for(pr in c(1,10,50)){
 r<-load_run(pr);if(any(ess_table(r)$status!='PASS'))stop('ESS gate failed for prior ',pr)
 for(i in seq_len(nrow(pub))){z<-r$events[r$events$edge==pub$edge[i],];q<-if(nrow(z))quantile(z$age,c(.025,.5,.975),names=FALSE) else rep(NA_real_,3)
 intervals[[length(intervals)+1]]<-data.frame(prior=pr,shift_id=pub$shift_id[i],branch_probability=length(unique(z$generation))/nrow(r$m),conditional_age_q025=q[1],conditional_age_median=q[2],conditional_age_q975=q[3])}
 gens<-sample(r$m$generation,B,replace=B>nrow(r$m))
 task_seeds<-sample.int(.Machine$integer.max,B,replace=FALSE)
 # Partition the posterior once in the parent; workers inherit read-only data.
 events_by_generation<-split(r$events,r$events$generation)
 run_draw<-function(s){
  set.seed(task_seeds[s])
  local_tests<-local_excluded<-list()
  tt<-do.call(rbind,lapply(keys,function(k)all_trans[[k]][[s]]));tt<-tt[covered(tt$edge,tt$age),,drop=FALSE]
  ev<-events_by_generation[[as.character(gens[s])]]
  if(is.null(ev))ev<-r$events[FALSE,,drop=FALSE]
  for(scope in c('reference9_fixed','reference_branches_posterior','all_posterior')){
   z<-if(scope=='reference9_fixed')data.frame(edge=pub$edge,age=pub$shift_age) else if(scope=='reference_branches_posterior')ev[ev$edge%in%pub$edge,,drop=FALSE] else ev
   total<-nrow(z);z<-z[covered(z$edge,z$age),,drop=FALSE]
   local_excluded[[length(local_excluded)+1]]<-data.frame(prior=pr,draw=s,scope=scope,total_events=total,included_events=nrow(z),excluded_events=total-nrow(z))
   obs<-metric(z,tt)
   null<-replicate(P,{
    chosen<-vapply(z$age,function(age){cand<-which(eligible&pa>=age&ch<=age);if(!length(cand))stop('No observable contemporaneous branch');cand[sample.int(length(cand),1)]},integer(1))
    metric(data.frame(edge=chosen,age=z$age),tt)
   })
   if(is.null(dim(null)))null<-matrix(null,nrow=2)
   local_tests[[length(local_tests)+1]]<-data.frame(prior=pr,scope=scope,draw=s,generation=gens[s],n_events=nrow(z),statistic=names(obs),observed=as.numeric(obs),null_mean=rowMeans(null),p_conditional=(1+rowSums(null>=obs))/(P+1))
  }
  # S6 correspondence: retain trait identity, rather than pooling all traits.
  # Trait-specific coverage is used here; the pooled null test above uses the
  # common coverage of all traits. Unobservable cases are NA, never absence.
  local_traits<-list()
  for(i in seq_len(nrow(pub)))for(k in keys){
   ct<-coverage[[k]];tr<-all_trans[[k]][[s]]
   tr<-tr[tr$edge==pub$edge[i],,drop=FALSE]
   for(event_set in c('reference_fixed_age','posterior_branch_events')){
    ages<-if(event_set=='reference_fixed_age')pub$shift_age[i] else ev$age[ev$edge==pub$edge[i]]
    branch_observable<-ct$edges[pub$edge[i]] && pa[pub$edge[i]]<=ct$height+tol
    # Require the entire branch to be observable for comparable probabilities.
    present<-length(ages)>0
    temporal<-present && nrow(tr)>0 && any(vapply(ages,function(a)any(abs(tr$age-a)<=window),logical(1)))
    local_traits[[length(local_traits)+1]]<-data.frame(prior=pr,draw=s,generation=gens[s],shift_id=pub$shift_id[i],edge=pub$edge[i],trait=k,event_set=event_set,observable=branch_observable,shift_present=present,n_shift_events=length(ages),n_trait_transitions=if(branch_observable)nrow(tr) else NA_integer_,same_branch=if(branch_observable)present&&nrow(tr)>0 else NA,within_window=if(branch_observable)temporal else NA)
   }
  }
  list(tests=do.call(rbind,local_tests),excluded=do.call(rbind,local_excluded),branch_traits=do.call(rbind,local_traits))
 }
 # Serial and parallel execution use the same per-draw seeds. Only the parent
 # writes output, preventing concurrent writes and preserving draw order.
 batches<-split(seq_len(B),ceiling(seq_len(B)/batch_size))
 for(ids in batches){
  ans<-if(cores==1)lapply(ids,run_draw) else parallel::mclapply(ids,run_draw,mc.cores=cores,mc.set.seed=FALSE,mc.preschedule=TRUE)
  bad<-vapply(ans,function(x)inherits(x,'try-error')||!is.list(x)||is.null(x$tests),logical(1))
  if(any(bad))stop('Worker failure at prior ',pr,', draw(s) ',paste(ids[bad],collapse=','),': ',paste(vapply(ans[bad],function(x)paste(as.character(x),collapse=' '),character(1)),collapse='; '))
  for(x in ans){tests[[length(tests)+1]]<-x$tests;excluded[[length(excluded)+1]]<-x$excluded;branch_traits[[length(branch_traits)+1]]<-x$branch_traits}
  wc(do.call(rbind,tests),'coincidence_draw_tests_checkpoint.csv')
  cat('Prior',pr,'completed',max(ids),'/',B,'draws\n');flush.console()
 }
 rm(events_by_generation);gc()
}
t<-do.call(rbind,tests);wc(t,'coincidence_draw_tests.csv');wc(do.call(rbind,excluded),'event_coverage_by_draw.csv');wc(do.call(rbind,intervals),'reference_branch_event_age_intervals.csv')
bd<-do.call(rbind,branch_traits);wc(bd,'shift_by_trait_draws.csv')
avg<-function(v)if(length(v)&&any(!is.na(v)))mean(v,na.rm=TRUE) else NA_real_
bs<-do.call(rbind,lapply(split(bd,interaction(bd$prior,bd$shift_id,bd$trait,bd$event_set,drop=TRUE)),function(z){
 ok<-z$observable;cond<-ok&z$shift_present
 data.frame(prior=z$prior[1],shift_id=z$shift_id[1],trait=z$trait[1],event_set=z$event_set[1],draws=nrow(z),observable_draws=sum(ok),shift_present_draws=sum(cond),shift_presence_probability=avg(z$shift_present[ok]),same_branch_probability=avg(z$same_branch[ok]),within_window_probability=avg(z$within_window[ok]),same_branch_given_shift_presence=avg(z$same_branch[cond]),within_window_given_shift_presence=avg(z$within_window[cond]),mean_trait_transitions=avg(z$n_trait_transitions[ok]))
}));wc(bs,'shift_by_trait_summary.csv')
bc<-do.call(rbind,lapply(split(bd,interaction(bd$prior,bd$shift_id,bd$event_set,bd$draw,drop=TRUE)),function(z){
 data.frame(prior=z$prior[1],shift_id=z$shift_id[1],event_set=z$event_set[1],draw=z$draw[1],fully_observable=all(z$observable),n_traits_same_branch=if(all(z$observable))sum(z$same_branch) else NA_integer_,n_traits_within_window=if(all(z$observable))sum(z$within_window) else NA_integer_)
}));wc(bc,'shift_trait_number_by_draw.csv')
writeLines(c('shift_by_trait_summary.csv retains one row per prior, reference branch, trait and event-set definition.',
 'reference_fixed_age uses S6 ages; posterior_branch_events uses paired BAMM posterior events, including absences and multiple events.',
 'same_branch_probability and within_window_probability include posterior shift absences as zero; given_shift_presence columns condition on shift presence.',
 'Unobservable branches are NA, not zero. Inspect observable_draws.',
 'Per-trait tables use each trait mapped tree coverage; the pooled randomization test uses common coverage.',
 'These per-branch probabilities are correspondence summaries, not enrichment P values.',
 'Endpoint-state differences in S6 and transitions in stochastic histories are distinct summaries; matching tree/model does not require identical point reconstructions.'),file.path(out,'SHIFT_BY_TRAIT_NOTES.txt'))
groups<-split(t,interaction(t$prior,t$scope,t$statistic,drop=TRUE))
report<-do.call(rbind,lapply(groups,function(x)data.frame(prior=x$prior[1],scope=x$scope[1],statistic=x$statistic[1],traits=paste(keys,collapse=';'),window_Ma=window,draws=nrow(x),observed_mean=mean(x$observed),null_mean=mean(x$null_mean),mean_conditional_upper_tail_probability=mean(x$p_conditional),conditional_p_q025=unname(quantile(x$p_conditional,.025)),conditional_p_q975=unname(quantile(x$p_conditional,.975)))))
wc(report,'shift_trait_coincidence_report.csv')
writeLines(c('Existing simmaps reused without refitting or regenerating maps.','Trait set is pooled: an event counts once if any included trait coincides.','Null and observed events are restricted to branches observable in every included mapped tree and to ages no older than their youngest crown.','Inspect reference_shift_coverage.csv and event_coverage_by_draw.csv before comparing with the old full-tree ER analysis.','Trees must be dated subtrees of the BAMM tree; mismatches stop execution.','Model labels for leaves, thorn and life form require confirmation from the original run_phytools.R; RDS filenames alone do not establish provenance.','Mean conditional tail probabilities are not calibrated single frequentist P values.'),file.path(out,'METHOD_NOTES.txt'))
print(report);cat('Finished. Outputs:',out,'\n')
