#!/usr/bin/env Rscript
# Exploratory posterior-informed GLOBAL RATE PROJECTION, NOT full BAMM PPC.
# Rscript scripts/BAMM_PPC.R . --prior=1 --draws=100
# The denominator 2207 defines Bernoulli sampling f=764/2207, NOT fixed simulated richness.
# Simulations condition on survival of both crown descendants at observed crown age.
# No lineage-specific BAMM shifts or genus-specific sampling are reproduced.
argv<-commandArgs(TRUE)
opt<-function(k,d){x<-argv[startsWith(argv,paste0('--',k,'='))];if(length(x)>1)stop('Duplicate option');if(length(x))substring(x,nchar(k)+4) else d}
root<-if(length(argv)&&!startsWith(argv[1],'--'))argv[1] else '.'
prior<-as.integer(opt('prior','1'));B<-as.integer(opt('draws','100'));seed<-as.integer(opt('seed','42'))
slices<-as.integer(opt('slices','400'));maxtries<-as.integer(opt('max-attempts','500'))
cap<-as.integer(opt('max-lineages','20000'));eventcap<-as.integer(opt('max-events','500000'))
stopifnot(prior%in%c(1,10,50),B>=2,slices>=10,maxtries>0,cap>=10,eventcap>=100)
for(p in c('ape'))if(!requireNamespace(p,quietly=TRUE))stop('Install package: ',p)
set.seed(seed);TOTAL<-2207L;OBSERVED<-764L;rho<-OBSERVED/TOTAL
out<-file.path(root,paste0('PPC_global2207_prior_',prior));dir.create(out,recursive=TRUE,showWarnings=FALSE)
writeLines(c('EXPLORATORY_GLOBAL_RATE_PROJECTION_NOT_FULL_BAMM_PPC',
 'Time-dependent global mean lambda/mu extracted from joint BAMM posterior samples.',
 'These projected trajectories are NOT the generating model fitted by BAMM.',
 'Lineage-specific rate mixtures/shifts and genus-specific sampling are omitted.',
 'Sampling: independent Bernoulli retention f=764/2207. Simulated richness is random.',
 'Conditioning: fixed observed crown age; both crown descendants retain sampled descendants.',
 'No inference is produced when a posterior draw remains unresolved or hits resource limits.',
 'Inside a predictive interval does not establish BAMM model adequacy.'),file.path(out,'METHOD_LIMITATIONS.txt'))
write.csv(data.frame(prior,B,seed,slices,total_species=TOTAL,observed_tips=OBSERVED,sampling_fraction=rho,maxtries,cap,eventcap),file.path(out,'settings.csv'),row.names=FALSE)
# Exact Gillespie simulation for PIECEWISE-CONSTANT global rates on each time bin.
# Store full lineages, prune extinct/unsampled tips, then retain reconstructed tree.
sim_piecewise<-function(H,lambda,mu,rho,maxlineages,maxevents){
 K<-length(lambda);stopifnot(K==length(mu),all(is.finite(c(lambda,mu))),all(c(lambda,mu)>=0))
 edgesp<-integer();edgesc<-integer();edgelen<-numeric();birth<-c(0,0,0);anc<-c(NA_integer_,1L,1L);grp<-c(0L,1L,2L)
 alive<-c(2L,3L);nextid<-3L;t<-0;ne<-0L;terminal<-integer();names_terminal<-character()
 close_edge<-function(id,when){edgesp<<-c(edgesp,anc[id]);edgesc<<-c(edgesc,id);edgelen<<-c(edgelen,when-birth[id])}
 for(k in seq_len(K)){
 end<-H*k/K;rate<-lambda[k]+mu[k]
 while(t<end){
 if(!length(alive))return(list(status='EXTINCT'))
 if(length(alive)>maxlineages||ne>=maxevents)return(list(status='RESOURCE_LIMIT'))
 dt<-if(rate>0)rexp(1,length(alive)*rate) else Inf
 if(t+dt>=end){t<-end;break}
 t<-t+dt;ne<-ne+1L;j<-sample.int(length(alive),1L);id<-alive[j];close_edge(id,t)
 if(runif(1)<lambda[k]/rate){
 kids<-nextid+1:2;nextid<-nextid+2L
 birth[kids]<-t;anc[kids]<-id;grp[kids]<-grp[id];alive<-c(alive[-j],kids)
 }else{terminal<-c(terminal,id);names_terminal<-c(names_terminal,paste0('dead_',id));alive<-alive[-j]}
 }
 }
 keep<-alive[runif(length(alive))<rho]
 if(length(keep)<4||!all(c(1L,2L)%in%grp[keep]))return(list(status='NO_SAMPLED_CROWN_SURVIVAL'))
 for(id in alive)close_edge(id,H)
 terminal<-c(terminal,alive);names_terminal<-c(names_terminal,paste0('live_',alive))
 internals<-setdiff(unique(edgesp),terminal);stopifnot(1L%in%internals)
 internals<-c(1L,setdiff(internals,1L));labels<-c(terminal,internals)
 edge<-cbind(match(edgesp,labels),match(edgesc,labels));storage.mode(edge)<-'integer'
 tr<-structure(list(edge=edge,edge.length=edgelen,tip.label=names_terminal,Nnode=as.integer(length(internals))),class='phylo')
 tr<-ape::reorder.phylo(tr,'cladewise');tr<-ape::keep.tip(tr,paste0('live_',keep))
 if(!ape::is.ultrametric(tr)||!ape::is.binary(tr))stop('Simulator returned invalid reconstructed tree')
 list(status='OK',tree=tr,full_extant=length(alive),sampled=length(keep),events=ne)
}
calc_stats<-function(tr){
 H<-max(ape::branching.times(tr));ages<-ape::branching.times(tr)
 elapsed<-H-ages;grid<-seq(.75*H,H*(1-1e-8),length.out=100)
 n<-2+vapply(grid,function(t)sum(elapsed>1e-8&elapsed<=t),integer(1))
 c(sampled_richness=ape::Ntip(tr),Pybus_gamma=ape::gammaStat(tr),LTT_late_slope=unname(coef(lm(log(n)~grid))[2]))
}
# Internal smoke check: fully sampled Yule process at fixed crown age.
if('--self-test'%in%argv){
 ok<-NULL
 for(i in 1:100){z<-sim_piecewise(3,rep(.6,20),rep(0,20),1,10000,100000);if(z$status=='OK'){ok<-z;break}}
 stopifnot(!is.null(ok),ape::is.binary(ok$tree),ape::is.ultrametric(ok$tree),abs(max(ape::branching.times(ok$tree))-3)<1e-6,all(is.finite(calc_stats(ok$tree))))
 cat('Simulator structural self-test passed. Not validation against full BAMM.\n');quit(status=0)
}
if(!requireNamespace('BAMMtools',quietly=TRUE))stop('Install package: BAMMtools')
find_one<-function(d,pat){z<-list.files(d,pattern=pat,full.names=TRUE,ignore.case=TRUE);z<-z[!grepl('prior',basename(z),ignore.case=TRUE)];if(length(z)!=1)stop('Missing/ambiguous file in ',d);z}
candidates<-c(file.path(root,paste0('BAMM',prior,'_data')),file.path(root,'prior_runs',paste0('prior_',prior)))
valid<-candidates[vapply(candidates,function(d)length(list.files(d,pattern='event.*data.*\\.(txt|csv)$',ignore.case=TRUE))>0,logical(1))]
if(!length(valid)&&prior==1&&file.exists(file.path(root,'data/Rut_event_data.txt')))valid<-file.path(root,'data')
if(length(valid)!=1)stop('Specify exactly one raw-data directory for this prior')
d<-valid[1];treepaths<-c(file.path(d,'modified_tree_with_map.tre'),file.path(root,'data/modified_tree_with_map.tre'))
treepaths<-treepaths[file.exists(treepaths)];if(!length(treepaths))stop('Missing dated tree')
phy<-ape::read.tree(treepaths[1]);stopifnot(ape::Ntip(phy)==OBSERVED,ape::is.ultrametric(phy),ape::is.binary(phy))
H<-max(ape::branching.times(phy));eventfile<-find_one(d,'event.*data.*\\.(txt|csv)$');mcmcfile<-find_one(d,'mcmc.*\\.(txt|csv)$')
m<-read.csv(mcmcfile);m<-m[seq.int(floor(nrow(m)*.25)+1,nrow(m)),]
if(B>nrow(m))stop('Requested draws exceed retained samples')
# Explicit equal-spaced extraction; does not alter the separate full-posterior core configuration analysis.
ed<-BAMMtools::getEventData(phy,eventdata=eventfile,burnin=.25,nsamples=B)
rm<-BAMMtools::getRateThroughTimeMatrix(ed,nslices=slices+1L)
if(nrow(rm$lambda)!=B||ncol(rm$lambda)!=slices+1L)stop('Unexpected rate matrix layout')
# BAMMtools source returns elapsed heights in times; names(times) encode ages.
ord<-order(as.numeric(rm$times));ages<-H-as.numeric(rm$times)[ord]
if(abs(ages[1]-H)>1e-5||abs(tail(ages,1))>1e-5)stop('Unexpected RTT time bounds')
if(max(abs(diff(ages)+H/slices))>1e-5)stop('Unequal RTT grid')
lam<-rm$lambda[,ord,drop=FALSE];mu<-rm$mu[,ord,drop=FALSE]
lam<-(lam[,-ncol(lam),drop=FALSE]+lam[,-1,drop=FALSE])/2
mu<-(mu[,-ncol(mu),drop=FALSE]+mu[,-1,drop=FALSE])/2
saveRDS(list(rate_matrix=rm,sample_event_data=ed$eventData,settings=c(total=TOTAL,rho=rho)),file.path(out,'posterior_rate_inputs.rds'))
status<-summ<-trees<-vector('list',B)
for(b in seq_len(B)){
 counts<-c(EXTINCT=0L,NO_SAMPLED_CROWN_SURVIVAL=0L,RESOURCE_LIMIT=0L);success<-FALSE
 for(attempt in seq_len(maxtries)){
 z<-sim_piecewise(H,lam[b,],mu[b,],rho,cap,eventcap)
 if(z$status=='OK'){success<-TRUE;break}
 counts[z$status]<-counts[z$status]+1L
 if(z$status=='RESOURCE_LIMIT')break # Do not condition away computational failures.
 }
 status[[b]]<-data.frame(draw=b,attempts=attempt,success=success,extinct=counts[1],no_sampled_crown=counts[2],resource_limit=counts[3])
 if(success){trees[[b]]<-z$tree;summ[[b]]<-data.frame(draw=b,full_extant=z$full_extant,t(calc_stats(z$tree)))}
 write.csv(do.call(rbind,status[seq_len(b)]),file.path(out,'simulation_status.csv'),row.names=FALSE)
 if(b%%10==0)cat('Completed draw',b,'/',B,'\n')
}
saveRDS(trees,file.path(out,'predictive_trees.rds'));tab<-do.call(rbind,summ);write.csv(tab,file.path(out,'predictive_statistics.csv'),row.names=FALSE)
if(!all(vapply(status,function(x)x$success,logical(1))))stop('Unresolved draws: no interval/inference written; inspect simulation_status.csv. Do not discard failures.')
obs<-calc_stats(phy)
report<-do.call(rbind,lapply(names(obs),function(k){x<-tab[[k]];q<-quantile(x,c(.025,.5,.975));data.frame(analysis='GLOBAL_RATE_PROJECTION_NOT_FULL_BAMM',prior=prior,statistic=k,observed=obs[k],predicted_q025=q[1],predicted_median=q[2],predicted_q975=q[3],lower_tail=(1+sum(x<=obs[k]))/(B+1),upper_tail=(1+sum(x>=obs[k]))/(B+1),inside_95=obs[k]>=q[1]&obs[k]<=q[3])}))
write.csv(report,file.path(out,'projected_predictive_check.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));print(report)
cat('Finished GLOBAL RATE PROJECTION; this is not full BAMM model adequacy.\n')


