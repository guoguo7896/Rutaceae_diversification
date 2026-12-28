# CR-only repair. Does not overwrite old fits or launch DD/bootstrap.
# Rscript scripts/repair_CR.R test
# Rscript scripts/repair_CR.R fit
# Same DDD tdmodel=0, cond=1, soc=2, btorph=1 and known missing count.
# Replaces unscaled polynomial convolution by exponential tilting and scaling.
stable_cr <- function(par, brts, missing, method="fft") {
  la<-par[1]; mu<-par[2]; m<-as.integer(missing)
  if(any(!is.finite(par)) || la<=0 || mu<0) return(-Inf)
  ages<-sort(as.numeric(brts),decreasing=TRUE)
  ages<-c(ages[1],ages); n<-length(ages); r<-la-mu
  if(abs(r)*max(ages)<1e-8) {
    logP <- -log1p(la*ages)
    u <- la*ages/(1+la*ages)
    logOneMinusU <- logP
  } else {
    if(r>0) {
      e<-exp(-r*ages); den<-la-mu*e
      logP<-log(r)-log(den)
      u<-la*(-expm1(-r*ages))/den
      logOneMinusU<-log(r)-r*ages-log(den)
    } else {
      e<-exp(r*ages); den<-mu-la*e
      logP<-log(-r)+r*ages-log(den)
      u<-la*(-expm1(r*ages))/den
      logOneMinusU<-log(-r)-log(den)
    }
  }
  ll<-(n-2)*log(la)+sum(logP)+sum(logOneMinusU)-2*logP[1]
  if(m==0) return(ll)
  # Choose tilt so the sum of independent NB(size=2,q) counts has mean m.
  z<-uniroot(function(z)sum(2*u*z/(1-u*z))-m,
             c(0,(1-1e-10)/max(u)),tol=1e-12)$root
  q<-u*z; k<-0:m; x<-1; scale<-0
  fftlen<-2^ceiling(log2(2*m+1))
  for(prob in q) {
    y<-(k+1)*prob^k*(1-prob)^2
    if(method=="direct") {
      v<-DDD::conv(x,y)[seq_len(min(length(x)+length(y)-1,m+1))]
    } else {
      v<-Re(fft(fft(c(x,rep(0,fftlen-length(x))))*
                   fft(c(y,rep(0,fftlen-length(y)))),inverse=TRUE))/fftlen
      v<-v[seq_len(min(length(x)+length(y)-1,m+1))]
      if(min(v)< -1e-10) stop("Excessive FFT roundoff")
      v<-pmax(v,0)
    }
    mass<-sum(v)
    if(!is.finite(mass) || mass<=0) return(-Inf)
    x<-v/mass; scale<-scale+log(mass)
  }
  coef<-log(x[m+1])+scale-2*sum(log1p(-q))-m*log(z)
  ll+lgamma(n+1)+lgamma(m+1)-lgamma(n+m+1)+coef
}
main <- function() {
  args<-commandArgs(TRUE); mode<-if(length(args))args[1] else "test"
  file<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  setwd(file.path(dirname(file),".."))
  source("config.R")
  stopifnot(requireNamespace("DDD",quietly=TRUE),requireNamespace("ape",quietly=TRUE),
    as.character(packageVersion("DDD"))=="5.2.5",
    CONDITION==1,STEM_OR_CROWN==2,BRANCHING_OR_PHYLOGENY==1)
  dir.create("results",showWarnings=FALSE)
  tr<-ape::read.tree("path/modified_tree_with_map.tre")
  bt<-sort(ape::branching.times(tr),decreasing=TRUE)
  missing<-TOTAL_SPECIES-ape::Ntip(tr)
  if(mode=="test") {
    b<-c(10,8,6,4,2)
    for(p in list(c(.2,.05),c(.2,0),c(.2,.2),c(.05,.2))) for(m in c(0,2,8)) {
      old<-DDD::bd_loglik(p,c(0,1,1,0,2),b,m)
      new<-stable_cr(p,b,m)
      stopifnot(is.finite(old),abs(old-new)<1e-7)
    }
    starts<-list(c(.1,.005),c(.2,.05),c(.4,.2))
    values<-vapply(starts,stable_cr,numeric(1),brts=bt,missing=missing)
    stopifnot(all(is.finite(values)))
    tab<-data.frame(lambda=c(.1,.2,.4),mu=c(.005,.05,.2),stable_logLik=values)
    print(tab)
    # Independent direct polynomial convolution with the same tilt/scaling.
    direct<-stable_cr(starts[[2]],bt,missing,method="direct")
    stopifnot(abs(direct-values[2])<1e-6)
    write.csv(tab,"results/CR_repair_checks.csv",row.names=FALSE)
    cat("PASS: small-data agreement with DDD; finite main-tree CR; FFT/direct agreement.\n")
  } else if(mode=="fit") {
    # All initial points include user-specified starts plus lower/high-turnover starts.
    starts<-rbind(c(.1,.005),c(.2,.05),c(.4,.2),c(.15,.1),c(.7,.43))
    records<-list()
    for(i in seq_len(nrow(starts))) {
      f<-optim(log(starts[i,]),function(x)-stable_cr(exp(x),bt,missing),
        method="Nelder-Mead",control=list(maxit=1500,reltol=1e-10))
      par<-exp(f$par)
      records[[i]]<-data.frame(start=i,lambda=par[1],mu=par[2],K=Inf,
        logLik=-f$value,conv=f$convergence)
      saveRDS(list(records=records,raw=f,tree_md5=tools::md5sum("path/modified_tree_with_map.tre"),
        missing=missing,session=sessionInfo()),"results/CR_repaired_progress.rds")
    }
    # Explicit extinction=0 boundary, not approximated solely by log(mu).
    f<-optimize(function(x)-stable_cr(c(exp(x),0),bt,missing),
      interval=log(c(1e-5,10)),tol=1e-9)
    records[[6]]<-data.frame(start=6,lambda=exp(f$minimum),mu=0,K=Inf,
      logLik=-f$objective,conv=0)
    tab<-do.call(rbind,records);tab$AIC<-4-2*tab$logLik
    n<-ape::Ntip(tr);tab$AICc<-tab$AIC+12/(n-3)
    write.csv(tab,"results/CR_repaired_fits.csv",row.names=FALSE)
    print(tab)
    cat("CR-only fitting finished. DD numerical validation still required; no bootstrap launched.\n")
  } else stop("Use test or fit")
}
if(sys.nframe()==0) main()
