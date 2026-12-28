#!/usr/bin/env Rscript
# Full-tree Pybus gamma for ALL 500 existing dated trees.
# No traits, pruning, MuHiSSE imports, sampling, or sampling correction.
# Usage from the bundle root:
# Rscript uncertainty/scripts/gamma_all_500.R [tree_file] [output_dir]
options(stringsAsFactors=FALSE)
if(!requireNamespace("ape",quietly=TRUE)) stop("Install the R package 'ape' first.")
args <- commandArgs(TRUE)
if(length(args)>2) stop("Usage: Rscript gamma_all_500.R [tree_file] [output_dir]")
farg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
if(length(farg)!=1) stop("Run this script with Rscript.")
script <- sub("^--file=","",farg)
root <- Sys.getenv("RUTACEAE_ROOT",file.path(dirname(script),"../.."))
treefile <- if(length(args)>=1) args[1] else file.path(root,"data","dated_500.tre")
out <- if(length(args)>=2) args[2] else file.path(root,"uncertainty","gamma_all_500")
if(!file.exists(treefile)) stop("Tree file not found: ",treefile)
trees <- ape::read.tree(treefile)
if(!inherits(trees,"multiPhylo")||length(trees)!=500L)
  stop("Expected exactly 500 trees in a single multi-Newick file; found ",length(trees)," entries.")
cat("Read 500 dated trees. Computing gamma on each complete tree; no tips removed.\n")
ans <- vector("list",length(trees))
for(i in seq_along(trees)) {
  phy <- trees[[i]]
  if(anyNA(phy$tip.label)||anyDuplicated(phy$tip.label)||any(!nzchar(phy$tip.label)))
    stop("Invalid or duplicate tip labels in tree ",i)
  if(!ape::is.rooted(phy)||!ape::is.binary(phy)||!ape::is.ultrametric(phy)||
     is.null(phy$edge.length)||any(!is.finite(phy$edge.length))||any(phy$edge.length<=0))
    stop("Tree ",i," must be rooted, binary, ultrametric, with finite positive branch lengths.")
  gamma <- ape::gammaStat(phy)
  if(length(gamma)!=1||!is.finite(gamma)) stop("Non-finite gamma in tree ",i)
  label <- if(is.null(names(trees))) "" else names(trees)[i]
  ans[[i]] <- data.frame(source_tree_index=i,tree_label=label,n_tips=ape::Ntip(phy),
    same_tip_set_as_first=setequal(phy$tip.label,trees[[1]]$tip.label),gamma=gamma)
  if(i%%50L==0L) cat("Completed",i,"/",length(trees),"trees\n")
}
d <- do.call(rbind,ans)
g <- d$gamma
s <- data.frame(n_trees=nrow(d),min_n_tips=min(d$n_tips),max_n_tips=max(d$n_tips),
  all_same_tip_set=all(d$same_tip_set_as_first),median_gamma=median(g),mean_gamma=mean(g),
  sd_gamma=sd(g),min_gamma=min(g),q025_gamma=unname(quantile(g,.025)),
  q975_gamma=unname(quantile(g,.975)),max_gamma=max(g),n_gamma_negative=sum(g<0),
  percent_gamma_negative=100*mean(g<0),n_gamma_zero=sum(g==0),
  n_gamma_positive=sum(g>0),percent_gamma_positive=100*mean(g>0))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(d,file.path(out,"gamma_per_tree_500.csv"),row.names=FALSE)
write.csv(s,file.path(out,"gamma_summary_500.csv"),row.names=FALSE)
writeLines(c(paste("Input:",treefile),paste("Input MD5:",unname(tools::md5sum(treefile))),
  paste("ape version:",as.character(utils::packageVersion("ape"))),paste("Run time:",Sys.time()),
  "All 500 full trees analyzed; no trait data, no pruning, no random tree subsampling.",
  "Gamma is a branching-time statistic, not a trait-effect estimate.",
  "No correction for incomplete taxon sampling and no significance test performed.",
  "Quantiles describe variation among supplied trees; they are not calibrated confidence intervals.",
  "The fraction of negative gamma values is not a P value or probability of slowdown."),
  file.path(out,"README.txt"))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
if(!all(d$same_tip_set_as_first)) warning("Tip sets differ among trees; inspect the per-tree output before interpreting variation as dating/topology uncertainty alone.")
print(s,row.names=FALSE)
cat("Finished. Outputs:",out,"\n")
