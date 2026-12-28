library(coda)
library(BAMMtools)
tree <- read.tree("./modified_tree_with_map.tre")
mcmcout <- read.csv("Rut_mcmc_out.txt",header=T)
pdf(paste("Rutaceae_BAMM.pdf", sep=""))
plot(mcmcout$logLik ~ mcmcout$generation)
dev.off()
#####Check convergence of the results
burnstart <- floor(0.25 * nrow(mcmcout))
postburn <- mcmcout[burnstart:nrow(mcmcout), ]
logLik <- effectiveSize(postburn$logLik)
N_shift <- effectiveSize(postburn$N_shifts)
ESSample <- cbind.data.frame("Rutaceae", logLik, N_shift)
write.table(ESSample, paste("./", "Rutaceae", "_ESS_convergence.txt"), row.names=F, quote=F, append=T, sep="\t")

edata <- getEventData(tree, eventdata ="./Rut_event_data.txt", burnin = 0.25)
summary(edata)
saveRDS(edata, file=paste("./Rutaceae_edata.rds", sep=""))

#########Calculate tip rates
TR <- getTipRates(edata, returnNetDiv = FALSE, statistic = "median")
file <- paste0("./", "Rutaceae", "_BAMM_TipRates.csv", sep="")
cat("Tip_label,Rate\n", file=file)
write.table(TR$lambda.avg, sep=",", file=file, col.names = FALSE, quote=FALSE, append = TRUE)

rtt <- getRateThroughTimeMatrix(edata)
Mean.lamda <- apply(rtt$lambda, 2, quantile,c(0.5))
Mean.mu <- apply(rtt$mu, 2, quantile, c(0.5))
mean.netdiv <- Mean.lamda - Mean.mu
Mean.Rate.Matrix <- cbind.data.frame(rtt$times, Mean.lamda, Mean.mu, mean.netdiv)
write.csv(Mean.Rate.Matrix, paste("./", "Rutaceae", "_Mean_Rate_Matrix.csv", sep=""), row.names = FALSE, quote=FALSE)
saveRDS(rtt, paste("./Rutaceae_RateThroughTimeMatrix.rds", sep=""))
 post_probs <- table(postburn$N_shifts) / nrow(postburn)

########Plot best-supported shifts
pdf("./bestShift_circlet.pdf",width=19,height = 19)
best <- getBestShiftConfiguration(edata, expectedNumberOfShifts=1, threshold=5)
x <- plot.bammdata(best, method="polar", lwd=1,labels =TRUE,cex=0.25, spex = "netdiv")
addBAMMshifts(best, method="polar", col="black",cex=2.5)
addBAMMlegend(x, location = 'left')
title(sub="3000w + molecular + 0.25burnin",cex.sub=3, line=-1)
dev.off()

#######Plot diversification rate dynamics
pdf("./Rutaceae_BAMM_rttrate3.pdf",width=18,height = 9)
par(mfrow=c(1,3))
plotRateThroughTime(rtt, ratetype="auto", useMedian=TRUE, lwd=2, intervalCol="red", avgCol="red", cex.lab=1,ylim=c(0,0.2), xline=2, yline=2, cex.axis=1)
plotRateThroughTime(rtt, ratetype = "extinction", useMedian=TRUE, lwd=2, intervalCol="blue", avgCol="blue", cex.lab = 1,ylim=c(0,0.2), xline=2, yline=2, cex.axis=1)
plotRateThroughTime(rtt, ratetype = "netdiv", useMedian=TRUE, lwd=2, intervalCol="orange", avgCol="orange", cex.lab = 1, ylim=c(0,0.2), xline=2, yline=2, cex.axis=1)
dev.off()



