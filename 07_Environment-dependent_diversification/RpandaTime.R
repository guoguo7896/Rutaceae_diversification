# Time-dependent diversification analysis of Rutaceae using RPANDA.
# Analyses follow the framework described in Zhang et al. (2021).
# Reference: Zhang X et al. (2021). Macroevolutionary pattern of Saussurea
# (Asteraceae) provides insights into the drivers of radiating diversification.
# Proceedings of the Royal Society B, 288: 20211575.
# https://doi.org/10.1098/rspb.2021.1575

#Required R packages
library(RPANDA)
source("./tables.summary.R")

#R codes and functions
source("./fit_bd.R")
source("./likelihood_bd.R")
source("./Phi.R")
source("./Psi.R")
source("./integrate.R")


####################
## Fit the models ##
####################



Rutaceae <-read.tree("modified_tree_with_map.tre")
missing.lineages<-1443
names<-c("Rutaceae")

finalRutaceae_time<-list()
Rutaceae_res<-c()


	phyloi<-Rutaceae
	tot_time<-max(node.age(phyloi)$ages)
	f<-Ntip(phyloi)/(Ntip(phyloi)+missing.lineages)
	cond="crown"
	
#####################################################
###### Time Independence (exponential variation) ####
#####################################################

# BCST (Pure birth)
print("BCST")
f.lamb<-function(x,y){y[1]}
f.mu<-function(x,y){0}
lamb_par<-c(0.1)
mu_par<-c()
cst.lamb=T; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=T

	treei_BCST<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCST)
# BCST DCST (constant Birth-death)
print("BCST DCST")
f.lamb<-function(x,y){y[1]}
f.mu<-function(x,y){y[1]}
lamb_par<-c(treei_BCST$lamb_par[1])
mu_par<-c(0.01)
cst.lamb=T; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BCSTDCST<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCSTDCST)

#####################################################
###### Time Dependence (exponential variation) ######
#####################################################


	
# BTimeVar EXPO
print("BTimeVar EXPO")
f.lamb<-function(x,y){y[1]*exp(y[2]*x)}
f.mu<-function(x,y){0}
lamb_par<-c(0.1,0.01)
mu_par<-c()
cst.lamb=F; cst.mu=T; expo.lamb=T; expo.mu=F; fix.mu=T

	treei_BTimeVar_EXPO<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVar_EXPO)
	

# BTimeVar DCST EXPO
print("BTimeVar DCST EXPO")
f.lamb<-function(x,y){y[1]*exp(y[2]*x)}
f.mu<-function(x,y){y[1]}
lamb_par<-c(treei_BTimeVar_EXPO$lamb_par[1],treei_BTimeVar_EXPO$lamb_par[2])
mu_par<-c(0.01)
cst.lamb=F; cst.mu=T; expo.lamb=T; expo.mu=F; fix.mu=F

	treei_BTimeVarDCST_EXPO<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVarDCST_EXPO)


# BCST DTimeVar EXPO
print("BCST DTimeVar EXPO")
f.lamb<-function(x,y){y[1]}
f.mu<-function(x,y){y[1]*exp(y[2]*x)}
lamb_par<-c(treei_BCSTDCST$lamb_par[1])
mu_par<-c(0.01,0.01)
cst.lamb=T; cst.mu=F; expo.lamb=F; expo.mu=T; fix.mu=F

	treei_BCSTDTimeVar_EXPO<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCSTDTimeVar_EXPO)


# BTimeVar DTimeVar EXPO
print("BTimeVar DTimeVar EXPO")
f.lamb<-function(x,y){y[1]*exp(y[2]*x)}
f.mu<-function(x,y){y[1]*exp(y[2]*x)}
lamb_par<-c(treei_BTimeVarDCST_EXPO$lamb_par[1],0.01)
mu_par<-c(0.05,0.01)
cst.lamb=F; cst.mu=F; expo.lamb=T; expo.mu=T; fix.mu=F

	treei_BTimeVarDTimeVar_EXPO<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVarDTimeVar_EXPO)


	################################################
	###### Time Dependence (linear variation) ######
	################################################

	
	# BTimeVar LIN
	print("BTimeVar LIN")
	f.lamb<-function(x,y){y[1]+(y[2]*x)}
	f.mu<-function(x,y){0}
	lamb_par<-c(0.01,0)
	mu_par<-c()
	cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=T
	
	treei_BTimeVar_LIN<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVar_LIN)
	
	
	# BTimeVar DCST LIN
	print("BTimeVar DCST LIN")
	f.lamb<-function(x,y){y[1]+(y[2]*x)}
	f.mu<-function(x,y){y[1]}
	lamb_par<-c(abs(treei_BTimeVar_LIN$lamb_par[1]),treei_BTimeVar_LIN$lamb_par[2])
	mu_par<-c(0.01)
	cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=F
	
	treei_BTimeVarDCST_LIN<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVarDCST_LIN)
	
	
	# BCST DTimeVar LIN
	print("BCST DTimeVar LIN")
	f.lamb<-function(x,y){y[1]}
	f.mu<-function(x,y){y[1]+(y[2]*x)}
	lamb_par<-c(treei_BCSTDCST$lamb_par[1])
	mu_par<-c(0.01,0)
	cst.lamb=T; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F
	
	treei_BCSTDTimeVar_LIN<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCSTDTimeVar_LIN)
	
	
	# BTimeVar DTimeVar LIN
	print("BTimeVar DTimeVar LIN")
	f.lamb<-function(x,y){y[1]+(y[2]*x)}
	f.mu<-function(x,y){y[1]+(y[2]*x)}
	lamb_par<-c(abs(treei_BTimeVarDCST_LIN$lamb_par[1]),0)
	mu_par<-c(0.05,0)
	cst.lamb=F; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F
	
	treei_BTimeVarDTimeVar_LIN<-fit_bd(phyloi,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BTimeVarDTimeVar_LIN)
	
###################################
###########Time_results############
###################################
Time_results <- matrix(NA, 10, 8)
colnames(Time_results) <- c("Models", "df", "logL", "AICc", "Lambda", "AlphaTime", "Mu", "BetaTime")

# Models
Time_results[, 1] <- c("BCST", "BCSTDCST", "BTimeVar_EXPO", "BTimeVarDCST_EXPO", "BCSTDTimeVar_EXPO", "BTimeVarDTimeVar_EXPO", "BTimeVar_LIN", "BTimeVarDCST_LIN", "BCSTDTimeVar_LIN", "BTimeVarDTimeVar_LIN")

# Parameters
Time_results[1, 2] <- 1
Time_results[2, 2] <- 2
Time_results[3, 2] <- 2
Time_results[4, 2] <- 3
Time_results[5, 2] <- 3
Time_results[6, 2] <- 4
Time_results[7, 2] <- 2
Time_results[8, 2] <- 3
Time_results[9, 2] <- 3
Time_results[10, 2] <- 4

# logL
Time_results[1, 3] <- round(treei_BCST$LH, 3)
Time_results[2, 3] <- round(treei_BCSTDCST$LH, 3)
Time_results[3, 3] <- round(treei_BTimeVar_EXPO$LH, 3)
Time_results[4, 3] <- round(treei_BTimeVarDCST_EXPO$LH, 3)
Time_results[5, 3] <- round(treei_BCSTDTimeVar_EXPO$LH, 3)
Time_results[6, 3] <- round(treei_BTimeVarDTimeVar_EXPO$LH, 3)
Time_results[7, 3] <- round(treei_BTimeVar_LIN$LH, 3)
Time_results[8, 3] <- round(treei_BTimeVarDCST_LIN$LH, 3)
Time_results[9, 3] <- round(treei_BCSTDTimeVar_LIN$LH, 3)
Time_results[10, 3] <- round(treei_BTimeVarDTimeVar_LIN$LH, 3)

# AICc
Time_results[1, 4] <- round(treei_BCST$aicc, 3)
Time_results[2, 4] <- round(treei_BCSTDCST$aicc, 3)
Time_results[3, 4] <- round(treei_BTimeVar_EXPO$aicc, 3)
Time_results[4, 4] <- round(treei_BTimeVarDCST_EXPO$aicc, 3)
Time_results[5, 4] <- round(treei_BCSTDTimeVar_EXPO$aicc, 3)
Time_results[6, 4] <- round(treei_BTimeVarDTimeVar_EXPO$aicc, 3)
Time_results[7, 4] <- round(treei_BTimeVar_LIN$aicc, 3)
Time_results[8, 4] <- round(treei_BTimeVarDCST_LIN$aicc, 3)
Time_results[9, 4] <- round(treei_BCSTDTimeVar_LIN$aicc, 3)
Time_results[10, 4] <- round(treei_BTimeVarDTimeVar_LIN$aicc, 3)

# Lambda0
Time_results[1, 5] <- round(abs(treei_BCST$lamb_par[1]), 3)
Time_results[2, 5] <- round(abs(treei_BCSTDCST$lamb_par[1]), 3)
Time_results[3, 5] <- round(abs(treei_BTimeVar_EXPO$lamb_par[1]), 3)
Time_results[4, 5] <- round(abs(treei_BTimeVarDCST_EXPO$lamb_par[1]), 3)
Time_results[5, 5] <- round(abs(treei_BCSTDTimeVar_EXPO$lamb_par[1]), 3)
Time_results[6, 5] <- round(abs(treei_BTimeVarDTimeVar_EXPO$lamb_par[1]), 3)
Time_results[7, 5] <- round(abs(treei_BTimeVar_LIN$lamb_par[1]), 3)
Time_results[8, 5] <- round(abs(treei_BTimeVarDCST_LIN$lamb_par[1]), 3)
Time_results[9, 5] <- round(abs(treei_BCSTDTimeVar_LIN$lamb_par[1]), 3)
Time_results[10, 5] <- round(abs(treei_BTimeVarDTimeVar_LIN$lamb_par[1]), 3)

# Alpha Time
Time_results[3, 6] <- round(treei_BTimeVar_EXPO$lamb_par[2], 4)
Time_results[4, 6] <- round(treei_BTimeVarDCST_EXPO$lamb_par[2], 4)
Time_results[5, 6] <- NA  # Constant speciation: no AlphaTime parameter
Time_results[6, 6] <- round(treei_BTimeVarDTimeVar_EXPO$lamb_par[2], 4)
Time_results[7, 6] <- round(treei_BTimeVar_LIN$lamb_par[2], 4)
Time_results[8, 6] <- round(treei_BTimeVarDCST_LIN$lamb_par[2], 4)
Time_results[9, 6] <- NA  # Constant speciation: no AlphaTime parameter
Time_results[10, 6] <- round(treei_BTimeVarDTimeVar_LIN$lamb_par[2], 4)

#Mu0 (fixed zero for pure-birth models)
Time_results[1, 7] <- 0
Time_results[3, 7] <- 0
Time_results[7, 7] <- 0
Time_results[2, 7] <- round(abs(treei_BCSTDCST$mu_par[1]), 3)
Time_results[4, 7] <- round(abs(treei_BTimeVarDCST_EXPO$mu_par[1]), 3)
Time_results[5, 7] <- round(abs(treei_BCSTDTimeVar_EXPO$mu_par[1]), 3)
Time_results[6, 7] <- round(abs(treei_BTimeVarDTimeVar_EXPO$mu_par[1]), 3)
Time_results[8, 7] <- round(abs(treei_BTimeVarDCST_LIN$mu_par[1]), 3)
Time_results[9, 7] <- round(abs(treei_BCSTDTimeVar_LIN$mu_par[1]), 3)
Time_results[10, 7] <- round(abs(treei_BTimeVarDTimeVar_LIN$mu_par[1]), 3)

# Beta Time
Time_results[5, 8] <- round(treei_BCSTDTimeVar_EXPO$mu_par[2], 4)
Time_results[6, 8] <- round(treei_BTimeVarDTimeVar_EXPO$mu_par[2], 4)
Time_results[9, 8] <- round(treei_BCSTDTimeVar_LIN$mu_par[2], 4)
Time_results[10, 8] <- round(treei_BTimeVarDTimeVar_LIN$mu_par[2], 4)

finalRutaceae_time <- Time_results
print(finalRutaceae_time)



# Save results
write.csv(finalRutaceae_time, file="Time_results_Rutaceae_TimeDep_posteriors.csv")
save(finalRutaceae_time, file="finalRutaceae_time_TimeDep_posteriors.Rdata")
