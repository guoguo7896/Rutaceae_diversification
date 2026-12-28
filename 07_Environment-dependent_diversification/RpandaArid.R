# Arid-area-dependent diversification analysis of Rutaceae using RPANDA.
# Analyses follow the framework described in Zhang et al. (2021).
# Reference: Zhang X et al. (2021). Macroevolutionary pattern of Saussurea
# (Asteraceae) provides insights into the drivers of radiating diversification.
# Proceedings of the Royal Society B, 288: 20211575.
# https://doi.org/10.1098/rspb.2021.1575

#Required R packages
Rutaceae_res_arid <- list()
library(RPANDA)
library(picante)
library(pspline)
source("./tables.summary.R")

#R codes and functions
source("./fit_bd.R")
source("./likelihood_bd.R")
source("./Phi.R")
source("./Psi.R")
source("./integrate.R")
source("./fit_env_bd.R")


####################
## Fit the models ##
####################
env_data<-read.table("./data/arid_px",header=T)

Rutaceae <-read.tree("modified_tree_with_map.tre")
missing.lineages<-1443
names<-c("Rutaceae")

finalRutaceae_Arid<-list()
Rutaceae_res<-c()


	phyloi<-Rutaceae
	tot_time<-max(node.age(phyloi)$ages)
	f<-Ntip(phyloi)/(Ntip(phyloi)+missing.lineages)
	cond="crown"
	

	
#####################################################
###### Arid Independence (exponential variation) ####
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
###### Arid Dependence (exponential variation) ######
#####################################################

# BAridVar EXPO
print("BAridVar EXPO")
f.lamb<-function(t,x,y){y[1]*exp(y[2]*x)}
f.mu<-function(t,x,y){0}
lamb_par<-c(0.1,0.01)
mu_par<-c()
cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=T

	treei_BAridVar_EXPO<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVar_EXPO)


# BAridVar DCST EXPO
print("BAridVar DCST EXPO")
f.lamb<-function(t,x,y){y[1]*exp(y[2]*x)}
f.mu<-function(t,x,y){y[1]}
lamb_par<-c(abs(treei_BAridVar_EXPO$lamb_par[1]),treei_BAridVar_EXPO$lamb_par[2])
mu_par<-c(0.01)
cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BAridVarDCST_EXPO<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVarDCST_EXPO)


# BCST DAridVar EXPO
print("BCST DAridVar EXPO")
f.lamb<-function(t,x,y){y[1]}
f.mu<-function(t,x,y){y[1]*exp(y[2]*x)}
lamb_par<-c(treei_BCSTDCST$lamb_par[1])
mu_par<-c(0.01,0.001)
cst.lamb=T; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BCSTDAridVar_EXPO<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCSTDAridVar_EXPO)


# BAridVar DAridVar EXPO
print("BAridVar DAridVar EXPO")
f.lamb<-function(t,x,y){y[1]*exp(y[2]*x)}
f.mu<-function(t,x,y){y[1]*exp(y[2]*x)}
lamb_par<-c(abs(treei_BAridVarDCST_EXPO$lamb_par[1]),treei_BAridVarDCST_EXPO$lamb_par[2])
mu_par<-c(0.05,0.01)
cst.lamb=F; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BAridVarDAridVar_EXPO<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVarDAridVar_EXPO)

################################################
###### Arid Dependence (linear variation) ######
################################################

	
	
# BAridVar LIN
print("BAridVar LIN")
f.lamb<-function(t,x,y){y[1]+y[2]*x}
f.mu<-function(t,x,y){0}
lamb_par<-c(0.01,0)
mu_par<-c()
cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=T

	treei_BAridVar_LIN<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVar_LIN)


# BAridVar DCST LIN
print("BAridVar DCST LIN")
f.lamb<-function(t,x,y){y[1]+y[2]*x}
f.mu<-function(t,x,y){y[1]}
lamb_par<-c(abs(treei_BAridVar_LIN$lamb_par[1]),treei_BAridVar_LIN$lamb_par[2])
mu_par<-c(0.01)
cst.lamb=F; cst.mu=T; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BAridVarDCST_LIN<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVarDCST_LIN)


# BCST DAridVar LIN
print("BCST DAridVar LIN")
f.lamb<-function(t,x,y){y[1]}
f.mu<-function(t,x,y){y[1]+y[2]*x}
lamb_par<-c(treei_BCSTDCST$lamb_par[1])
#mu_par<-c(0.01,0.001)
mu_par<-c(0.01,0)
cst.lamb=T; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BCSTDAridVar_LIN<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BCSTDAridVar_LIN)


# BAridVar DAridVar LIN
print("BAridVar DAridVar LIN")
f.lamb<-function(t,x,y){y[1]+y[2]*x}
f.mu<-function(t,x,y){y[1]+y[2]*x}
lamb_par<-c(abs(treei_BAridVarDCST_LIN$lamb_par[1]),0)
mu_par<-c(0.05,0)
cst.lamb=F; cst.mu=F; expo.lamb=F; expo.mu=F; fix.mu=F

	treei_BAridVarDAridVar_LIN<-fit_env_bd(phyloi,env_data,tot_time,f.lamb,f.mu,lamb_par,mu_par,f=f,cst.lamb=cst.lamb,cst.mu=cst.mu,expo.lamb=expo.lamb,expo.mu=expo.mu,fix.mu=fix.mu,cond=cond)
	print(treei_BAridVarDAridVar_LIN)

############# Arid_results ###########################################

	results<-matrix(NA,10,8)
	colnames(results)<-c("Models","Parameters","logL","AICc","Lambda","AlphaArid","Mu","BetaArid")

#Models
	results[,1]<-c("BCST", "BCSTDCST", "BAridVar_EXPO", "BAridVarDCST_EXPO","BCSTDAridVar_EXPO","BAridVarDAridVar_EXPO","BAridVar_LIN", "BAridVarDCST_LIN","BCSTDAridVar_LIN","BAridVarDAridVar_LIN")

#Parameters
	results[1,2]<-1
	results[2,2]<-2
	results[3,2]<-2
	results[4,2]<-3
	results[5,2]<-3
	results[6,2]<-4
	results[7,2]<-2
	results[8,2]<-3
	results[9,2]<-3
	results[10,2]<-4
	
#logL
	results[1,3]<-round(treei_BCST$LH,3)
	results[2,3]<-round(treei_BCSTDCST$LH,3)
	results[3,3]<-round(treei_BAridVar_EXPO$LH,3)
	results[4,3]<-round(treei_BAridVarDCST_EXPO$LH,3)
	results[5,3]<-round(treei_BCSTDAridVar_EXPO$LH,3)
	results[6,3]<-round(treei_BAridVarDAridVar_EXPO$LH,3)
	results[7,3]<-round(treei_BAridVar_LIN$LH,3)
	results[8,3]<-round(treei_BAridVarDCST_LIN$LH,3)
	results[9,3]<-round(treei_BCSTDAridVar_LIN$LH,3)
	results[10,3]<-round(treei_BAridVarDAridVar_LIN$LH,3)
				  
				  
#AICc             
	results[1,4]<-round(treei_BCST$aicc,3)
	results[2,4]<-round(treei_BCSTDCST$aicc,3)
	results[3,4]<-round(treei_BAridVar_EXPO$aicc,3)
	results[4,4]<-round(treei_BAridVarDCST_EXPO$aicc,3)
	results[5,4]<-round(treei_BCSTDAridVar_EXPO$aicc,3)
	results[6,4]<-round(treei_BAridVarDAridVar_EXPO$aicc,3)
	results[7,4]<-round(treei_BAridVar_LIN$aicc,3)
	results[8,4]<-round(treei_BAridVarDCST_LIN$aicc,3)
	results[9,4]<-round(treei_BCSTDAridVar_LIN$aicc,3)
	results[10,4]<-round(treei_BAridVarDAridVar_LIN$aicc,3)
				  
				  
#Lambda0          
	results[1,5]<-round((treei_BCST$lamb_par[1]),3)
	results[2,5]<-round((treei_BCSTDCST$lamb_par[1]),3)
	results[3,5]<-round((treei_BAridVar_EXPO$lamb_par[1]),3)
	results[4,5]<-round((treei_BAridVarDCST_EXPO$lamb_par[1]),3)
	results[5,5]<-round((treei_BCSTDAridVar_EXPO$lamb_par[1]),3)
	results[6,5]<-round((treei_BAridVarDAridVar_EXPO$lamb_par[1]),3)
	results[7,5]<-round((treei_BAridVar_LIN$lamb_par[1]),3)
	results[8,5]<-round((treei_BAridVarDCST_LIN$lamb_par[1]),3)
	results[9,5]<-round((treei_BCSTDAridVar_LIN$lamb_par[1]),3)
	results[10,5]<-round((treei_BAridVarDAridVar_LIN$lamb_par[1]),3)
				 
				 
#Alpha Arid      
				 
	results[3,6]<-round(treei_BAridVar_EXPO$lamb_par[2],4)
	results[4,6]<-round(treei_BAridVarDCST_EXPO$lamb_par[2],4)
	results[6,6]<-round(treei_BAridVarDAridVar_EXPO$lamb_par[2],4)
	results[7,6]<-round(treei_BAridVar_LIN$lamb_par[2],4)
	results[8,6]<-round(treei_BAridVarDCST_LIN$lamb_par[2],4)
	results[10,6]<-round(treei_BAridVarDAridVar_LIN$lamb_par[2],4)
				  
				  
#Mu0 (fixed zero for pure-birth models)
results[1, 7] <- 0
results[3, 7] <- 0
results[7, 7] <- 0
	results[2,7]<-round((treei_BCSTDCST$mu_par[1]),3)
	results[4,7]<-round((treei_BAridVarDCST_EXPO$mu_par[1]),3)
	results[5,7]<-round((treei_BCSTDAridVar_EXPO$mu_par[1]),3)
	results[6,7]<-round((treei_BAridVarDAridVar_EXPO$mu_par[1]),3)
	results[8,7]<-round((treei_BAridVarDCST_LIN$mu_par[1]),3)
	results[9,7]<-round((treei_BCSTDAridVar_LIN$mu_par[1]),3)
	results[10,7]<-round((treei_BAridVarDAridVar_LIN$mu_par[1]),3)
				  
				  
#Beta Arid        
	results[5,8]<-round(treei_BCSTDAridVar_EXPO$mu_par[2],4)
	results[6,8]<-round(treei_BAridVarDAridVar_EXPO$mu_par[2],4)
	results[9,8]<-round(treei_BCSTDAridVar_LIN$mu_par[2],4)
	results[10,8]<-round(treei_BAridVarDAridVar_LIN$mu_par[2],4)

	
	finalRutaceae_Arid<-results
	print(finalRutaceae_Arid)

write.csv(finalRutaceae_Arid,file="Arid_results_Rutaceae_AridDep_posteriors.csv")
save(finalRutaceae_Arid,file="finalRutaceae_Arid_AridDep_posteriors.Rdata")

