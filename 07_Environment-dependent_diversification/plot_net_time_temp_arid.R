# Latest 26-model summary: shared constant models use the Temp/Arid estimates.
# Preserve the original layout; only model definitions and calculation fixes change.
library(picante); library(pspline); library(scales)

# Include all three rates, preserve negative net rates, and avoid rounding peaks down.
rate_ylim <- function(x) {
  values <- c(0, speciation(x), extinction(x), net_div(x))
  if (any(!is.finite(values))) stop("Non-finite rate values")
  c(min(0, floor(min(values) * 100) / 100), ceiling(max(values) * 100) / 100 + 0.01)
}
add_geochrono <- function(Y1,Y2){	
  polygon(-c(145,145,100.5,100.5),     c(Y1,Y2,Y2,Y1), col = "#A0C96D", lwd = 1) # Lower Cretaceous
  polygon(-c(100.5,100.5,66,66),       c(Y1,Y2,Y2,Y1), col = "#BAD25F", lwd = 1) # Upper Cretaceous
  polygon(-c(66,66,56,56),             c(Y1,Y2,Y2,Y1), col = "#F8B77D", lwd = 1) # Paleocene
  polygon(-c(56,56,33.9,33.9),         c(Y1,Y2,Y2,Y1), col = "#FAC18A", lwd = 1) # Eocene
  polygon(-c(33.9,33.9,23.03,23.03),   c(Y1,Y2,Y2,Y1), col = "#FBCC98", lwd = 1) # Oligocene
  polygon(-c(23.03,23.03,5.33,5.33),   c(Y1,Y2,Y2,Y1), col = "#FFED00", lwd = 1) # Miocene
  polygon(-c(5.33,5.33,2.58,2.58),     c(Y1,Y2,Y2,Y1), col = "#FFF7B2", lwd = 1) # Pliocene
  polygon(-c(2.58,2.58,0.0117,0.0117), c(Y1,Y2,Y2,Y1), col = "#FFF1C4", lwd = 1) # Pleistocene
  polygon(-c(0.0117,0.0117,0,0),       c(Y1,Y2,Y2,Y1), col = "#FEF6F2", lwd = 1) # Holocene
}


## Plot the rates through time

colors<-c("chartreuse3","dodgerblue","orange","darkgray")
pdf(file="Diversification dynamics of rutaceae_withNet_arid_temp_time.pdf", height=9, width=6)
par(mfrow=c(3,1), mar=c(2.5,4.2,1,0.5))
age <- 80

# ===============================
# Temperature-dependent diversification
# ===============================
Temperature <- read.table("./data/temperature_px", header=T)
Tm_df <- smooth.spline(Temperature$age, Temperature$temperature)$df
Tm_spline <- sm.spline(Temperature$age, Temperature$temperature, df=Tm_df)
Tm_time <- function(x) predict(Tm_spline, x)

speciation_par1<-0.0298022
speciation_par2<-1.4881466
speciation <- function(x) abs(speciation_par1 + speciation_par2*Tm_time(x))

extinction_par1<-0.02499925
extinction_par2<-1.38299264
extinction <- function(x) abs(extinction_par1 + extinction_par2*Tm_time(x))

net_div <- function(x) {
  nd <- speciation(x) - extinction(x)
  return(nd)
}

plot(age, age, type='n', xaxs="i", ylim=rate_ylim(seq(0, age, length.out=1001)), xlim=c(-age,0), axes=F, ylab='', xlab='', main='', bty='n', las=1, cex.axis=1, cex.lab=0.5)
# Background bands
rect(-66,-0.001,-max(Temperature$age),2, col="whitesmoke", border=NA)
rect(-56,-0.001,-66,2, col="white", border=NA)
rect(-56,-0.001,-33.9,2, col="whitesmoke", border=NA)
rect(-33.9,-0.001,-23.03,2, col="white", border=NA)
rect(-23.03,-0.001,-5.33,2, col="whitesmoke", border=NA)
rect(-5.33,-0.001,-2.58,2, col="white", border=NA)
rect(-2.58,-0.001,0,2, col="whitesmoke", border=NA)

lines(-Temperature$age, speciation(Temperature$age), col=alpha(colors[3],0.7), lwd=2)
lines(-Temperature$age, extinction(Temperature$age), col=alpha(colors[4],0.8), lwd=2, lty="dashed")
lines(-Temperature$age, net_div(Temperature$age), col=alpha(colors[2],0.7), lwd=2, lty="solid")

abline(v=c(-2.58, -5.33, -23.03, -33.9, -56, -66, -max(Temperature$age)), col="black", lty="dotted", lwd=1)
abline(v=c(-66), col="red", lty="dashed", lwd=2)

ticks <- seq(-round(age,-1), 0, by=10)
add_geochrono(0,-1)
axis(side=1, at=ticks, labels=abs(ticks),
     col="black", col.axis="black", las=1,
     cex.axis=1, padj=-1,
	  lwd=1, lwd.ticks=1)

mtext("Time (Ma)", side=1, line=1.5, cex=0.8)
axis(side=2, pretty(rate_ylim(seq(0, age, length.out=1001))), col="black", col.axis="black", las=2, cex.axis=1, hadj=0.7)

mtext(expression(Rates~(Myr^{-1})),
      side=2, line=2.5, cex=0.9)

legend("topright",               # Place the legend in the top-right corner
       inset = c(0.03, 0.0),    # Inset from the right and top edges, respectively
       bty="n", 
       legend = c("Speciation rate","Extinction rate","Net diversification rate"),
       lwd=c(2,2,2),
       col=c(alpha(colors[3],0.7), alpha(colors[4],0.7), alpha(colors[2],0.7)),
       lty=c(1,2,1), 
       cex=1)

mtext("BTempVarDTempVar LIN AICweight = 0.754", side=3, line=-1.5, cex=0.6)
mtext(expression(alpha == 1.488 ~~~ beta == 1.383), 
      side=3, line=-3.5, cex=0.52)
mtext("(a)", side=3, line=0, adj=0, cex=0.9, font=2)
# ===============================
# Arid-dependent diversification
# ===============================
Arid <- read.table("./data/arid_px", header=T)
Tm_df <- smooth.spline(Arid$age, Arid$arid)$df
Tm_spline <- sm.spline(Arid$age, Arid$arid, df=Tm_df)
Tm_time <- function(x) predict(Tm_spline, x)

speciation_par1<-0.2089146
speciation_par2<- -2.0169770
speciation <- function(x) speciation_par1*exp(speciation_par2*Tm_time(x))

extinction_par1<-0.06999046
extinction_par2<-0
extinction <- function(x) extinction_par1*exp(extinction_par2*Tm_time(x))

net_div <- function(x) {
  nd <- speciation(x) - extinction(x)
  return(nd)
}

plot(age, age, type='n', xaxs="i", ylim=rate_ylim(seq(0, age, length.out=1001)), xlim=c(-age,0), axes=F, ylab='', xlab='', main='', bty='n', las=1, cex.axis=1, cex.lab=0.5)
# Background bands
rect(-66,-0.001,-max(Arid$age),2, col="whitesmoke", border=NA)
rect(-56,-0.001,-66,2, col="white", border=NA)
rect(-56,-0.001,-33.9,2, col="whitesmoke", border=NA)
rect(-33.9,-0.001,-23.03,2, col="white", border=NA)
rect(-23.03,-0.001,-5.33,2, col="whitesmoke", border=NA)
rect(-5.33,-0.001,-2.58,2, col="white", border=NA)
rect(-2.58,-0.001,0,2, col="whitesmoke", border=NA)

lines(-Arid$age, speciation(Arid$age), col=alpha(colors[3],0.7), lwd=2)
lines(-Arid$age, extinction(Arid$age), col=alpha(colors[4],0.8), lwd=2, lty="dashed")
lines(-Arid$age, net_div(Arid$age), col=alpha(colors[2],0.7), lwd=2, lty="solid")

abline(v=c(-2.58, -5.33, -23.03, -33.9, -56, -66, -max(Arid$age)), col="black", lty="dotted", lwd=1)
abline(v=c(-66), col="red", lty="dashed", lwd=2)

ticks <- seq(-round(age,-1), 0, by=10)
add_geochrono(0,-1)
axis(side=1, at=ticks, labels=abs(ticks),
     col="black", col.axis="black", las=1,
     cex.axis=1, padj=-1,
	lwd=1, lwd.ticks=1)

mtext("Time (Ma)", side=1, line=1.5, cex=0.8)
axis(side=2, pretty(rate_ylim(seq(0, age, length.out=1001))), col="black", col.axis="black", las=2, cex.axis=1, hadj=0.7)

mtext(expression(Rates~(Myr^{-1})),
      side=2, line=2.5, cex=0.9)

mtext("BAridVarDCST EXPO AICweight = 0.059", side=3, line=-1.5, cex=0.6)
# Add a parameter annotation; more negative line values move it further down
mtext(expression(paste(alpha, " = -2.017 ")), 
      side=3, line=-3.5, cex=0.52)
mtext("(b)", side=3, line=0, adj=0, cex=0.9, font=2)
# ===============================
# Environment-independent diversification
# ===============================
speciation_par1 <- 0.2033663
speciation_par2 <- 0
speciation <- function(x) speciation_par1*exp(speciation_par2*x)

extinction_par1 <- 0.1333501
extinction_par2 <- 0
extinction <- function(x) extinction_par1*exp(extinction_par2*x)

# Net diversification rate
net_div <- function(x) {
  nd <- speciation(x) - extinction(x)
  return(nd)
}

plot(age, age, type='n', xaxs="i", 
     ylim=rate_ylim(seq(0, age, length.out=1001)), 
     xlim=c(-age,0), axes=F, ylab='', xlab='', main='', bty='n', las=1, cex.axis=1, cex.lab=0.5)

# Background bands
rect(-66,-0.001,-age,6.7, col="whitesmoke", border=NA)
rect(-56,-0.001,-66,6.7, col="white", border=NA)
rect(-56,-0.001,-33.9,6.7, col="whitesmoke", border=NA)
rect(-33.9,-0.001,-23.03,6.7, col="white", border=NA)
rect(-23.03,-0.001,-5.33,6.7, col="whitesmoke", border=NA)
rect(-5.33,-0.001,-2.58,6.7, col="white", border=NA)
rect(-2.58,-0.001,0,6.7, col="whitesmoke", border=NA)

# Plot the rate curves
lines(c(seq(-age,0,by=1),0), speciation(c(seq(age,0,by=-1),0)), col=alpha(colors[3], 0.7), lwd=4)
lines(c(seq(-age,0,by=1),0), extinction(c(seq(age,0,by=-1),0)), col=alpha(colors[4], 0.7), lwd=4, lty="dashed")
lines(c(seq(-age,0,by=1),0), net_div(c(seq(age,0,by=-1),0)), col=alpha(colors[2],0.7), lwd=3, lty="solid")

# Geological period boundaries
abline(v=c(-2.58, -5.33, -23.03, -33.9, -56, -66, -age), col="black", lty="dotted", lwd=1)
abline(v=c(-66), col="red", lty="dashed", lwd=2)

# Axes
ticks <- seq(-round(age,-1), 0, by=10)
add_geochrono(0, -0.01)
axis(side=1, at=ticks, labels=abs(ticks),
     col="black", col.axis="black", las=1,
     cex.axis=1, padj=-1,
	  lwd=1, lwd.ticks=1)

mtext("Time (Ma)", side=1, line=1.5, cex=0.8)
axis(side=2, pretty(rate_ylim(seq(0, age, length.out=1001))), col="black", col.axis="black", las=2, cex.axis=1, hadj=0.7)

mtext(expression(Rates~(Myr^{-1})),
      side=2, line=2.5, cex=0.9)

# Model and parameter annotations
mtext("BCSTDCST  AICweight = 0.009", side=3, line=-1.5, cex=0.6)
mtext(expression(alpha ~ "and" ~ beta == 0), 
      side=3, line=-3.5, cex=0.52)
mtext("(c)", side=3, line=0, adj=0, cex=0.9, font=2)
dev.off()


