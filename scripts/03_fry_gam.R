#Title: Assessing Fry Presence and Spawning State Position Density
#17 November 2026
#Author: Susanna Q. Keilig

#This script contains the binomial generalized additive model used to
#assess whether fry presence or absence corresponds with relative Spawning State
#position density.

#Required Data:
#min_fry_traps.rds

#Suggested Library:
library(DHARMa) #better residual diagnostics for binomial
library(mgcViz)
library(devtools) #for R development
library(dplyr) #manipulating dataframes
library(tidyverse) #dplyr and ggplot synthesis
library(readr) #reading in files
library(ggplot2) #making pretty plots
library(mgcv) #for GAMs!

setwd("yourWD")

fry_traps <- read_rds("min_fry_traps.rds")
#This file contains sampling sites and whether or not a fry was captured there. 
#At each site is an affiliated Spawning State position density which was 
#obtained in ArcGIS Pro using the Point Density tool. Year of sampling is also
#included. Note this is a minimally reproducible dataset.

#Model Building & Selection-----------------------------------------------------
#Using a binomial as it is presence/absence data. Including location (x, y) as
#a two-dimensional smooth to account for potential spatial structure of the data
#and also testing whether sampling year as either a fixed or random effect 
#improves the model via AIC.

#Starting Simple:
gam_presence1 <- gam(
  Fry_Presence ~ s(SpawnDensity) + s(x,y),
  family = binomial,
  method = "REML",
  data = fry_traps)

#Year as a Fixed Effect:
gam_presence2 <- gam(
  Fry_Presence ~ s(SpawnDensity) + s(x,y) + Year,
  #no s() for Year because it is a categorical variable
  family = binomial,
  method = "REML",
  data = fry_traps)

#Year as a Random Effect:
gam_presence3 <- gam(
  Fry_Presence ~ s(SpawnDensity) + s(x,y) + s(Year, bs ="re"),
  #s() for Year because "re" has it know it's a categorical random effect
  family = binomial,
  method = "REML",
  data = fry_traps)

AIC(gam_presence1, gam_presence2, gam_presence3) 
#With full dataset, gam_presence1 and gam_presence3 have same AIC.
#Choosing simplest model.

#Model Assessment---------------------------------------------------------------
plot(gam_presence1, 
     residuals = TRUE, #show partial residuals 
     pages = 1, #both plots one page
     all.terms = TRUE, #including non-s() terms
     seWithMean = TRUE, 
     #allows for intercept uncertainty along with smooth uncertainty
     cex = 3, #point size
     scheme = 2, #heatmap
     trans = plogis, 
     #for my logit transformation from log-odds so it's now 0-1 probability
     shift = coef(gam_presence1)[1]) #incorporates the intercept

summary(gam_presence1)
#Notes from full dataset:
#Spawning Density predicts Fry Presence (p is sig).
#link = logit transformation so summary in log-odds scale.
#edf = effective degrees of freedom = how complex smooth is with 
#1 = straight line = Spawning Density essentially linear
#Spatial smooth is not significant (p) which means (in simple terms) that the 
#spatial clustering we have is related to the Spawning Density rather than an 
#unexplained spatial pattern

#Plotting Residuals & QQ Plots:
par(mfrow=c(2,2))
gam.check(gam_presence1, pages=1)
#k = 9 for Spawn Density and 29 for x/y
#p-values test for if residuals are randomly distributed
#in which smaller p means they are NOT randomly distributed, 
#often due to not enough k.
#QQ and residuals are fine given dataset.

#Residual Diagnostics from DHARMa Package
#Particularly useful for binomial GAMs...
#Simulate 1,000 datasets from my fitted GAM
sim_res <- simulateResiduals(fittedModel = gam_presence1, n =1000)
#Look at the diagnostic plots
plot(sim_res)
#Both look great! QQ plot fairly straight and residuals vs. predicted have no
#significant problems.
testDispersion(sim_res)
testZeroInflation(sim_res)
#Non-significant p-values indicate the model captures data variance and zero
#count appropriately.