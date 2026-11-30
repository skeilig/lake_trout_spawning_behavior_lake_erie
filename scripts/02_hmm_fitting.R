#Title: HMM Fitting
#17 November 2026
#Author: Susanna Q. Keilig

#This script contains the steps to fit null 2- and 3-state hidden Markov
#models (HMMs) and assess them. Then we tested our abiotic covariates using a
#stepwise forward procedure until we selected our final model. Due to 
#collinearity between Julian Day, water temperature, and photoperiod, these 
#variables were assessed in separate models. We then applied the Viterbi 
#algorithm for future analyses and to view spatial distribution of behavioral 
#states.

#Note that model fitting can be computationally intensive and computers that
#have better parallel processing seem to run model fitting faster.

#Required Data:
#min_prepdata.RDS

#Optional to Save Computation Time:
#min_BASE3STATE.RDS
#min_full_final.RDS

#Output:
#min_viterbi.RDS

#Suggested Library:
library(devtools) #for R development
library(dplyr) #manipulating dataframes
library(tidyverse) #dplyr and ggplot synthesis
library(ggplot2) #making pretty plots
library(momentuHMM) #HMM package

setwd("yourWD")

#Taking a Look------------------------------------------------------------------
PREPDATA <- read_rds("min_prepdata.rds")

#When we add in covariates, they will need to be standardized. Getting means
#and SDs here for easy access later:
mean(PREPDATA$mean_temp) #9.743564
sd(PREPDATA$mean_temp) #3.298196

mean(PREPDATA$CLD_CVR) #61.29853
sd(PREPDATA$CLD_CVR) #43.93936

mean(PREPDATA$B_WaterSpd) #0.05701555
sd(PREPDATA$B_WaterSpd) #0.03245801

mean(PREPDATA$WSPD) #3.748313
sd(PREPDATA$WSPD) #2.011727

mean(PREPDATA$photoperiod) #10.02905
sd(PREPDATA$photoperiod) #0.4683503

mean(PREPDATA$julian) #314.0032
sd(PREPDATA$julian) #12.16114

#Visualizing Step Lengths & Turning Angles
par(mfrow= c(1, 2))
hist(PREPDATA$step, 100, main = "", xlab = "step length (m)") 
#Some fast swim speeds in there but nothing abnormal. Most less than 20 m in
#3 minute time interval. Biggest step is 143 meters/3 minutes = 0.79 m/s.
#Looks like it will fit in a Gamma Distribution well.
hist(PREPDATA$angle, 100, main = "", xlab = "turning angle")
#Clearly centered around zero and looks like it will fit a Von Mises.

#To fit the model we have to pick our own starting values, so worth taking a 
#look at the data to consider what is reasonable:
summary(PREPDATA$step)
summary(PREPDATA$angle)

#Fitting Base 2-State Model-----------------------------------------------------
PREPDATA <- PREPDATA %>% arrange(ID, time) #Always make sure data is arranged.
#Define States:
stateNames <- c("spawning", "transiting") #Could simply name State 1 and State 2
nbState <- length(stateNames)
#state 1 = spawning (staying in one spot)
#state 2 = transiting (fast, directed movement)
#Define Distributions:
dist <- list(step = "gamma", angle = "vm")

#'*Starting values - 2-State Model 1*
#Choosing reasonable starting values and testing different values allows for
#proper model convergence:
mu0 <- c(1, 40) #mean step length per state
sigma0 <- c(1, 10)  #sd of step length per state
kappa0 <- c(0.5, 10)  #angle concentration per state, high = straight movement
angleMean0 <- c(0, 0) #mean angles per state (must be between -pi and pi)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))

base_2_mod1 <- fitHMM(data = PREPDATA,
               nbStates = nbState,
               dist = dist,
               Par0 = Par0,
               stateNames = stateNames,
               estAngleMean = list(angle = TRUE)) 
#estAngleMean = list(angle=TRUE) allows for the mean angle to not be zero.
#By allowing nonzero mean turning angles, the model can capture:
#Consistent directional biases (e.g., looping), asymmetric turning patterns and 
#better separate the behavioral states based on path tortuosity.

#Plot State-Dependent Distributions & Quick Summary:
plot(base_2_mod1, ask = FALSE, plotTracks = FALSE) 
#Quick look at distribution to assess.
print(base_2_mod1) #Value of the maximum log-likelihood: -25016.11
#step lengths: 7.62 for spawning, 57.2 for transiting
#angle concentration: 0.82 for spawning, 4.56 for transiting

#'*Starting Values - 2-State Model 2*
#Testing parameter estimate stability by setting values closer to one another. 
mu0 <- c(10, 30)
sigma0 <- c(5, 10)
kappa0 <- c(5, 10)
angleMean0 <- c(0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))
base_2_mod2 <- fitHMM(data = PREPDATA,
                      nbStates = nbState,
                      dist = dist,
                      Par0 = Par0,
                      stateNames = stateNames,
                      estAngleMean = list(angle = TRUE))

#Plot State-Dependent Distributions & Quick Summary:
plot(base_2_mod2, ask = FALSE, plotTracks = FALSE)
print(base_2_mod2) #Value of the maximum log-likelihood: -25016.11 (the same!)
AIC(base_2_mod1, base_2_mod2) #The same.

#'*Starting Values - 2-State Model 3*
#Here, we will make the starting values of the two behavioral states far from 
#one another to, once again, see how the model converges.
mu0 <- c(1, 100)
sigma0 <- c(1, 50) 
kappa0 <- c(1, 50)
angleMean0 <- c(0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))
base_2_mod3 <- fitHMM(data = PREPDATA,
                      nbStates = nbState,
                      dist = dist,
                      Par0 = Par0,
                      stateNames = stateNames,
                      estAngleMean = list(angle = TRUE))

#Plot State-Dependent Distributions & Quick Summary:
plot(base_2_mod3, ask = FALSE, plotTracks = FALSE)
print(base_2_mod3) 
#Value of the maximum log-likelihood: -25016.11 again.
AIC(base_2_mod1, base_2_mod2, base_2_mod3)
#They all end up in the same place = parameter choice is stable.
plotPR(base_2_mod1)
#Model residuals and QQ plot are appropriate, but worth scoping out the value of
#a 3- or even 4- state HMM. 
#Recommended reading for decision making: Pohle et al. (2017).

#Fitting Base 3-State Model-----------------------------------------------------
#Using similar approach to 2-state model fitting, but with 3 possible states.
PREPDATA <- PREPDATA %>% arrange(ID, time)
#Define States:
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
#state 1 = spawning (slower, staying in one spot)
#state 2 = searching (in between with tortuosity)
#state 3 = transiting (fast, directed movement)
#Define Distributions:
dist <- list(step = "gamma", angle = "vm")
#'*Starting values - 3-State Model 1*
mu0 <- c(1, 10, 40)
sigma0 <- c(1, 5, 10)
kappa0 <- c(0.5, 2, 10)
angleMean0 <- c(0, 0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))

base_3_mod1 <- fitHMM(data = PREPDATA,
                     nbStates = nbState,
                     dist = dist,
                     Par0 = Par0,
                     stateNames = stateNames,
                     estAngleMean = list(angle = TRUE)) #allows for the mean to not be zero

#Plot State-Dependent Distributions & Quick Summary:
plot(base_3_mod1, ask = FALSE, plotTracks = FALSE) #quick look at distribution
print(base_3_mod1) #Value of the maximum log-likelihood: -24132.68 
#step lengths: 6.07, 35.6, 77.9
#angle concentration: 0.72, 2.85, 9.37

#'*Starting Values - 3-State Model 2*
#Testing parameter estimate stability by setting values closer to one another. 
mu0 <- c(5, 15, 30)
sigma0 <- c(3, 5, 10)
kappa0 <- c(3, 5, 10)
angleMean0 <- c(0, 0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))
base_3_mod2 <- fitHMM(data = PREPDATA,
                      nbStates = nbState,
                      dist = dist,
                      Par0 = Par0,
                      stateNames = stateNames,
                      estAngleMean = list(angle = TRUE))

#Plot State-Dependent Distributions & Quick Summary:
plot(base_3_mod2, ask = FALSE, plotTracks = FALSE) #quick look at distribution
print(base_3_mod2) #Value of the maximum log-likelihood: -24134.89
#step lengths: ever so slightly different.
#angle concentration: ever so slightly different.

#'*Starting Values - 3-State Model 3*
#Here, we will make the starting values of the three behavioral states far from 
#one another to, once again, see how the model converges.
mu0 <- c(1, 50, 140)
sigma0 <- c(1, 10, 25)
kappa0 <- c(1, 10, 25)
angleMean0 <- c(0, 0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))
base_3_mod3 <- fitHMM(data = PREPDATA,
                      nbStates = nbState,
                      dist = dist,
                      Par0 = Par0,
                      stateNames = stateNames,
                      estAngleMean = list(angle = TRUE))

#Plot State-Dependent Distributions & Quick Summary:
plot(base_3_mod3, ask = FALSE, plotTracks = FALSE)
print(base_3_mod3) 
#Value of the maximum log-likelihood: -24132.68 again.
#And same values as before.
AIC(base_3_mod1, base_3_mod2, base_3_mod3)
#They all end up in the same general place = parameter choice is stable.
#Using starting values from base_3_mod1.
plotPR(base_3_mod1)
#Model residuals and QQ plot are better than with the 2-state model.

#For my full analysis I explored several other starting parameters until I
#selected the best for model convergence, using the same workflow. I also
#tested a 4-state model using the same workflow. 

#For sake of computation with this minimally reproducible dataset, we will move 
#foward with our 3-state model and same starting parameters used with entire
#dataset:
PREPDATA <- PREPDATA %>% arrange(ID, time)
#'*Define states*
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
#'*Distributions*
dist <- list(step = "gamma", angle = "vm")
#'*Starting values*
mu0 <- c(1, 10, 40)
sigma0 <- c(1, 5, 10)
kappa0 <- c(0.5, 2, 10)
angleMean0 <- c(0, 0, 0)
Par0 <- list(
  step = c(mu0, sigma0),
  angle = c(angleMean0, kappa0))
BASE3STATE <- fitHMM(data = PREPDATA,
                           nbStates = nbState,
                           dist = dist,
                           Par0 = Par0,
                           stateNames = stateNames,
                           estAngleMean = list(angle = TRUE),
                           retryFits = 25) 
#retryFits tells the function to re-fit the model using randomly jittered
#parameter values. I chose a 25 times of this re-optimization.
#Recommend saving as this will probably take 30 minutes to an hour.

#Testing Single Covariates------------------------------------------------------
#Now that we have a base 3-state model, we can see which covariates improve it.
#We will use AIC to assess variables using stepwise forward selection.
#'formula' is for transition probabilities (i.e. the state process) which is
#how covariates drive probability of switching states.

#Setting up the model terms...
PREPDATA <- PREPDATA %>% arrange(ID, time)
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
dist <- list(step = "gamma", angle = "vm")

#'*As a For Loop*
#Circular variables added as such.
formulas <- list(
  formula1 = ~cosinor(solartime, period = 24),
  
  formula2 = ~julian, #not circular because just a short study period 
  
  formula3 = ~cosinor(phase, period = 1),
  
  formula4 = ~CLD_CVR,
  
  formula5 = ~B_WaterSpd,
  
  formula6 = ~WSPD,
  
  formula7 = ~YEAR) #note year is a factor.

models <- vector("list", length(formulas))
names(models) <- paste0("MODEL", seq_along(formulas))

for (i in seq_along(formulas)) {
  
  this_formula <- formulas[[i]]
  model_name   <- names(models)[i]  # "MODEL1", "MODEL2", ...
  
  message("Fitting ", model_name, " ...")
  
  #Initial parameters - pulling from base 3-state model!
  Par0_cov <- getPar0(
    model = BASE3STATE,
    formula = this_formula,
    estAngleMean = list(angle = TRUE))
  
  #Fit HMM
  fit <- fitHMM(
    data = PREPDATA,
    nbStates = nbState,
    dist = dist,
    Par0 = Par0_cov$Par,
    beta0 = Par0_cov$beta,
    formula = this_formula,
    stateNames = stateNames,
    estAngleMean = list(angle = TRUE),
    control = list(maxit = 300, trace = 1)) 
  
  #Store model
  models[[i]] <- fit
  
  #Save file
  saveRDS(fit, paste0(model_name, ".rds")) #saves them automatically in your wd.
}

#'*AIC*
#Load in the models from your wd and inspect via AIC:
time <- read_rds("MODEL1.rds")
julian <- read_rds("MODEL2.rds")
phase <- read_rds("MODEL3.rds")
cloud <- read_rds("MODEL4.rds")
water <- read_rds("MODEL5.rds")
wind <- read_rds("MODEL6.rds")
year <- read_rds("MODEL7.rds")
#Can remove from your wd after inspection if you want! Saving automatically 
#as running for loop can be computationally expensive.
AIC(BASE3STATE, time, julian, phase, cloud, water, wind, year)
#Note these values do not reflect those from full dataset.

#Ranking from full dataset:
#Time of Day 901043.6
#Julian Day 901114.9
#Lunar Phase 901126.2
#Array Year 901133.1
#Water Speed 901164.9
#Wind Speed 901172.5
#Cloud Cover 901221.7
#Base = 901304.9

#Testing Multiple Covariates----------------------------------------------------
#Adding variables one at a time, starting with time of day, which was the best
#performing, to test using AIC and stepwise forward selection.
#Note that these models will override old with for loop.
PREPDATA <- PREPDATA %>% arrange(ID, time)
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
dist <- list(step = "gamma", angle = "vm")

#'*As a For Loop*
#Standardizing variables as they are added in via means and sds.
formulas <- list(
  formula1 = ~cosinor(solartime, period = 24), #technically don't need to rerun
  
  formula2 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114),
  
  formula3 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1),
  
  formula4 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR,
  
  formula5 = ~~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801),
  
  formula6 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727),
  
  formula7 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727) +
    I((CLD_CVR-61.29853)/43.93936))

models <- vector("list", length(formulas))
names(models) <- paste0("MODEL", seq_along(formulas))

for (i in seq_along(formulas)) {
  
  this_formula <- formulas[[i]]
  model_name   <- names(models)[i]  # "MODEL1", "MODEL2", ...
  
  message("Fitting ", model_name, " ...")
  
  #Initial parameters
  Par0_cov <- getPar0(
    model = BASE3STATE,
    formula = this_formula,
    estAngleMean = list(angle = TRUE))
  
  #Fit HMM
  fit <- fitHMM(
    data = PREPDATA,
    nbStates = nbState,
    dist = dist,
    Par0 = Par0_cov$Par,
    beta0 = Par0_cov$beta,
    formula = this_formula,
    stateNames = stateNames,
    estAngleMean = list(angle = TRUE),
    control = list(maxit = 300, trace = 1))
  
  #Store model
  models[[i]] <- fit
  
  #Save file
  saveRDS(fit, paste0(model_name, ".rds")) #overriding old! 
}

#'*AIC*
#Model 1 = simplest with just time
#Model 7 = most complex additive
#Load them in...
MODEL1 <- read_rds("MODEL1.rds")
MODEL2 <- read_rds("MODEL2.rds")
MODEL3 <- read_rds("MODEL3.rds")
MODEL4 <- read_rds("MODEL4.rds")
MODEL5 <- read_rds("MODEL5.rds")
MODEL6 <- read_rds("MODEL6.rds")
MODEL7 <- read_rds("MODEL7.rds")

AIC(BASE3STATE, MODEL1, MODEL2, MODEL3, MODEL4, MODEL5, MODEL6, MODEL7)
#Note these values do not reflect those from full dataset.

#From full dataset:
#BASE3STATE = 901304.9
#MODEL1 = TIME 901043.6
#MODEL2 = TIME + JULIAN 900870.9
#MODEL3 = TIME + JULIAN + PHASE 900724.8
#MODEL4 = TIME + JULIAN + PHASE + YEAR 900556.9
#MODEL5 = TIME + JULIAN + PHASE + YEAR + WATER 900412.8
#MODEL6 = TIME + JULIAN + PHASE + YEAR + WATER + WIND 900374.9
#MODEL7 = TIME + JULIAN + PHASE + YEAR + WATER + WIND + CLOUD 900365.7

#The model with the most covariates (MODEL7) did the best.

#Testing Interactions-----------------------------------------------------------
#Only testing light-affiliated interactions (time of day, lunar phase, clouds).
#Adding in a stepwise forward manner, starting with possible 2-way interactions
#and then possible 3-way interaction.
PREPDATA <- PREPDATA %>% arrange(ID, time)
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
dist <- list(step = "gamma", angle = "vm")

#'*As a For Loop*
#This will once again override some previous models...
formulas <- list(
  formula1 =  ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727) +
    I((CLD_CVR-61.29853)/43.93936) +
    cosinor(solartime, period = 24):cosinor(phase, period = 1),
  
  formula2 =  ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727) +
    I((CLD_CVR-61.29853)/43.93936) +
    cosinor(solartime, period = 24):I((CLD_CVR-60.30855)/44.14733),
  
  formula3 = ~cosinor(solartime, period = 24) + 
    I((julian-314.0032)/12.16114) + 
    cosinor(phase, period = 1) + 
    YEAR +
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727) +
    I((CLD_CVR-61.29853)/43.93936) +
    cosinor(phase, period = 1):I((CLD_CVR-60.30855)/44.14733),
  
  formula4 = ~I((julian-314.0032)/12.16114) + 
    YEAR + 
    I((B_WaterSpd-0.05701555)/0.03245801) + 
    I((WSPD-3.748313)/2.011727) + 
    cosinor(solartime, period = 24) *
    cosinor(phase, period = 1) *
    I((CLD_CVR-61.29853)/43.93936))

models <- vector("list", length(formulas))
names(models) <- paste0("MODEL", seq_along(formulas))

for (i in seq_along(formulas)) {
  
  this_formula <- formulas[[i]]
  model_name   <- names(models)[i]  # "MODEL1", "MODEL2", ...
  
  message("Fitting ", model_name, " ...")
  
  #Initial parameters
  Par0_cov <- getPar0(
    model = BASE3STATE,
    formula = this_formula,
    estAngleMean = list(angle = TRUE))
  
  #Fit HMM
  fit <- fitHMM(
    data = PREPDATA,
    nbStates = nbState,
    dist = dist,
    Par0 = Par0_cov$Par,
    beta0 = Par0_cov$beta,
    formula = this_formula,
    stateNames = stateNames,
    estAngleMean = list(angle = TRUE),
    control = list(maxit = 300, trace = 1)) 
  
  #Store model
  models[[i]] <- fit
  
  #Save file
  saveRDS(fit, paste0(model_name, ".rds")) #overriding some previous
}

#'*AIC*
MODEL1 <- read_rds("MODEL1.rds")
MODEL2 <- read_rds("MODEL2.rds")
MODEL3 <- read_rds("MODEL3.rds")
MODEL4 <- read_rds("MODEL4.rds")
#And including MODEL7 in AIC comparison from previous for loop...
AIC(BASE3STATE, MODEL1, MODEL2, MODEL3, MODEL4, MODEL7)
#Note these values do not reflect those from full dataset.

#From full dataset:
#MODEL2 - time:cloud 900356.5
#MODEL3 - cloud:phase 900360.8
#MODEL7 - best additive model from before 900365.7
#MODEL4 - time:cloud:phase 900365.8
#MODEL1 - time:phase 900376.6
#BASE 901304.9

#Interestingly the three-way interaction did not improve and time x lunar phase
#did not improve either. Next we'll see if having both time x cloud cover and
#time x lunar phase improves (2 two-way interactions)...

#Fitting the Final Model--------------------------------------------------------
#Spoiler alert - this is the best performing model based on AIC, so saving
#with retryFits = 10 for optimization. This takes a long time!
PREPDATA <- PREPDATA %>% arrange(ID, time)
#'*Define states*
stateNames <- c("spawning", "searching", "transiting")
nbState <- length(stateNames)
#'*Distributions*
dist <- list(step = "gamma", angle = "vm")

formula <- ~cosinor(solartime, period = 24) + 
  I((julian-314.0032)/12.16114) + 
  cosinor(phase, period = 1) + 
  YEAR +
  I((B_WaterSpd-0.05701555)/0.03245801) + 
  I((WSPD-3.748313)/2.011727) +
  I((CLD_CVR-61.29853)/43.93936) +
  cosinor(phase, period = 1):I((CLD_CVR-61.29853)/43.93936) + 
  cosinor(solartime, period = 24):I((CLD_CVR-61.29853)/43.93936)

Par0_cov <- getPar0(model = BASE3STATE, formula = formula, 
                    estAngleMean = list(angle = TRUE))

full_final <- fitHMM(
  data = PREPDATA,
  nbStates = nbState,
  dist = dist,
  Par0 = Par0_cov$Par,
  beta0 = Par0_cov$beta,
  formula = formula,
  stateNames = stateNames,
  estAngleMean = list(angle = TRUE),
  control = list(maxit = 300, trace = 1),
  retryFits=10) #when doing final model, use retryFits=10 for optimization!

#Probably worth saving as that took a long time...
saveRDS(full_final, "min_full_final.rds")

#'*AIC*
#Compare this final model with previous best model (MODEL2)
AIC(BASE3STATE, MODEL2, full_final)
#Note these values do not reflect those from full dataset.

#From full dataset:
#full_final - additive with time:cloud + lunar:cloud 900341.4 (final model!)
#MODEL2 - additive with time:cloud 900356.5
#BASE 901304.9

#Can replace Julian Day with photoperiod or water temperature to assess those
#variables more directly.

#Saving & Assessing Final Models------------------------------------------------
#'*Stationary Plots*
my_colors <- c("#F6C141", "#4EB265", "#1965B0")
plotStationary(full_final, plotCI = TRUE, col=my_colors)
#Note that continuous variables are held at their mean value so it is worth
#specifying circular variables and factors.

#How to Save:
statplot <- plotStationary(full_final, plotCI = TRUE, return = TRUE, 
                           col=my_colors, 
                           covs = data.frame(solartime=24, 
                                             phase=0.5, 
                                             YEAR="2019"))
#Holding data at midnight, under a full moon, and in the 2019 array.
#Can alternatively hold cloud cover at different values to assess interactions
#between light-affiliated variables.
#return = TRUE for saving!

#Final Summary Statistics:
print(full_final) 

#'*Viterbi Algorithm*
#Viterbi() alogrithm helps us determine most likely sequence of states based on 
#our fit model.
full_final_vit <- viterbi(full_final)
table(full_final_vit) #how many locations in each state do we have?
#add column for the viterbi sequence and state probabilities
VITERBI <- PREPDATA
VITERBI$State <- factor(
  full_final_vit,
  levels = c(3, 2, 1),
  labels = c("Transiting", "Searching", "Spawning"))

VITERBI <- VITERBI %>%
  mutate(State = factor(State, 
                        levels = c("Transiting", "Searching", "Spawning"))) %>% 
  arrange(State)

saveRDS(VITERBI, "min_viterbi.rds") #final dataset for future analyses

#'*Assessing Maps*
#Looking at just one year at a time...
just2018 <- VITERBI %>% filter(YEAR=="2018")
just2019 <- VITERBI %>% filter(YEAR=="2019")
just2020 <- VITERBI %>% filter(YEAR=="2020")

ggplot(just2018, aes(x, y, col = State)) +
  geom_point(size = 0.5) +
  coord_equal() +
  scale_color_manual(values = c("#56B4E9", "lightgreen", "#E69F00"))

ggplot(just2019, aes(x, y, col = State)) +
  geom_point(size = 0.5) +
  coord_equal() +
  scale_color_manual(values = c("#56B4E9", "lightgreen", "#E69F00"))

ggplot(just2020, aes(x, y, col = State)) +
  geom_point(size = 0.5) +
  coord_equal() +
  scale_color_manual(values = c("#56B4E9", "lightgreen", "#E69F00"))

#'*Note on Individual Variation*
#Random effects are still pretty tricky with HMMs, though a recent development
#with the package hmmTMB now better allows for individual variation inspection. 
#In my case, to assess that the patterns we were seeing were not driven by just 
#a few individuals, we repeated this process with groups of ~10-20 lake trout
#to see if stationary plot results remained stable. 