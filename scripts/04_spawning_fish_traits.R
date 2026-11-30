#Title: Downstream Analyses of Spawning State & Fish Traits
#17 November 2026
#Author: Susanna Q. Keilig

#This script contains the fish trait analyses to assess the:
#Spawning Index (proportion of time fish spend in the Spawning State)
#Residency Index (proportion of time fish spend in the nearshore arrays)
#First and last days a fish is in the Spawning State
#Number of putative spawning sites a fish visited while in the Spawning State

#Required Data:
#min_viterbi.RDS
#min_metadata.RDS
#min_nodes.csv

#Suggested Library:
library(devtools) #for R development
library(dplyr) #manipulating dataframes
library(tidyverse) #dplyr and ggplot synthesis
library(ggplot2) #making pretty plots
library(car) #stats
library(sf)
library(ggpubr) #mostly for QQ plots with CIs
library(emmeans)
library(igraph) #network analysis package
library(VGAM) #for positive negative binomial model

setwd("yourWD")

viterbi <- readRDS("min_viterbi.rds")
metadata <- readRDS("min_metadata.rds")
#setting UNK sex to NA
viterbi <- viterbi |> mutate(SEX = droplevels(na_if(SEX, "UNK")))
metadata <- metadata |> mutate(SEX = droplevels(na_if(SEX, "UNK")))

#SPAWNING INDEX-----------------------------------------------------------------
#What proportion of time do the lake trout spend in the Spawning State?
#Time in spawning state-space / time in entire study period
#Denominator, based on when arrays were in the water:
#'*2018: 1673 hours*
difftime('2018-12-12 10:00:00.00', '2018-10-03 18:00:00.00', units = "hours") 

#'*2019: 1599.5 hours*
difftime('2019-12-09 10:00:00', '2019-10-03 19:30:00', units = "hours") 

#'*2020: 1228 hours*
difftime('2020-12-11 21:00', '2020-10-21 18:00', units = "hours")

#Numerator:
#Only Spawning State positions and calculating per year.
YEARS <- viterbi %>% filter(State=="Spawning") %>% mutate(YEAR = year(time)) 
#'*Switch to Medium/High to see Searching and Traveling Index results!*
vit_2018 <- YEARS %>% filter(YEAR==2018)
vit_2019 <- YEARS %>% filter(YEAR==2019)
vit_2020 <- YEARS %>% filter(YEAR==2020)

#'*2018*
#Hour time bins, if Spawning State within time bin, output can be counted.
bin_hour <- seq(from=as.POSIXct('2018-10-03 18:00:00', tz = "UTC"),
                    to=as.POSIXct('2018-12-12 10:00:00', tz = "UTC"), 
                by='1 hour')

bin_hour_2018 <- vit_2018 %>% 
  mutate(HourInterval = findInterval(vit_2018$time, bin_hour, all.inside=TRUE))

bin_hour_2018 <- bin_hour_2018[!(duplicated(
  bin_hour_2018[, c("ORIG_ID", "HourInterval")])),]
#Only counting one Spawning State position per hour.

SI_2018 <- bin_hour_2018 %>% group_by(ORIG_ID) %>% 
  summarize(HoursSpawn= n()) %>% mutate(SI = HoursSpawn/1673)
#Grouping and dividing by study period hours.

SI_2018 <- merge(SI_2018, metadata, by="ORIG_ID", all =TRUE) 
#So that I can get predicted total length from 2018 specifically.
#Removing superfluous...
SI_2018 <- SI_2018[!is.na(SI_2018$SI),]
SI_2018 <- SI_2018 %>% select(SI, SEX, LENGTH2018) %>% rename (LENGTH = LENGTH2018)

#'*2019*
#Same workflow as 2018.
bin_hour <- seq(from=as.POSIXct('2019-10-03 19:30:00', tz = "UTC"),
                to=as.POSIXct('2019-12-09 10:00:00', tz = "UTC"), by='1 hour')

bin_hour_2019 <- vit_2019 %>% 
  mutate(HourInterval = findInterval(vit_2019$time, bin_hour, all.inside=TRUE))
bin_hour_2019 <- bin_hour_2019[!(duplicated(
  bin_hour_2019[, c("ORIG_ID", "HourInterval")])),]

SI_2019 <- bin_hour_2019 %>% group_by(ORIG_ID) %>% summarize(HoursSpawn= n()) %>% 
  mutate(SI = HoursSpawn/1599.5)

SI_2019 <- merge(SI_2019, metadata, by="ORIG_ID", all =TRUE)
SI_2019 <- SI_2019[!is.na(SI_2019$SI),]
SI_2019 <- SI_2019 %>% select(SI, SEX, LENGTH2019) %>% rename (LENGTH = LENGTH2019)

#'*2020*
bin_hour <- seq(from=as.POSIXct('2020-10-21 18:00', tz = "UTC"),
                to=as.POSIXct('2020-12-11 21:00', tz = "UTC"), by='1 hour')

bin_hour_2020 <- vit_2020 %>% 
  mutate(HourInterval = findInterval(vit_2020$time, bin_hour, all.inside=TRUE))
bin_hour_2020 <- bin_hour_2020[!(duplicated(
  bin_hour_2020[, c("ORIG_ID", "HourInterval")])),]

SI_2020 <- bin_hour_2020 %>% group_by(ORIG_ID) %>% 
  summarize(HoursSpawn= n()) %>% mutate(SI = HoursSpawn/1228)

SI_2020 <- merge(SI_2020, metadata, by="ORIG_ID", all =TRUE)
SI_2020 <- SI_2020[!is.na(SI_2020$SI),]
SI_2020 <- SI_2020 %>% select(SI, SEX, LENGTH2020) %>% rename (LENGTH = LENGTH2020)

#All Spawning Indices together:
SI <- rbind(SI_2018, SI_2019, SI_2020)

#'*MODELING TIME!*
#Tested several kinds of models, but ultimately chose using a log fit.
#Removing NA sex for proper model comparisons via AIC
SI <- SI |> filter(!is.na(SEX))
#Stepwise Forward Selection via AIC:
model_log1 <- lm(log(SI) ~ SEX, data=SI)
model_log2 <- lm(log(SI) ~ LENGTH, data=SI)
AIC(model_log1, model_log2)
model_log3 <- lm(log(SI) ~ SEX + LENGTH, data=SI) 
model_log4 <- lm(log(SI) ~ SEX * LENGTH, data=SI)
AIC(model_log1, model_log2, model_log3, model_log4)
#Model 4 is the best from the original dataset.
summary(model_log4)
plot(model_log4) #Assessing residuals & QQ plots.

#RESIDENCY INDEX----------------------------------------------------------------
#What proportion of time do lake trout spend within the fine-scale arrays?
#Time in array / time in entire study period
#Denominator:
#'*2018: 1673 hours*
difftime('2018-12-12 10:00:00.00', '2018-10-03 18:00:00.00', units = "hours") 
#'*2019: 1599.5 hours*
difftime('2019-12-09 10:00:00', '2019-10-03 19:30:00', units = "hours") 
#'*2020: 1228 hours*
difftime('2020-12-11 21:00', '2020-10-21 18:00', units = "hours")

#Numerator:
#By array...
YEARS <- viterbi %>% mutate(YEAR = year(time)) 
vit_2018 <- YEARS %>% filter(YEAR==2018)
vit_2019 <- YEARS %>% filter(YEAR==2019)
vit_2020 <- YEARS %>% filter(YEAR==2020)

#'*2018*
#Create hour time bins for study period:
bin_hour <- seq(from=as.POSIXct('2018-10-03 18:00:00', tz = "UTC"),
               to=as.POSIXct('2018-12-12 10:00:00', tz = "UTC"), by='hour') 

bin_hour_2018 <- vit_2018 %>% 
  mutate(HourInterval = findInterval(vit_2018$time, bin_hour, all.inside=TRUE))
#Remove duplicates so that they can be counted per transmitter per hour.
bin_hour_2018 <- bin_hour_2018[!(duplicated(
  bin_hour_2018[, c("ORIG_ID", "HourInterval")])),]

RI_2018 <- bin_hour_2018 %>% group_by(ORIG_ID) %>% 
  summarize(HoursPositioned= n()) %>% mutate(RI = HoursPositioned/1673)

RI_2018 <- merge(RI_2018, metadata, by="ORIG_ID", all =TRUE)
RI_2018 <- RI_2018[!is.na(RI_2018$RI),] #removing fish not in my array
RI_2018 <- RI_2018 %>% select(RI, SEX, LENGTH2018) %>% rename (LENGTH = LENGTH2018)

#'*2019*
#Same workflow...
bin_hour <- seq(from=as.POSIXct('2019-10-03 19:30:00', tz = "UTC"),
               to=as.POSIXct('2019-12-09 10:00:00', tz = "UTC"), by='hour')

bin_hour_2019 <- vit_2019 %>% 
  mutate(HourInterval = findInterval(vit_2019$time, bin_hour, all.inside=TRUE))

bin_hour_2019 <- bin_hour_2019[!(duplicated(
  bin_hour_2019[, c("ORIG_ID", "HourInterval")])),]

RI_2019 <- bin_hour_2019 %>% group_by(ORIG_ID) %>% 
  summarize(HoursPositioned= n()) %>% mutate(RI = HoursPositioned/1599.5)

RI_2019 <- merge(RI_2019, metadata, by="ORIG_ID", all =TRUE)
RI_2019 <- RI_2019[!is.na(RI_2019$RI),]
RI_2019 <- RI_2019 %>% select(RI, SEX, LENGTH2019) %>% rename(LENGTH = LENGTH2019)

#'*2020*
bin_hour <- seq(from=as.POSIXct('2020-10-21 18:00', tz = "UTC"),
               to=as.POSIXct('2020-12-11 21:00', tz = "UTC"), by='hour')

bin_hour_2020 <- vit_2020 %>% 
  mutate(HourInterval = findInterval(vit_2020$time, bin_hour, all.inside=TRUE))

bin_hour_2020 <- bin_hour_2020[!(duplicated(
  bin_hour_2020[, c("ORIG_ID", "HourInterval")])),]

RI_2020 <- bin_hour_2020 %>% group_by(ORIG_ID) %>% 
  summarize(HoursPositioned= n()) %>% mutate(RI = HoursPositioned/1228)

RI_2020 <- merge(RI_2020, metadata, by="ORIG_ID", all =TRUE)
RI_2020 <- RI_2020[!is.na(RI_2020$RI),]
RI_2020 <- RI_2020 %>% select(RI, SEX, LENGTH2020) %>% 
  rename(LENGTH = LENGTH2020)

RI <- rbind(RI_2018, RI_2019, RI_2020)

#'*MODELING TIME!*
#Tested several kinds of models, but ultimately chose using a log fit.
#Removing NA sex for proper model comparisons via AIC
RI <- RI |> filter(!is.na(SEX))
#Stepwise Forward Selection via AIC:
model_log1 <- lm(log(RI) ~ SEX, data=RI) #Best Model from Dataset.
model_log2 <- lm(log(RI) ~ LENGTH, data=RI)
AIC(model_log1, model_log2)
model_log3 <- lm(log(RI) ~ SEX + LENGTH, data=RI) #Does not improve enough
model_log4 <- lm(log(RI) ~ SEX * LENGTH, data=RI) #Does not improve enough
AIC(model_log1, model_log2, model_log3, model_log4)
summary(model_log1) 
plot(model_log1)

#FIRST AND LAST DAY SPAWN-------------------------------------------------------
#Day after start of study period in which first spawning state position was seen 
#and totaled minimum 20 positions (~1 hour of Spawning State behavior).
YEARS <- viterbi %>% filter(State=="Spawning") %>% mutate(YEAR = year(time)) 
#'*Switch to Medium/High to see Searching and Traveling Index results!*
vit_2018 <- YEARS %>% filter(YEAR==2018)
vit_2019 <- YEARS %>% filter(YEAR==2019)
vit_2020 <- YEARS %>% filter(YEAR==2020)

#'*2018*
#create day time bins for study period:
bin_day <- seq(from=as.POSIXct('2018-10-03 18:00:00', tz = "UTC"),
                to=as.POSIXct('2018-12-12 10:00:00', tz = "UTC"), by='1 day')

bin_day_2018 <- vit_2018 %>% 
  mutate(DayInterval = findInterval(vit_2018$time, bin_day, all.inside=TRUE))

Day_2018 <- bin_day_2018 %>% group_by(ORIG_ID, DayInterval) %>% 
  filter(n() >=20) %>% ungroup() #minimum of 20

#by Julian day
Day_2018$julian <- yday(Day_2018$time)
Day_2018 <- Day_2018 %>% group_by(ORIG_ID) %>% 
  summarize(FirstDay=min(julian), LastDay=max(julian))

Day_2018 <- merge(Day_2018, metadata, by="ORIG_ID", all =TRUE)
#removing superfluous
Day_2018 <- Day_2018[!is.na(Day_2018$FirstDay),] #removing fish not in my array
Day_2018 <- Day_2018 %>% select(FirstDay, LastDay, SEX, LENGTH2018) %>% 
  rename (LENGTH = LENGTH2018)
Day_2018$YEAR <- as.factor(2018) #including YEAR as factor

#'*2019*
#Same workflow:
bin_day <- seq(from=as.POSIXct('2019-10-03 19:30:00', tz = "UTC"),
               to=as.POSIXct('2019-12-09 10:00:00', tz = "UTC"), by='1 day')

bin_day_2019 <- vit_2019 %>% 
  mutate(DayInterval = findInterval(vit_2019$time, bin_day, all.inside=TRUE))

Day_2019 <- bin_day_2019 %>% group_by(ORIG_ID, DayInterval) %>% 
  filter(n() >=20) %>% ungroup()

Day_2019$julian <- yday(Day_2019$time)
Day_2019 <- Day_2019 %>% group_by(ORIG_ID) %>% 
  summarize(FirstDay=min(julian), LastDay=max(julian))

Day_2019 <- merge(Day_2019, metadata, by="ORIG_ID", all =TRUE)
Day_2019 <- Day_2019[!is.na(Day_2019$FirstDay),]
Day_2019 <- Day_2019 %>% select(FirstDay, LastDay, SEX, LENGTH2019) %>% 
  rename(LENGTH = LENGTH2019)
Day_2019$YEAR <- as.factor(2019) #including YEAR as factor

#'*2020*
bin_day <- seq(from=as.POSIXct('2020-10-21 18:00', tz = "UTC"),
               to=as.POSIXct('2020-12-11 21:00', tz = "UTC"), by='1 day')

bin_day_2020 <- vit_2020 %>% 
  mutate(DayInterval = findInterval(vit_2020$time, bin_day, all.inside=TRUE))

Day_2020 <- bin_day_2020 %>% group_by(ORIG_ID, DayInterval) %>% 
  filter(n() >=20) %>% ungroup()

Day_2020$julian <- yday(Day_2020$time)
Day_2020 <- Day_2020 %>% group_by(ORIG_ID) %>% 
  summarize(FirstDay=min(julian), LastDay=max(julian))

Day_2020 <- merge(Day_2020, metadata, by="ORIG_ID", all =TRUE)
Day_2020 <- Day_2020[!is.na(Day_2020$FirstDay),]
Day_2020 <- Day_2020 %>% select(FirstDay, LastDay, SEX, LENGTH2020) %>% 
  rename(LENGTH = LENGTH2020)
Day_2020$YEAR <- as.factor(2020)

Day <- rbind(Day_2018, Day_2019, Day_2020)
#Removing NA sex for proper model comparison via AIC
Day <- Day |> filter(!is.na(SEX))

#'*MODELING TIME! - FIRST DAY*
#Choosing a simple linear model after assessing residuals and QQ plots.
model1 <- lm(FirstDay ~ SEX, data=Day) #best cov
model2 <- lm(FirstDay ~ YEAR, data=Day) #second cov
model3 <- lm(FirstDay ~ LENGTH, data=Day) #third
AIC(model1, model2, model3)
model4 <- lm(FirstDay ~ SEX + YEAR, data=Day) #improves --> BEST MODEL!
model5 <- lm(FirstDay ~ SEX + LENGTH + YEAR, data=Day) #does not improve enough
model6 <- lm(FirstDay ~ SEX * YEAR, data=Day) #does not improve enough
AIC(model1, model2, model3, model4, model5, model6) #SEX + YEAR
summary(model4) 
#Linear Residuals...
par(mfrow=c(2,2))
plot(model4)
hist(Day$FirstDay)
ggqqplot(resid(model4))
#Let's get stats for 2019 vs. 2020 as 2018 is the reference year!
emmeans(model4, pairwise ~ YEAR)
#Note this does not assess well with minimal dataset.

#'*MODELING TIME! - LAST DAY*
#SIMPLE LINEAR MODEL
model1 <- lm(LastDay ~ SEX, data=Day) #best
model2 <- lm(LastDay ~ YEAR, data=Day) #second
model3 <- lm(LastDay ~ LENGTH, data=Day) #third
model4 <- lm(LastDay ~ SEX + YEAR, data=Day) #does not improve enough
AIC(model1, model2, model3, model4) #SEX only!
summary(model1) #no significance!
par(mfrow=c(2,2))
plot(model1)
hist(Day$LastDay)
ggqqplot(resid(model1))
#Note this does not assess well with minimal dataset.

#Grabbing overall Spawning State interval for males and females:
Day <- Day %>% mutate(Interval = LastDay-FirstDay)
nozero <- Day %>% filter(Interval > 0)
fem <- nozero |> filter(SEX=="F")
mal <- nozero |> filter(SEX=="M")

#NUMBER OF SPAWNING SITES VISITED-----------------------------------------------
#Viterbi-decoded positions were reduced to one position per individual per hour
#and then a point density tool was used in ArcGIS Pro to define areas with
#greatest levels of Spawning State position density. The areas of highest
#density were extracted and are considered "nodes" in the below analysis. This
#minimally reproducible dataset only contains 8 nodes.

#'*Load in Nodes*
nodes <- read.csv("min_nodes.csv")

#'*Formatting Positions to Associate with Nodes*
#Only positions affiliated with the Spawning State matter.
allspawn <- viterbi %>% filter(State=="Spawning") %>% mutate(YEAR = year(time)) 

#Convert positions and nodes to spatial objects:
pos_sf <- st_as_sf(allspawn, coords = c("x", "y"), crs = 32617)
nodes_sf <- st_as_sf(nodes, coords = c("x", "y"), crs = 32617)

#Assigning each position to it's nearest node"
nearest_idx <- st_nearest_feature(pos_sf, nodes_sf)
pos_sf$node_id <- nodes_sf$node_id[nearest_idx]

#BUT only if within a buffer zone. So calculating distance...
nearest_dist <- st_distance(pos_sf, nodes_sf[nearest_idx, ], by_element = TRUE)
pos_sf$dist_to_node <- as.numeric(nearest_dist)
#and setting a max limit
max_dist <- 50 #in meters. 
pos_sf$node_id[pos_sf$dist_to_node > max_dist] <- NA
#if the distance is greater than 50m = assign NA

#Back to dataframes...
pos_df <- pos_sf |>
  st_drop_geometry() |>
  arrange(ORIG_ID, time)

#How many positions per node? Not many for this minimal dataset...
table(pos_df$node_id, useNA = "ifany")

pos_df <- pos_df %>% filter(!is.na(node_id)) 
#removing NAs due to out of max distance
summary(pos_df$dist_to_node) #Most positions within buffer zone are within ~20m.

#'*How Many Spawning Sites do Individuals Visit While in Spawning State?*
#Have to consider all years separately and then bind together...
#'*2018*
aggsvisited2018 <- pos_df %>% filter(YEAR=="2018") %>% 
  select(ORIG_ID, node_id, SEX, LENGTH)
#This will remove counts for fish that go back and forth to same sites.
aggsvisited2018 <- aggsvisited2018 %>% distinct() 
aggsvisited2018 <- aggsvisited2018 %>% group_by(ORIG_ID) %>% 
  mutate(AggsVisited=n()) %>%
  ungroup() %>% select(-node_id) %>% distinct()

#'*2019*
aggsvisited2019 <- pos_df %>% filter(YEAR=="2019") %>% 
  select(ORIG_ID, node_id, SEX, LENGTH)
aggsvisited2019 <- aggsvisited2019 %>% distinct() 
aggsvisited2019 <- aggsvisited2019 %>% group_by(ORIG_ID) %>% 
  mutate(AggsVisited=n()) %>%
  ungroup() %>% select(-node_id) %>% distinct()

#'*2020*
aggsvisited2020 <- pos_df %>% filter(YEAR=="2020") %>% 
  select(ORIG_ID, node_id, SEX, LENGTH)
aggsvisited2020 <- aggsvisited2020 %>% distinct() 
aggsvisited2020 <- aggsvisited2020 %>% group_by(ORIG_ID) %>% 
  mutate(AggsVisited=n()) %>%
  ungroup() %>% select(-node_id) %>% distinct()

aggsvisited <- rbind(aggsvisited2018, aggsvisited2019, aggsvisited2020)

#'*MODELING TIME!*
#VGAM Package - negative binomial helpful for count data when mean is not equal 
#to variance (over dispersion).
#Can't treat as continuous data (zero truncated negative binomial) and then use 
#AIC to compare and no natural zero in my count and it is a count.
#Removing NA sex from dataset for proper AIC comparison
aggsvisited <- aggsvisited |> filter(!is.na(SEX))
model1 <- vglm(AggsVisited ~ SEX, family = posnegbinomial(), data = aggsvisited)
model2 <- vglm(AggsVisited ~ LENGTH, family = posnegbinomial(), data = aggsvisited)
model3 <- vglm(AggsVisited ~ SEX + LENGTH, family = posnegbinomial(), data = aggsvisited)
model4 <- vglm(AggsVisited ~ SEX * LENGTH, family = posnegbinomial(), data = aggsvisited)
#Quirk of VGAM - can't do simple AIC() function with multiple models at a time
AIC(model1)
AIC(model2)
AIC(model3) #best model
AIC(model4)
summary(model3) #sex + length

#Residuals And Such:
par(mfrow=c(2,2))
plot(model3)

