#Title: Data Preparation
#17 November 2026
#Author: Susanna Q. Keilig

#This script contains the steps used to prepare lake trout position data for the
#hidden Markov model (HMM) fitting. First steps involved decisions regarding
#splitting and defining tracks and how to deal with time gaps in positions. Next
#position data was interpolated using a continuous time-correlated random walk
#(CTCRW). Associated abiotic and fish trait variables were then collated in so 
#that each position had temporally-relevant data. Step lengths and turning
#angles between positions were then calculated and the dataset was restructured 
#to work with the momentuHMM package. Variables were also checked for
#collinearity.

#Required Data:
#min_positions.RDS
#min_covariates.RDS
#min_metadata.RDS

#Output:
#min_prepdata.RDS

#Suggested Library:
library(devtools) #for R development
library(dplyr) #manipulating dataframes
library(tidyverse) #dplyr and ggplot synthesis
library(lubridate) #dealing with time
library(ggplot2) #making pretty plots
library(momentuHMM) #HMM model prep and fitting
library(sf) #working with spatial data
library(GGally) #for correlation matrix plot

setwd("yourWD")

#Load in Position Data & Convert to UTM-----------------------------------------
#Note that this is a minimally reproducible dataset and positions have already
#been filtered to remove positions of high HPE.
positions <- read_rds("min_positions.rds")
positions %>% count(TRANSMITTER) #5275 positions from 6 unique individuals

#Better to work in UTM because it is more accurate at the fine-scale at this lat
df_sf <- st_as_sf(positions, coords = c("LON", "LAT"), crs = 4326) 
#WGS84 original positions
#Transform to UTM zone 17N
df_utm <- st_transform(df_sf, crs = 32617)
#Extract coordinates as x, y because that works best for momentuHMM package
coords <- st_coordinates(df_utm)
positions$x <- coords[, "X"] 
positions$y <- coords[, "Y"]

#momenuHMM also prefers ID and time as column labels
positions <- positions %>% rename(ID = TRANSMITTER, time = DATETIME) %>% 
  select(-LAT, -LON)

#Split Tracks & Prepare for CTCRW-----------------------------------------------
#Want to split the tracks for what is reasonable to create a CTCRW with based on
#our particular position data, array size, and species we are working with.
#Our transmitters have 60-180 s time intervals between pings. Therefore a lake 
#trout should be heard no less than 60 s apart. I also need to choose an upper
#threshold of a gap. I'm choosing 15 minutes, which is 5-15 position gaps. This
#is conservative and may capture fish poorly positioned or fish that have exited
#the array. Recommended reading for decision making: Bacheler et al. (2019).

#Calculating the time difference between positions for each individual fish.
#Filtering time difference if it is less than 1 minute, because theoretically
#that should not be happening. 
#Splitting into a new track if time difference is greater than 15 minutes.
positions <- positions %>% arrange(ID, time) %>% group_by(ID) %>%
  mutate(dt = as.numeric(difftime(time, lag(time), units = "mins"))) %>%
  filter(dt>=1) %>% #want dt to be at least 1 minute
  mutate(new_segment = if_else(is.na(dt) | dt>15, 1, 0),
         segment_id = cumsum(new_segment)) %>% ungroup() %>%
  mutate(track_id = paste(ID, segment_id, sep = "_"))  #new unique track ID

positions <- positions %>% arrange(ID, time) %>% 
  mutate(dt = ifelse(
    track_id == lead(track_id), difftime(lead(time), time, units = "mins"), NA))
#If next track_id is the same track_id, calculate the time difference 
#between two positions.

#Visualize time differences, noting that they have all been filtered if greater
#than 15 minutes.
hist(positions$dt, 100, main = NA, xlab = "Time difference (min)")
#Binned by 100. Majority around 2 minutes.
positions %>% 
  {table(.$dt)} %>% 
  sort(decreasing = TRUE) %>% 
  head()
#Later, when I interpolate using the CTCRW, I will choose a 3 minute gap between
#positions. 

#Now that I have tracks split to remove interpolations during periods of poor
#positioning (e.g., severe storms) or when a fish has exited an array, and I 
#have assessed data to determine what is a proper interpolation time (3 min), I
#want to select a minimum track length. Theoretically, what is a minimum number
#of positions in which the HMM can capture different lake trout behaviors?
positions <- positions %>% select(-ID, -new_segment, -segment_id)
positions <- positions %>% rename(ID=track_id) #tracks as units, not individuals
positions$ID <- as.character(positions$ID) #for momentuHMM package
obs_counts <- positions %>% group_by(ID) %>% summarise(obs_count = n()) 
#290 tracks
hist(obs_counts$obs_count, 100, main = NA)
#Most tracks pretty short, with some as long as 300 positions. That is anywhere
#from 300-900 minutes or 5-15 hours long which is not improbable given size of
#array.
#Removing track segments with <4 observations because want a minimum of 1 hour 
#per track to be biologically relevant for the model, and you need at least 4 
#positions for an hour if they happen to be 15 minutes apart. Not hugely 
#important yet, but fitting the CTCRW can be computationally intensive, so it is
#good to filter as much as possible beforehand.
valid_IDs <- obs_counts %>% filter(obs_count >= 4) %>% pull(ID)
positions <- positions %>% filter(ID %in% valid_IDs)
table(table(positions$ID) >= 4) #169 tracks and 5070 positions

#CTCRW--------------------------------------------------------------------------
#Use crawlWrap to interpolate tracks at regular intervals (a continuous-time 
#correlated random walk). Setting a seed because crawl takes randomness into 
#effect, this way my "randomness" is consistent.
set.seed(12) #12 is arbitrary.
positions <- positions %>% arrange(time, ID) #Make sure data is in order.
crawl <- crawlWrap(positions, timeStep = "3 mins", coordNames = c("x", "y"))
#This may take 5-10 minutes. Some tracks were removed due to uncertainty.
#Getting crawl object into a dataframe (tibble) to work with.
crawl <- crawl$crwPredict %>%
  as_tibble() %>%
  filter(locType == "p") %>%
  select(ID, x = mu.x, y = mu.y, time)

#How many more positions do we have after the simulation? Now we have 5708.
#That is 638 more than we had before, which isn't an unreasonable amount.
#Worth plotting our new tracks over positions prior to CTCRW to check.
crawl <- crawl %>% mutate(ORIG_ID = sub("_.*", "", ID))
crawl %>% count(ORIG_ID) #still have all 6 individal fish.

#Sanity Check...
testtrack <- crawl %>% filter(ORIG_ID=="54462") 
testpos <- positions %>% mutate(ORIG_ID = sub("_.*", "", ID)) %>% 
  filter(ORIG_ID=="54462")
#This fish is easy because it is only in 2018 array.
tracks <- ggplot(testtrack, aes(x=x, y=y, color=ID)) + geom_point() 
#Colored based on tracks.
tracks + geom_point(data=testpos, aes(x=x, y=y), color="black", alpha=0.5)
#Gaps in positions seem reasonably simulated.

#Time to truly filter minimum track length based on what is biologically-
#relevant for model fitting. Choosing a minimum of 1 hour of consistent behavior
#to feed into the model. That is 20 positions after CTCRW.
obs_counts <- crawl %>% group_by(ID) %>% summarise(obs_count = n())
table(obs_counts$obs_count < 20) 
valid_IDs <- obs_counts %>% filter(obs_count >= 20) %>% pull(ID)

#Visualizing again with same individual as before.
testagain <- testtrack %>% filter(ID %in% valid_IDs)
ggplot(testagain, aes(x=x, y=y, color=ID)) + geom_point()
#Looks similar but shortest tracks removed = less noise.

crawl <- crawl %>% filter(ID %in% valid_IDs) #Now 5024 positions.
crawl %>% count(ID) #And 75 tracks
crawl %>% count(ORIG_ID) #And maintaining all 6 individuals.

ggplot(crawl, aes(x=x, y=y, color=ORIG_ID)) + geom_point()
#Very zoomed out, but quickly checking all individuals.

#Adding in Variables------------------------------------------------------------
covariates <- read_rds("min_covariates.rds")
#All abiotic variables affiliated with each hour for each array.
#Collating with position data:
crawlcov <- crawl %>% mutate(HOUR=floor_date(time, "hour"))
crawlcov <- merge(crawlcov, covariates, by="HOUR", all=TRUE)
crawlcov <- crawlcov %>% filter(!is.na(ID)) #Some hour bins may not have fish.
#Calculating Local Solar Time for each position. 
#LST = 12 + (UTC Time - Solar Noon)
crawlcov$solartime <- (12 + as.numeric(difftime(crawlcov$time, 
                                                crawlcov$solarNoon, 
                                                units = "hours"))) %% 24

crawlcov <- crawlcov %>% select(-solarNoon, -HOUR)

#Fish trait data - sex and predicted total length.
metadata <- read_rds("min_metadata.rds")
#Note some sex labelled as UNK as cannot have NAs for momentuHMM package because
#prepData function will interpolate them.
crawlcov <- crawlcov %>%  left_join(metadata, by = "ORIG_ID")

#Setting appropriate predicted total lengths. 
#So if it's 2018, it's the 2018 length...etc.
crawlcov <- crawlcov %>% mutate(YEAR=year(time))
crawlcov <- crawlcov %>% mutate(LENGTH = ifelse(YEAR==2018, LENGTH2018,
                                        ifelse(YEAR==2019, LENGTH2019,
                                               ifelse(YEAR==2020, LENGTH2020, NA))))

crawlcov <- crawlcov %>% mutate(YEAR=as.factor(YEAR))
crawlcov <- crawlcov %>% select(-LENGTH2018, -LENGTH2019, -LENGTH2020)
crawlcov$ORIG_ID <- as.factor(crawlcov$ORIG_ID) #To assess individual variation.
str(crawlcov) #Double check everything is in proper format.

#Prep Data----------------------------------------------------------------------
#Preparing data for HMM by getting step lengths and turning angles. This also
#prepares the data for the momentuHMM package.
crawlcov <- crawlcov %>% arrange(ID, time) #Wants all tracks clumped together.
PREPDATA <- prepData(data = crawlcov,
                          type = "UTM",
                          coordNames = c("x", "y"),
                          covNames = c("ORIG_ID", 
                                       "mean_temp",
                                       "CLD_CVR",
                                       "B_WaterSpd",
                                       "WSPD",
                                       "phase", 
                                       "photoperiod", 
                                       "solartime", 
                                       "julian",
                                       "SEX",
                                       "LENGTH",
                                       "YEAR"))

saveRDS(PREPDATA, "min_prepdata.rds") #Saving for future scripts.

#Checking Collinearity----------------------------------------------------------
#Remove things not relevant for collinearity check.
covcor <- PREPDATA %>% select(-ID, -step, - angle, -time, -x, -y, -ORIG_ID, 
                              -LENGTH, -SEX, -YEAR)
#Adding circular variables as x and y components.
#Not worried about Julian Day as it is just a short part of the year that does
#not include 0.
covcor$phasex <- cos((2*pi*covcor$phase)/1)
covcor$phasey <- sin((2*pi*covcor$phase)/1)
covcor$solartimex <- cos((2*pi*covcor$solartime)/1)
covcor$solartimey <- sin((2*pi*covcor$solartime)/1)
covcor <- covcor |> select(-phase, -solartime)

correlationmatrix <- cor(covcor, use = "complete.obs")
print(correlationmatrix) 
#What has a Pearson's greater than 0.7?
#Unsurprisingly, photoperiod, julian day, and water temperature.
#Plotting.
theme_set(theme_bw(base_family = "sans"))
ggcorr(covcor, label=TRUE, label_round=2)
