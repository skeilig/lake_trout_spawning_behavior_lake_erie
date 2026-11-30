# A fine-scale analysis of lake trout spawning behavior in Lake Erie
Susanna Q. Keilig, Pascal D. Wilkins, Jason M. Robinson, James L. Markham, and Corey A. Krabbenhoft

*manuscript currently under peer review
## About
Analyses to determine spatiotemporal patterns of lake trout spawning behavior in three fine-scale positioning arrays in southeastern Lake Erie.
## Overview
Provided are the R scripts and minimally reproducible datasets to exemplify the primary data preparation and statistical analyses used to assess the locations and drivers of lake trout spawning behavior within three fine-scale positioning arrays in southeastern Lake Erie. Note that a small subset of analyses were completed in ArcGIS Pro as outlined in the full manuscript.
## Repository Structure
The scripts and minimally reproducible datasets are organized as such:

**01_data_preparation:** This script contains the steps used to prepare lake trout position data for the hidden Markov model (HMM) fitting. First steps involved decisions regarding splitting and defining tracks and how to deal with time gaps in positions. Next position data was interpolated using a continuous time-correlated random walk (CTCRW). Associated abiotic and fish trait variables were then collated in so that each position had temporally-relevant data. Step lengths and turning angles between positions were then calculated and the dataset was restructured to work with the momentuHMM package. Variables were also checked for collinearity.

Required Datasets: min_positions.RDS, min_covariates.RDS, min_metadata.RDS

**02_hmm_fitting:** This script contains the steps to fit null 2- and 3-state hidden Markov models (HMMs) and assess them. Then we tested our abiotic covariates using a stepwise forward selection procedure until we selected our final model. Due to collinearity between Julian Day, water temperature, and photoperiod, these variables can be assessed in separate models. We then applied the Viterbi algorithm for future analyses and to view spatial distribution of behavioral states.

Required Dataset: min_prepdata.RDS

**03_fry_gam:** This script contains the binomial generalized additive model used to assess whether fry presence or absence corresponds with relative Spawning State position density.

Required Dataset: min_fry_traps.rds

**04_spawning_fish_traits:** This script contains the fish trait analyses to assess the:
1. Spawning Index (proportion of time fish spend in the Spawning State)
2. Residency Index (proportion of time fish spend in the nearshore arrays)
3. First and last days a fish is in the Spawning State
4. Number of putative spawning sites a fish visited while in the Spawning State

Required Datasets: min_viterbi.RDS, min_metadata.RDS, min_nodes.csv

**Note:** Prior to these scripts, positions with high HPE were filtered, predicted total length was calculated using the von Bertalanffy growth curve, and analyses were completed to check that our sample was representative of a broader Lake Erie lake trout dataset. Localized abiotic data (water temperature, photoperiod, lunar phase, wind speed, bottom water speed, and cloud cover) were also obtained. Please refer to the full manuscript for further details and data sources.
