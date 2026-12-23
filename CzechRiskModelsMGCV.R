#------------------------------------------------------------------------------#
# R code for risk modelling in Czech Republic, last modified:  December 2026
# This code has been created for research purposes, to be used in the article:
# "Quantifying landslide risk in a low-risk region" 
# (https://doi.org/10.1038/s41598-026-81049-0) developed at the 
# Applied Rock Mechanics Department at IRSM.
# The inventory inventory was compiled from CGS
# available at https://mapy.geology.cz/svahovedeformace/
# This code is provided "as is" without warranty of any kind, express or implied
# Code/data also available at https://github.com/MarcoLoche/CzechRisk
#------------------------------------------------------------------------------#

#########################
### INITIAL SETTINGS ###
#######################

# Install packages
list.packages=c(
"sf", "tidyverse", "pROC", "mapview", "mgcv", "sperrorest", "paletteer", 
"precrec", "dplyr", "ggplot2", "Metrics")
new.packages=list.packages[
!(list.packages %in% installed.packages()[,"Package"])]
if(length(new.packages)) install.packages(new.packages)

# Load packages
lapply(list.packages, require, character.only=T)
remove(list.packages, new.packages)

################################################################################
###############################################################################
##############################################################################
##################### SPATIAL PROBABILITY (P_sl) ############################
############################################################################
###########################################################################
##########################################################################
# Set the working directory to your path
setwd("yourPath/")
setwd("//dc1.irsm.cas.cz/homes$/marco.loche/HHD/DESKTOP/Academy of Sciences (IRSM)/PostDoc (IRSM)/PUBLISHED PAPERS/Klimes Risk MS/4GITHUB AND WEBSITE/")

# Read data from MatrixCzechRisk
Dataset=st_read(
"MatrixCzechRisk.shp")

##################
### Fit Model ###
################

# Formula
bin = Dataset$Counts
bin[bin>0] = 1
Dataset <- cbind(Dataset, bin)
smoothi = 5
Formula_Usti = bin ~ 
  s(Slope_m, k = smoothi) +
  s(TWI_m, k = smoothi)   +
  s(TWI_s, k = smoothi)   +
  s(PRC_m, k = smoothi)   +
  s(PLC_m, k = smoothi)   +
  s(PLC_s, k = smoothi)   +
  s(RSP_m, k = smoothi)   +
  s(RSP_s, k = smoothi)   +
  s(East_m, k = smoothi)  +
  s(East_s, k = smoothi)  +
  s(North_m, k = smoothi) +
  s(North_s, k = smoothi) +
  s(Elev_m, k = smoothi)  +
  s(MD, k = smoothi)      +
  s(DA, k = smoothi)      +
  s(D2S_m, k = smoothi)   +
  s(D2S_s, k = smoothi)

# Fit model
Mod_All = mgcv::gam(Formula_Usti, family = binomial, data = Dataset)

# Check covariates
plot(Mod_All, pages=1, residuals=FALSE, all.terms=TRUE, shade=TRUE,
     shade.col="red", seWithMean=FALSE, main="", ylim = c(-5,5))
dev.off()

# Summary
summary(Mod_All)

########################
### PERFORMANCE FIT ###
######################

# Performance
sscurvesAll <- evalmod(scores = Mod_All$fitted.values, labels = bin)
plot(sscurvesAll)

# plot(sscurves, "PRC")
aucs <- auc(sscurvesAll)
aucs

###########################
### SUSCEPTIBILITY FIT ###
#########################

# Select fitted vaues
P_sl=Mod_All$fitted.values

# Add in the dataset
Dataset$P_sl=P_sl

####################
### DENSITY FIT ###
##################

Density=density(P_sl)
plot(Density)

######################
#### VALIDATION #####
####################

# 10-fold cross-validation
nc_points <- st_coordinates(st_geometry(st_centroid(Dataset)))
Dataset <- cbind(Dataset, nc_points)
centroids = dplyr::select(Dataset, X, Y) %>% sf::st_drop_geometry()
partition = partition_cv(Dataset, nfold = 10, repetition = 1, seed1 = 123)

# settings for the loop
fold = (1:10)
Dataset$prediction = NA
Dataset_myroc = c(NA)
df = Dataset
roc = list()

# loop
for (i in fold){
  id.holdout = partition[[1]][[i]]$test
  df_train = Dataset[-id.holdout,]
  df_test = Dataset[id.holdout, ]
  fit = mgcv::gam(Formula_Usti, data=df_train, family=binomial)
  Dataset$prediction[id.holdout] = as.numeric(predict(fit, type="response", 
                                                      newdata=df_test))
  roc[[i]] = roc(response=df_test$bin, predictor=Dataset$prediction[id.holdout], 
                 auc=T)
  Dataset_myroc[i] = as.numeric(unlist(roc[[i]][9]))
}

# Predictive performance of folds
boxplot(Dataset_myroc)
round(Dataset_myroc,3)
mean(Dataset_myroc)

##########################
### SUSCEPTIBILITY CV ###
########################

Dataset <- Dataset %>%
  rename(Spatial_Probability = prediction)

############################
### Remove useless data ###
##########################

Dataset <- Dataset %>%
  select(-P_sl)

rm(aucs, centroids, df, df_test, df_train, fit, partition, susc4maps,roc, 
nc_points, dens1, Mod_All, sscurvesAll, suscAll, Density, ci, mean_roc, 
roc_list, summ.mod,Formula_Usti, smoothi, y1, my_palette, bin, Dataset_myroc,
fold, i, id.holdout, P_sl)

#------------------------------------------------------------------------------#

################################################################################
###############################################################################
##############################################################################
#################### TEMPORAL PROBABILITY ###################################
############################################################################
###########################################################################
##########################################################################

################################## In our case the temporal probability is 1,
### APPROACH USING DENDROLOGY ###  for a return period of 11.5-year.
################################

# Assuming ID is a sequence of numbers from 1 to 479
ID <- 1:479
# Random probabilities between 0 and 1
Relative_Time_Probability <- runif(479, min = 1, max = 1)

# Create data frame
Relative_Time_Probability <-data.frame(
ID = ID, Relative_Time_Probability = Relative_Time_Probability)

# Print the first few rows of the data frame
head(Relative_Time_Probability)

# Print the entire data frame
print(Relative_Time_Probability)

# Perform a merge based on a common attribute, e.g., "ID"
Dataset <- merge(Relative_Time_Probability, Dataset, by = "ID", all = T)

####################
### TEMPORAL CV ###
##################

Dataset <- Dataset %>%
  rename(Temporal_Probability = Relative_Time_Probability)

############################
### Remove useless data ###
##########################

#remove datasets you already used
rm(ID, Relative_Time_Probability)

#------------------------------------------------------------------------------#

################################################################################
###############################################################################
##############################################################################
######################### SIZE PROBABILITY ##################################
############################################################################
###########################################################################
##########################################################################

# Rename data and create a copy
data4fit=Dataset
data4fit= as.data.frame(data4fit)
data4fit = na.omit(data4fit)

##################
### Fit Model ### 
################

# Formula
smoothi = 5
Formula.size = log(Mean_Area) ~
  s(Slope_m, k = smoothi) +
  s(TWI_m, k = smoothi)   +
  s(TWI_s, k = smoothi)   +
  s(PRC_m, k = smoothi)   +
  s(PLC_m, k = smoothi)   +
  s(PLC_s, k = smoothi)   +
  s(RSP_m, k = smoothi)   +
  s(RSP_s, k = smoothi)   +
  s(East_m, k = smoothi)  +
  s(East_s, k = smoothi)  +
  s(North_m, k = smoothi) +
  s(North_s, k = smoothi) +
  s(Elev_m, k = smoothi)  +
  s(MD, k = smoothi)      +
  s(DA, k = smoothi)      +
  s(D2S_m, k = smoothi)   +
  s(D2S_s, k = smoothi)

# Fit model
Fit.size = mgcv::gam(Formula.size, family = "gaussian", data = data4fit)

# Check covariates
plot(Fit.size, pages=1, residuals=FALSE, all.terms=TRUE, shade=TRUE,
     shade.col="blue", seWithMean=FALSE, main="", ylim = c(-5,5))
dev.off()

# Summary
summary(Fit.size)

# Observed vs estimated landslide areas
resid = residuals.gam(Fit.size)
hist(resid)
dev.off()

smoothScatter(log(data4fit$Mean_Area),Fit.size$fitted.values,
nrpoints = 0,
xlim = c(7,14), 
ylim = c(7,14),
xlab = expression("Observed landslide area" ~ "["*"log"*"("*"m"^"2"*")"*"]"),
ylab = expression("Estimated landslide area " ~ "["*"log"*"("*"m"^"2"*")"*"]"))+
lines(c(7,14),c(7,14), col = "red", lwd = 1)
dev.off()

################
### DENSITY ###
##############

plot(density(resid),type = "l", col= "blue", lwd= 3, 
     xlim = c(-4,4),
     xlab = "Residuals", ylab = "Density")

########################
### PERFORMANCE FIT ###
######################

# Metrics 
mae(Fit.size$fitted.values, log(data4fit$Mean_Area))
rmse(Fit.size$fitted.values, log(data4fit$Mean_Area))
cor(Fit.size$fitted.values, log(data4fit$Mean_Area), method = "spearman")

###################
### Validation ###
#################

# Generation of predictions
Dataset$Pred_cv <- NA
set.seed(123)
resamp<-split(seq(nrow(Dataset)), sample(rep(1:10, length.out = nrow(Dataset))))

# Looping training and prediction
for (i in seq_along(resamp)) {
  cat("Setting level", i, "\n")
  id.holdout <- resamp[[i]]
  Dataset.train <- Dataset[-id.holdout, ]
  Dataset.test <- Dataset[id.holdout, ]
  
  # training model
  Mod1_truesum<-mgcv::gam(Formula.size, family = gaussian, data = Dataset.train)
  
  # predicting model
  Dataset$Pred_cv[id.holdout] <- mgcv::predict.gam(Mod1_truesum, Dataset.test)
}

# Prediction performance evaluation as before 
smoothScatter(log(Dataset$Mean_Area),Dataset$Pred_cv,
              nrpoints = 0,
              xlim = c(7,14), 
              ylim = c(7,14),
xlab = expression("Observed landslide area" ~ "["*"log"*"("*"m"^"2"*")"*"]"),
ylab = expression("Estimated landslide area " ~ "["*"log"*"("*"m"^"2"*")"*"]"))+
lines(c(7,14),c(7,14), col = "red", lwd = 1)
dev.off()

########################
### PERFORMANCE CV ###
######################
SU = na.omit(Dataset)
SU$Log_area_sum_true=log(SU$Mean_Area)

# Metrics
mae(SU$Pred_cv, SU$Log_area_sum_true)
rmse(SU$Log_area_sum_true,SU$Pred_cv)
cor(SU$Log_area_sum_true,SU$Pred_cv, method = "spearman")

################
### SIZE CV ###
###############

Dataset <- Dataset %>%
  rename(Size_Probability = Pred_cv)

############################
### Remove useless data ###
##########################

rm(cal.mat,val.mat,summ.mod,data.lineplot,Fit.size,data.fitplot,a,cal.size,
areaFit,boundaries,coeff.mod,error.mod,Formula.size,labels,labels2,lith.coeff,
lith.error,lith.names,num.baseFun,resid,time.id,sample.id,val.size,fit.vis,
data4fit,Dataset.test,Dataset.train,Mod1_truesum,resamp,SU,df,df_zero_points,
Mod_All,sizeAll,Formula_Usti,smoothi,suscAll,y1,sscurvesAll,new_data,mod.check,
reds,i,id.holdout,Dataset.test,Dataset.train,Mod1_truesum,resamp,SU,id.holdout,
cross_validate, my.error, my.log, my.MAE, my.trafo, my.RMSE, Dataset2)

#------------------------------------------------------------------------------#

################################################################################
###############################################################################
##############################################################################
##################### HAZARD PROBABILITY ###################################
############################################################################
###########################################################################
##########################################################################

# Now you need to discern the size levels, here we created two size levels
# But, it is theoretically possible to create more scenarios, based on the
# amount of data available.
# Combine spatial, temporal and size probability  

###########################################################
### HAZARD DISCERNING THE TWO DIFFERENT SIZE SCENARIOS ###
#########################################################

# Greater than 20,000 m^2 big landslides
area_mask_greater_10 = Dataset$Size_Probability > 10

# Less than or equal to 20,000 m^2 small landslides
area_mask_less_10 = Dataset$Size_Probability <= 10

# Combine probabilities for size scenario area_mask_greater_10
Hazard_greater_10 <- Dataset$Temporal_Probability * 
                     Dataset$Spatial_Probability  * 
                     area_mask_greater_10

# Combine probabilities for size scenario area_mask_less_10
Hazard_less_10 <-    Dataset$Temporal_Probability * 
                     Dataset$Spatial_Probability  * 
                     area_mask_less_10

# Convert Hazard_greater_10 to a data frame
Hazard_greater_10 <- as.data.frame(Hazard_greater_10)

# Convert Hazard_less_10 to a data frame
Hazard_less_10 <- as.data.frame(Hazard_less_10)

# Add the two size scenarios to the datset
Dataset$Hazard_greater_10 <- Hazard_greater_10
Dataset$Hazard_less_10 <- Hazard_less_10

# Clean NAs
Dataset$Hazard_greater_10[is.na(Dataset$Hazard_greater_10)] <- 0
Dataset$Hazard_less_10[is.na(Dataset$Hazard_less_10)] <- 0
Dataset$Size_Probability[is.na(Dataset$Size_Probability)] <- 0

# Convert hazard columns to numeric if they are not already
Dataset$Hazard_greater_10 <- as.numeric(unlist(Dataset$Hazard_greater_10))
Dataset$Hazard_less_10 <- as.numeric(unlist(Dataset$Hazard_less_10))

# Display Hist of Hazard size
hist(Dataset$Hazard_greater_10,10, ylim = c(0,479),xlim = c(0,1))
hist(Dataset$Hazard_less_10,10, ylim = c(0,479),xlim = c(0,1))

# Check if Dataset is already an sf object
if (!inherits(Dataset, "sf")) {
  Dataset <- st_as_sf(Dataset)
}

# Check Hazard Components
# Display Histograms of the components of the HAZARD
hist(Dataset$Spatial_Probability)
hist(Dataset$Size_Probability)
hist(Dataset$Temporal_Probability)

############################
### Remove useless data ###
##########################

rm(Hazard_greater_10, Hazard_less_10, area_mask_greater_10,area_mask_less_10)

################################################################################
###############################################################################
##############################################################################
############################# VULNERABILITY #################################
############################################################################
###########################################################################
##########################################################################

# Load the vulnerability shapefile with vulnerability index "Index_Soc"
vulnerability<-st_read(
"Vulnerability.shp")

# Define the mapping for Index_Soc to vulnerability
mapping <- data.frame(
  Index_Soc = c(1, 7, 11, 30),
  vulnerability = c(0.03, 0.2, 1, 1)
)

# Add the "vulnerability" column to the dataset by joining with the mapping
vulnerability <- vulnerability %>%
  left_join(mapping, by = "Index_Soc")

# For Index_Soc values not in the map assign NA or another default value
vulnerability$vulnerability[
is.na(vulnerability$vulnerability)]<-NA# Or a default value

###################################################
### Now add the vulnerability column Index_soc ###
#################################################

# Check the CRS of the buildings
st_crs(vulnerability)

# Check the CRS of the landslides
st_crs(Dataset)

# Set the CRS of the 'landslides' to match the CRS of 'buildings'
st_crs(Dataset) <- st_crs(vulnerability)

# Perform a spatial join
Dataset <- st_join(Dataset, vulnerability, join = st_within)

############################
### Remove useless data ###
##########################

rm(mapping, vulnerability)

################################################################################
###############################################################################
##############################################################################
################ ELEMENTS AT RISK (BUILDINGS) ###############################
############################################################################
###########################################################################
##########################################################################

# Load the building shapefile with economical values "eco_val"
buildings<-st_read(
"BuildCosts.shp")

################################################################################
#######################  Scenario 1 - Hazard_greater_10  ######################
##############################################################################

# Create a mask to filter the buildings
buildings_in_area_mask_1 <- buildings[Dataset$Hazard_greater_10 > 0, ]

# Count the number of buildings in the filtered subset
num_buildings_in_area_mask_1 <- nrow(buildings_in_area_mask_1)

# Display the result
print(paste("Number of buildings in the area_mask_1:", 
            num_buildings_in_area_mask_1))

# Filter buildings based on the condition
buildings_in_area_mask_1 <- buildings[Dataset$Hazard_greater_10 > 0, ]

# Calculate the total area of the filtered buildings
total_area_of_buildings_in_area_mask_1 <- sum(st_area(buildings_in_area_mask_1))

# Display the result
print(paste("Total area of buildings in area_mask_1 (m2):", 
            total_area_of_buildings_in_area_mask_1))

################################################################################
#########################  Scenario 2 - Hazard_less_10 ########################
##############################################################################

# Create a mask to filter the buildings
buildings_in_area_mask_2 <- buildings[Dataset$Hazard_less_10 > 0, ]

# Count the number of buildings in the filtered subset
num_buildings_in_area_mask_2 <- nrow(buildings_in_area_mask_2)

# Display the result
print(paste("Number of buildings in the area_mask_1:", 
            num_buildings_in_area_mask_2))

# Filter buildings based on the condition
buildings_in_area_mask_2 <- buildings[Dataset$Hazard_less_10 > 0, ]

# Calculate the total area of the filtered buildings
total_area_of_buildings_in_area_mask_2 <- sum(st_area(buildings_in_area_mask_2))

# Display the result
print(paste("Total area of buildings in area_mask_2 (m2):", 
            total_area_of_buildings_in_area_mask_2))

# Assuming your buildings data frame is named 'buildings'
centroidsBuildings <- st_centroid(buildings)

# Check the CRS of the buildings
st_crs(buildings)

# Check the CRS of the landslides
st_crs(Dataset)

# Set the CRS of the 'landslides' to match the CRS of 'buildings'
st_crs(Dataset) <- st_crs(buildings)

# Perform spatial intersection to find which buildings are within landslides
intersections <- st_intersection(centroidsBuildings, Dataset)

###################
### Total cost ###
#################

# Calculate the number of buildings and the sum of economic value within each SU
building_counts <- intersections %>%
  group_by(cat) %>%
  summarize(BuildingCount = n(),
            TotalEconomicValue = sum(eco_val, na.rm = TRUE))

# Join the building counts back to the landslides data using left_join
Dataset <- st_join(Dataset, building_counts)

############################
### Remove useless data ###
##########################
names(Dataset)

Dataset <- Dataset %>%
  select(-cat.y)

rm(buildings_with_costs,buildings_in_area_mask_1,buildings_in_area_mask_2,
   Dataset_with_economic_values,economic_values_sum,economic_values_sum_df,
   joined_data,replacement_costs,total_economic_value,private_economic_value,
   num_buildings_in_area_mask_2,total_area_of_buildings_in_area_mask_2,druhbud,
   building_counts,buildings,centroidsBuildings,intersections, 
   num_buildings_in_area_mask_1, total_area_of_buildings_in_area_mask_1)

#------------------------------------------------------------------------------#

################################################################################
###############################################################################
##############################################################################
#################################  RISK #####################################
############################################################################
###########################################################################
##########################################################################

# Now, you can finally perform the Risk Assessment considering H, V and E
# H=hazard; V= vulnerability and E= element at risk (number of buildings)
# Calculate the risk score based on the hazard, vulnerability and the number 
# of buildings within each SU.

# Check Hazard Components and display Hist
hist(Dataset$Spatial_Probability)
hist(Dataset$Size_Probability)
hist(Dataset$Temporal_Probability)
hist(Dataset$vulnerability)
hist(Dataset$BuildingCount)

###############################################################################
##### Scenario 1: landslide area up to 20,000 m2 (11.5-year return period) ###
#############################################################################

#Now, you can finally perform the Risk Assessment considering H, V and E
# H=hazard; V= vulnerability and E= element at risk (number of buildings)

# Calculate the risk score based on the hazard, vulnerability and the number of 
# buildings within each SU.

Dataset <- Dataset %>%
  mutate(RiskS1_score = Hazard_less_10 * vulnerability * BuildingCount)

# Replace NA values with 0 in the risk_score column
Dataset$RiskS1_score[is.na(Dataset$RiskS1_score)] <- 0
Dataset$BuildingCount[is.na(Dataset$BuildingCount)] <- 0
Dataset$TotalEconomicValue[is.na(Dataset$TotalEconomicValue)] <- 0

##############################
### NORMALISED RISK SCORE ###
############################

# Calculate the minimum and maximum values of the risk_score
min_risk <- min(Dataset$RiskS1_score, na.rm = TRUE)
max_risk <- max(Dataset$RiskS1_score, na.rm = TRUE)

# Apply min-max normalization to the risk_score column
Dataset <- Dataset %>%
mutate(RiskS1_norm = (RiskS1_score - min_risk) / (max_risk - min_risk))

# Plot
ggplot() +
  geom_sf(
    data = Dataset,
    aes(fill = RiskS1_norm),
    color = alpha("gray", 0.3),  # 30% opaque black
    linewidth = 0.05,
    alpha = 0.7
  ) +
  scale_fill_gradientn(
    colours = c(
      "#2166AC",  # blue
      "#67A9CF",  # light blue
      "yellow",  # yellow
      "#FEE08B",  # yellow
      "#FDAE61",  # orange
      "#D73027"   # red
    ),
    name = "Risk Level"
  ) +
  theme_void() +
  labs(title = "Scenario 1")

dev.off()

rm(max_risk, min_risk, RiskS1)

################################################################################
# Scenario 2: landslide area greater than 20,000 m2 (11.5-year return period) #
##############################################################################

# Index of social exclusion as vulnerability
Dataset <- Dataset %>%
  mutate(RiskS2_score = Hazard_greater_10 * vulnerability * BuildingCount)

# Replace NA values with 0 in the risk_score column
Dataset$RiskS2_score[is.na(Dataset$RiskS2_score)] <- 0
Dataset$BuildingCount[is.na(Dataset$BuildingCount)] <- 0
Dataset$TotalEconomicValue[is.na(Dataset$TotalEconomicValue)] <- 0

###############################
### NORMALISED RISK SCORE  ###
#############################

# Calculate the minimum and maximum values of the risk_score
min_risk <- min(Dataset$RiskS2_score, na.rm = TRUE)
max_risk <- max(Dataset$RiskS2_score, na.rm = TRUE)

# Apply min-max normalization to the risk_score column
Dataset <- Dataset %>%
mutate(RiskS2_norm = (RiskS2_score - min_risk) / (max_risk - min_risk))

# Plot
ggplot() +
  geom_sf(
    data = Dataset,
    aes(fill = RiskS2_norm),
    color = alpha("gray", 0.3),  # 30% opaque black
    linewidth = 0.05,
    alpha = 0.7
  ) +
  scale_fill_gradientn(
    colours = c(
      "#2166AC",  # blue
      "#67A9CF",  # light blue
      "yellow",  # yellow
      "#FEE08B",  # yellow
      "#FDAE61",  # orange
      "#D73027"   # red
    ),
    name = "Risk Level"
  ) +
  theme_void() +
  labs(title = "Scenario 2")

dev.off()

rm(max_risk,min_risk)

#------------------------------------------------------------------------------#