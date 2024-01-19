library(mgcv)
#############################################################################
####### Italy Clay Model (ITA) ###### read data and get target variable  ###
###########################################################################
# Set the working directory to your path
setwd("yourPath/")

# Read data from MatrixItalyClay.txt
ItalyClay = read.delim("MatrixItalyClay.txt", sep = "\t", header = T)

# Set the smoothing parameter
smoothi = 5

# Create a binary response variable
y1 = ItalyClay$Shallow
y1[y1>0] = 1

# Define the formula for the GAM model
Formula_ItalyClay = y1 ~ 
  s(slope_M, k = smoothi) +
  s(RAIN_M, k = smoothi) +
  s(twi_M, k = smoothi) +    
  s(LST_M, k = smoothi) +
  s(LST_S, k = smoothi) +
  s(nthns_M, k = smoothi) +
  s(easns_M, k = smoothi) +
  s(MD, k = smoothi) +
  s(DA, k = smoothi)

# Fit the GAM model
Mod_All = mgcv::gam(Formula_ItalyClay, family = binomial, data = ItalyClay)

# Save diagnostic plots to a PDF file
pdf("yourPath/Mod_ITA.pdf", width = 8, height = 8)
par(mfrow=c(4,3),pty="s", mai=c(0.5, 0.5, 0.5, 0.5))
plot(Mod_All, pages=1, residuals=FALSE, all.terms=TRUE, shade=TRUE,
     shade.col="yellow", seWithMean=FALSE, main="", ylim = c(-3,3))
dev.off()

################
# PERFORMANCE #
##############

# install.packages("precrec")
library(precrec)

sscurvesAll <- evalmod(scores = Mod_All$fitted.values, labels = y1)
plot(sscurvesAll)
# plot(sscurves, "PRC")
aucs <- auc(sscurvesAll)

#------------------------------------------------------------------------------#

#################################################################################
####### Basilicata Clay Model (BAS)  ##### read data and get target variable ###
###############################################################################
# Set the working directory to your path
setwd("yourPath/")

# Read data from MatrixItalyClay.txt
ItalyClay = read.delim("MatrixItalyClay.txt", sep = "\t", header = T)

# Add a condition to select rows with "Basilicata" region
ItalyClay = ItalyClay[ItalyClay$Reg =='Basilicata',]

# Set the smoothing parameter
smoothi = 5

# Create a binary response variable
y1 = ItalyClay$Shallow
y1[y1>0] = 1

# Define the formula for the GAM model
Formula_ItalyClay = y1 ~ 
  s(slope_M, k = smoothi) +
  s(RAIN_M, k = smoothi) +
  s(twi_M, k = smoothi) +    
  s(LST_M, k = smoothi) +
  s(LST_S, k = smoothi) +
  s(nthns_M, k = smoothi) +
  s(easns_M, k = smoothi) +
  s(MD, k = smoothi) +
  s(DA, k = smoothi)

# Fit the GAM model
Mod_BAS = mgcv::gam(Formula_ItalyClay, family = binomial, data = ItalyClay)

# Save diagnostic plots to a PDF file
pdf("yourPath/Mod_BAS.pdf", width = 8, height = 8)
par(mfrow=c(4,3),pty="s", mai=c(0.5, 0.5, 0.5, 0.5))
plot(Mod_BAS, pages=1, residuals=FALSE, all.terms=TRUE, shade=TRUE,
     shade.col="orange", seWithMean=FALSE, main="", ylim = c(-3,3))
dev.off()

################
# PERFORMANCE #
##############

# install.packages("precrec")
library(precrec)

sscurvesBAS <- evalmod(scores = Mod_BAS$fitted.values, labels = y1)
plot(sscurvesBAS)
# plot(sscurves, "PRC")
aucs <- auc(sscurvesBAS)

#------------------------------------------------------------------------------#
###################################################################################
# Basilicata Gentle Slope Clay Model (BAS20) # read data and get target variable #
#################################################################################
# Set the working directory to your path
setwd("yourPath/")

# Read data from MatrixItalyClay.txt
ItalyClay = read.delim("MatrixItalyClay.txt", sep = "\t", header = T)

# Add a condition to select rows with a "slope" column not bigger than 20
ItalyClay <- ItalyClay[ItalyClay$Reg == 'Basilicata' & ItalyClay$slope_M <= 20, ]

# Set the smoothing parameter
smoothi = 5

# Create a binary response variable
y1 = ItalyClay$Shallow
y1[y1>0] = 1

# Define the formula for the GAM model
Formula_ItalyClay = y1 ~ 
  s(slope_M, k = smoothi) +
  s(RAIN_M, k = smoothi) +
  s(twi_M, k = smoothi) +    
  s(LST_M, k = smoothi) +
  s(LST_S, k = smoothi) +
  s(nthns_M, k = smoothi) +
  s(easns_M, k = smoothi) +
  s(MD, k = smoothi) +
  s(DA, k = smoothi)

# Fit the GAM model
Mod_BAS20 = mgcv::gam(Formula_ItalyClay, family = binomial, data = ItalyClay)

# Save diagnostic plots to a PDF file
pdf("yourPath/Mod_BAS20.pdf", width = 8, height = 8)
par(mfrow=c(4,3),pty="s", mai=c(0.5, 0.5, 0.5, 0.5))
plot(Mod_BAS20, pages=1, residuals=FALSE, all.terms=TRUE, shade=TRUE,
     shade.col="red", seWithMean=FALSE, main="", ylim = c(-3,3))
dev.off()

################
# PERFORMANCE #
##############

# install.packages("precrec")
library(precrec)

sscurvesBAS20 <- evalmod(scores = Mod_BAS20$fitted.values, labels = y1)
plot(sscurvesBAS20)
# plot(sscurves, "PRC")
aucs <- auc(sscurvesBAS20)
