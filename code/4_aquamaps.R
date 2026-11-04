################################################################################
# 4. Pre-made distribution model results, Aquamaps
setwd("/mnt/sky/Dropbox/Teaching/FAU/Macroecology/material/src/macroecology_ranges/")

# put on a world map
library(chronosphere)
library(sf)
library(orange)
library(terra)

# land to plot on
land <- fetch("NaturalEarth", "land")
plot(land$geometry, col="gray", border=NA)

# weird format
allLines <- readLines("data/nautilus_aquamaps.csv")

# data are from
valid <-32 : 4294
naut <- read.csv("data/nautilus_aquamaps.csv", skip=31, nrow=length(32:4294)-1)

# What is needed to process
need<- naut[, c("Center.Long", "Center.Lat", "Overall.Probability")]

# transrom this to a spatraster
map <- terra::rast(need, type="xyz", crs="WGS84")

# thresholding
thres <- 0.95
plot(map>thres)

# area calculation
areas <- cellSize(map)
plot(areas)

# get only the areas, where there is an occurrence
thresArea <- areas*(map>thres)
plot(thresArea)

# suming this up
sum(values(thresArea), na.rm=TRUE)
