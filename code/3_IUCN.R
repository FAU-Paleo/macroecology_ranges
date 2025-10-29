setwd("/mnt/sky/Dropbox/Teaching/FAU/Macroecology/material/src/macroecology_ranges/")

library(sf)

# Go to https://www.iucnredlist.org/resources/spatial-data-download
# and download the turtles!
iucn <- st_read("data/IUCN/turtles/TURTLES.shp")

# the variables
colnames(iucn)

# rows per species
sciTab <- table(iucn$sci_name)

# which are more than 1 row?
sciTab[sciTab>1]

########################################
# Some examples
# subpopulation-level data
caretta <- iucn[iucn$sci_name=="Caretta caretta", ]
plot(caretta$geometry, col="#0088BB")

########################################
# Hermann's tortoise
hermann <- iucn[iucn$sci_name=="Testudo hermanni", ]

# visualization
plot(hermann[2,]$geometry, border=NA, col="gray") # extinct & introduced
plot(hermann[3,]$geometry, add=TRUE, col="red") # extant
plot(hermann[1,]$geometry, add=TRUE, col="green") # extnat and introduced

########################################
# any rows that are multiple assessment?
nam <- unique(data.frame(sci_name=iucn$sci_name, yrcompiled=iucn$yrcompiled))

# multiple assessment are possible?
any(table(nam)>1)

# total area
totalArea <- tapply(INDEX=iucn$sci_name, X=iucn$SHAPE_Area, sum)

# assign it back
iucn$totalArea <- totalArea[iucn$sci_name]

# Area and threat status
boxplot(totalArea ~ category, data=iucn)

# for the non-marine ones
nonMarine <- iucn[iucn$marine=="false", ]
boxplot(totalArea ~ category, data=nonMarine)
