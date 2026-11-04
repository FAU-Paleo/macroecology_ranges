################################################################################
# 4. Fossil ranges - Pleistocene Bivalves from the PBDB
setwd("/mnt/sky/Dropbox/Teaching/FAU/Macroecology/material/src/macroecology_ranges/")

# put on a world map
library(chronosphere)
library(sf)
library(orange)
library(geosphere)
library(vegan)
library(icosa)

# land to plot on
land <- chronosphere::fetch("NaturalEarth", "land")
plot(land$geometry, col="gray", border=NA)

# a copy of the PBDB
pbdb <- chronosphere::fetch("pbdb")

# coarser resolution grid
coarser <- icosa::hexagrid(deg=5, sf=TRUE)

# omit empty genus names
pbdb <- pbdb[pbdb$genus!="", ]

# bivalves
bivs <- pbdb[which(pbdb$class=="Bivalvia"),]

# pleistocene bivalves
pleis <- bivs[which(bivs$time_bin%in%c("Gelasian", "Calabrian","Chibanian", "Late Pleistocene")), ]

# genera
genera <- sort(unique(pleis$genus))
occTab <- table(pleis$genus)

# distribution of records
hist(occTab)

# in decreasing order
dec <- sort(occTab, decreasing=TRUE)

# all occurrences
plot(land$geometry, col="gray", border=NA)
points(pleis$lng, pleis$lat, col="red", pch=3)

########################################
# a. Visualize one genus

# spatial binning
pleis$cell <- icosa::locate(coarser, pleis[,c("lng", "lat")])

# records of a specific genus
gen <- names(dec)[1] # highest number of records
thisGenus <- pleis[which(pleis$genus==gen),c("lng", "lat", "cell") ]

# and visualize
plot(land$geometry, col="gray", border=NA, main=paste0("occurrences of ", gen))
points(thisGenus$lng, thisGenus$lat, col="red", pch=3)
plot(coarser, unique(thisGenus$cell),  col="#99000044", add=TRUE )

# occupancy
occupancy_pleis <- tapply(INDEX=pleis$genus, X=pleis$cell, function(x) length(unique(x)))

########################################
# Range calculation in orange
########################################

# manually repeated
mgcd_pleis <- rep(NA, length(genera))
names(mgcd_pleis) <- genera

pdf("export/pleistocene_mgcd.pdf", width=16, height=8)
#iterate for all taxa
for(i in 1:length(genera)){

	# coordinates of the focal genus
	thisGenus <- pleis[which(pleis$genus==(genera[i])),c("genus","lng", "lat") ]

	# get rid of duplicate coordinates
	thisGenus <- unique(thisGenus)
	plot(land$geometry, col="grey", border=NA, main=genera[i])
	points(thisGenus[,c("lng", "lat")])
	mgcd_pleis[i] <- orange::maxdist(thisGenus, long="lng", lat="lat", plot=TRUE)

	cat(i, "\r")
	flush.console()

}
dev.off()

# occupancy
occupancy_pleis_all <- orange::occupancy(pleis, s=coarser, long="lng", lat="lat", tax="genus")
mstlength_pleis_all <- orange::mstlength(pleis,long="lng", lat="lat", tax="genus")
mgcd_pleis_all <- orange::maxdist(pleis, long="lng", lat="lat", tax="genus")

# compare
plot(mgcd_pleis_all, mgcd_pleis)

# histogram
hist(mgcd_pleis, breaks=30)

# histogram
hist(occupancy_pleis, breaks=30)

# add all of these to a genus table
genusTab <- data.frame(
	occupancy=occupancy_pleis_all,
	mgcd=mgcd_pleis_all[names(occupancy_pleis)],
	mstlength=mstlength_pleis_all[names(occupancy_pleis)],
	records=as.numeric(occTab[names(occupancy_pleis)])
)

# between range estimates
# cap on MGCD!
plot(genusTab$occupancy, genusTab$mgcd, xlab="Occupancy", ylab="MGCD")

# overall sampling
# very prominent correlation
plot(genusTab$records, genusTab$occupancy)
plot(genusTab$records, genusTab$mgcd)

# occupancy better correlates with sampling!
cor.test(genusTab$records, genusTab$mgcd, method="spearman")
cor.test(genusTab$records, genusTab$occupancy, method="spearman")

################################################################################
# How well does this match with the modern?
# Eg. in the 20 most well-sampled taxon?
taxa <- names(dec[1:20])
taxa[1] <- "Macoma"

# download taxa (takes really long)
# library(robis)
# obisdat <- occurrence(scientificname=taxa)
# saveRDS(obisdat, file="data/obisdat.rds")
obisdat <- readRDS(file="data/obisdat.rds")

# just to make it easier to work with
colnames(obisdat)[colnames(obisdat)=="decimalLongitude"] <- "long"
colnames(obisdat)[colnames(obisdat)=="decimalLatitude"] <- "lat"

# Visualize one genus
oneGenus <- obisdat[which(obisdat$genus=="Macoma"), ]
plot(land$geometry, col="gray", border=NA)
points(unique(oneGenus[,c("long", "lat")]), col="red", pch=3)

# look up where occurrences are
obisdat$cell <- icosa::locate(coarser, as.data.frame(obisdat[,c("long", "lat")]))

# The same as in the PBDB
occupancy_obis <- tapply(INDEX=obisdat$genus, X=obisdat$cell, function(x) length(unique(x)))

# how good is the match?
plot(occupancy_pleis[taxa], occupancy_obis[taxa])
cor.test(occupancy_pleis[taxa], occupancy_obis[taxa])
