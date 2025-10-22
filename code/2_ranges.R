################################################################################
# Measuring geographic range from point occurrence data.
################################################################################
# Pinna nobilis from OBIS
################################################################################
# One taxon
setwd("/mnt/sky/Dropbox/Teaching/FAU/Macroecology/material/src/2_ranges/")
records <- read.csv("data/Pinna_nobilis.csv")

# put on a world map
library(chronosphere)
library(sf)
library(GeoRange)
library(geosphere)
library(vegan)
library(icosa)


land <- fetch("NaturalEarth", "land")
plot(land$geometry, col="gray", border=NA)

# rename coordinates
colnames(records)[colnames(records)=="decimallongitude"] <- "long"
colnames(records)[colnames(records)=="decimallatitude"] <- "lat"

# look at it
plot(land$geometry, col="gray", border=NA, xlim=c(-15, 40), ylim=c(25, 50))
points(records[, c("long", "lat")], pch=16)

################################################################################
# Measuring range:
################################################################################

# A. Maximum great circle distance
distMat <- matrix(NA, ncol=nrow(records), nrow=nrow(records))

# pairwise distances
for(i in 1:nrow(records)){
	for(j in i:nrow(records)){
		distMat[i,j]<- distHaversine(
			p1=c(records[i,"long"], records[i,"lat"]),
			p2=c(records[j,"long"], records[j,"lat"]))
	}
}

max(distMat, na.rm=TRUE)

# finding it:
logMat <- distMat==max(distMat, na.rm=TRUE)
where<- which(logMat, arr.ind=TRUE)

# get the coordinates of this arc
longest <- gcIntermediate(
	records[where[1],c("long", "lat") ,drop=FALSE],
	records[where[2], c("long", "lat"),drop=FALSE],
	addStartEnd=TRUE
)

# show
lines(longest, col="red", lwd=2)

# In georange
GeoRange::GCD(records$long, records$lat)

########################################----------------------------------------
# B. Convex hull area
# Calculate convex hull
hullIndex <- chull(records$long, records$lat)

# plot it
plot(land$geometry, col="gray", border=NA, xlim=c(-15, 40), ylim=c(25, 50))
points(records$long, records$lat, pch=16)
polygon(records$long[hullIndex], records$lat[hullIndex], col = "#ff999955")

# has to be looped
hullLast <- c(hullIndex, hullIndex[1])

# make an SF polygon
hullCoords <- as.matrix(records[hullLast, c("long", "lat")])
poly <- st_geometry(st_polygon(list(hullCoords)))

#
plot(land$geometry, col="gray", border=NA, xlim=c(-15, 40), ylim=c(25, 50))
points(records$long, records$lat, pch=16)
plot(poly, col = "#ff999955", add=TRUE)
st_area(poly)

# with CRS!
st_crs(poly) <- "WGS84"
st_area(poly)

# in GeoRange
CHullArea(records$long, records$lat) # coordinate space
CHullAreaEarth(records$long, records$lat) #in real life

# Multiple issues!!
# e.g.: ore accurate depiction:
# calculate great circle arcs in between!

# first coordinates
arcCoords <- hullCoords[1,,drop=FALSE]

for(i in 2:nrow(hullCoords)){
	# one arc between two points
	oneArc <- gcIntermediate(hullCoords[i-1,,drop=FALSE],hullCoords[i,,drop=FALSE], addStartEnd=FALSE)

	# the previous results, the arc and the point
	arcCoords <- rbind(arcCoords, oneArc, hullCoords[i,,drop=FALSE])
}

# create an sf version
polyArc <- st_geometry(st_polygon(list(arcCoords)))
st_crs(polyArc) <- "WGS84"

plot(land$geometry, col="gray", border=NA, xlim=c(-15, 40), ylim=c(25, 50))
points(records$long, records$lat, pch=16)
plot(polyArc, col = "#ff999955", add=TRUE)
st_area(polyArc)

########################################----------------------------------------
# 3. Minimum spanning tree length
stre <- spantree(as.dist(t(distMat)))
for(i in 1:length(stre$kid)){
	segments( # shown here with lines, not arcs!
		x0= records[ i+1, "long"],
		y0= records[ i+1, "lat"],
		x1=  records[stre$kid[i] ,"long"],
		y1= records[ stre$kid[i], "lat"],

	)
}
# summing the tree distance
sum(stre$dist)


# GeoRange
dis <- MSTDist(records$long, records$lat)

########################################----------------------------------------
# 4. Cell occupancy

# create a grid
hex <- hexagrid(deg=1, sf=TRUE)

# faces of records
records$cell <- locate(hex, records[, c("long", "lat")])

# the density of occurrences
density <- table(records$cell)

# visualizing this
plot(land$geometry, col="#99999955", add=TRUE, xlim=c(-15, 40), ylim=c(25, 50))
plot(hex, names(density), border="white", reset=FALSE, add=TRUE, col="#aa000055")
points(records$long, records$lat, pch=16)

# as the proprtion of Earth's surface
length(density)/length(hex)


################################################################################
# II. Ranges across mulitple taxa
pbdb <- fetch("pbdb")

# coarser resolution grid
coarser <- hexagrid(deg=5, sf=TRUE)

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
plot(coarser, add=TRUE, col=NA, border="gray70")

########################################
# a. Calculate cell occupancy

# look up where occurrences are
pleis$cell <- locate(coarser, pleis[,c("lng", "lat")])

# records of a specific genus
gen <- names(dec)[1] # highest number of records
thisGenus <- pleis[which(pleis$genus==gen),c("lng", "lat", "cell") ]

# and visualize
plot(land$geometry, col="gray", border=NA)
points(thisGenus$lng, thisGenus$lat, col="red", pch=3)
plot(coarser, unique(thisGenus$cell),  col="#99000044", add=TRUE )

# occupancy
occupancy <- tapply(INDEX=pleis$genus, X=pleis$cell, function(x) length(unique(x)))

########################################
# b. Maximum great circle distance
mgcd <- rep(NA, length(genera))
names(mgcd) <- genera

#iterate for all taxa
for(i in 1:length(genera)){

	# coordinates of the focal genus
	thisGenus <- pleis[which(pleis$genus==(genera[i])),c("genus","lng", "lat") ]

	# get rid of duplicate coordinates
	thisGenus <- unique(thisGenus)
	mgcd[i] <- GeoRange::GCD(thisGenus$lng, thisGenus$lat)

	cat(i, "\r")
	flush.console()

}

# histogram
hist(mgcd, breaks=30)

# histogram
hist(occupancy, breaks=30)

# add all of these to a genus table
genusTab <- data.frame(
	occupancy=occupancy,
	mgcd=mgcd[names(occupancy)],
	records=as.numeric(occTab[names(occupancy)])
)

# between range estimates
# cap on MGCD!
plot(genusTab$occupancy, genusTab$mgcd, xlab="Occupancy", ylab="MGCD")

# very prominent correlation
plot(genusTab$records, genusTab$occupancy)
plot(genusTab$records, genusTab$mgcd)


# occupancy better correlates with sampling!
cor.test(genusTab$records, genusTab$mgcd, method="spearman")
cor.test(genusTab$records, genusTab$occupancy, method="spearman")
