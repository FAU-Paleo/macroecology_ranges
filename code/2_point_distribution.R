################################################################################
# Measuring geographic range from point occurrence data.
# Pinna nobilis from OBIS
################################################################################
# One taxon
setwd("/mnt/sky/Dropbox/Teaching/FAU/Macroecology/material/src/macroecology_ranges/")
records <- read.csv("data/Pinna_nobilis.csv")

# put on a world map
library(chronosphere)
library(sf)
library(orange)
library(geosphere)
library(vegan)
library(icosa)


# some background to plot things on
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
		distMat[i,j]<- geosphere::distHaversine(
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

# In orange
res <- orange::maxdist(records,long="long", lat="lat", full=TRUE)

########################################----------------------------------------
# B. Convex hull area - recommended only for regional cases!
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

# Multiple issues!!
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


# orange
dis <- orange::mstlength(records,long="long", lat="lat", full=TRUE)
dis$estimate

########################################----------------------------------------
# 4. Cell occupancy

# create a grid
hex <- hexagrid(deg=2, sf=TRUE)

## plot(hex)
## points(records[, c("long", "lat")], pch=16)

# faces of records
records$cell <- locate(hex, records[, c("long", "lat")])

# the density of occurrences
density <- table(records$cell)

# visualizing this
plot(land$geometry, col="#99999955", xlim=c(-15, 40), ylim=c(25, 50))
plot(hex, names(density), border="white", reset=FALSE, add=TRUE, col="#aa000055")
points(records$long, records$lat, pch=16)

# as the proprtion of Earth's surface
length(density)/length(hex)

# number of cells
orange::occupancy(records,long="long", lat="lat", full=TRUE, s=hex)

# proportion of cells
occ<- orange::occupancy(records,long="long", lat="lat", full=TRUE, s=hex, prop="global")
occ$estimate
