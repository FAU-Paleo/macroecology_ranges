################################################################################
# Ranges in Deep Time
################################################################################
library(chronosphere)
library(divDyn)
library(icosa)

########################################----------------------------------------
# Data preparation
########################################----------------------------------------

# I. Ranges across multiple taxa
pbdb <- fetch("pbdb")

# omit empty genus names
pbdb <- pbdb[pbdb$genus!="", ]

# bivalves
dat <- pbdb[which(pbdb$class=="Bivalvia"),]

########################################----------------------------------------
# Stratigraphy
########################################----------------------------------------
data(keys)
data(stages)

# B. the stg entries (lookup)
stgMin<-categorize(dat[,"early_interval"],keys$stgInt)
stgMax<-categorize(dat[,"late_interval"],keys$stgInt)

stgMin<-as.numeric(stgMin)
stgMax<-as.numeric(stgMax)

# empty container
dat$stg <- rep(NA, nrow(dat))
# select entries, where
stgCondition <- c(
# the early and late interval fields indicate the same stg
	which(stgMax==stgMin),
# or the late_intervarl field is empty
	which(stgMax==-1))

dat$stg[stgCondition] <- stgMin[stgCondition]

# load data
load(url("https://github.com/divDyn/ddPhanero/raw/master/data/Stratigraphy/2018-08-31/cambStrat.RData"))

# correct it with this function
source("https://github.com/divDyn/ddPhanero/raw/master/scripts/strat/2018-08-31/cambProcess.R")

# load data
load(url("https://github.com/divDyn/ddPhanero/raw/master/data/Stratigraphy/2018-08-31/ordStrat.RData"))

# correct it with this function
source("https://github.com/divDyn/ddPhanero/raw/master/scripts/strat/2019-05-31/ordProcess.R")

########################################----------------------------------------
# Paleocoordinates
########################################----------------------------------------

# OPTION 1: Fast but opaque
# Downloaded with the PBDB
paleocoords <- c("paleolng", "paleolat")

# OPTION 2: Slow, but more robust
# For more elaborate analyses we have better control with
library(rgplates) # requires GPlates 2.5 to be installed!

# creta a collection-level table
collections <- unique(dat[,c("collection_no","lng", "lat", "stg")])
collections$mid <- stages$mid[collections$stg]

# the palecoordinate model
model <- fetch(src="GPlates", ser="MERDITH2021")

# actual coordinate reconstruction. Takes a bit of time.
pcoords <- reconstruct(collections[, c("lng", "lat")], age=collections$mid, enumerate=FALSE, model=model)

# rename and add it to the rest
colnames(pcoords) <-c("plng", "plat")
collections <- cbind(collections, pcoords)
dat <- merge(dat, collections[, c("collection_no", "plng", "plat")], by="collection_no")

# made by ourself:
paleocoords <- c("plng", "plat")

################################################################################
# Checking out the data
# genera
genera <- sort(unique(dat$genus))
occTab <- table(dat$genus)

# distribution of records
hist(occTab)

# in decreasing order
dec <- sort(occTab, decreasing=TRUE)

## # all occurrences
## plot(land$geometry, col="gray", border=NA)
## points(pleis$lng, pleis$lat, col="red", pch=3)
## plot(coarser, add=TRUE, col=NA, border="gray70")

# number of occurrences in a time bin?
contingency <- table(dat$genus, dat$stg)

# gen rid of missing values!
dat <- dat[!is.na(dat$stg) & !is.na(dat[,paleocoords[1]]) & !is.na(dat[,paleocoords[2]]), ]


########################################----------------------------------------
# Paleogeographic maps
########################################----------------------------------------

# Select a stage!
stg <- 81
one <- dat[which(dat$stg==stg), ]

# reconstruction to visualize on
land <- reconstruct("coastlines", age=stages$mid[stg], model="MERDITH2021")

# reconstruction to visualize on
plot(land$geometry, col="gray", border=NA)
points(one[, paleocoords], col="red", pch=3)

# taxon with most abundant record
occStage <- sort(table(one$genus), decreasing=TRUE)
occStage[1:30]


########################################----------------------------------------
# Plotting one genus
focalGenus <- "Inoceramus"
genOne <- one[which(one$genus==focalGenus), ]

plot(land$geometry, col="gray", border=NA, main=paste0("Distribution of ",focalGenus, " in the ", stages$stage[stg]))
points(genOne[, paleocoords], col="red", pch=3, lwd=3)

# coarser resolution grid
coarser <- icosa::hexagrid(deg=5, sf=TRUE)

########################################----------------------------------------
# Calculate range!
########################################----------------------------------------

# use the paleocoordinates to assign!
genOne$cell <- locate(coarser, genOne[,paleocoords])
one$cell <- locate(coarser, one[,paleocoords])

# the cells where the record is present
occupiedCellsByOne<- unique(one$cell)
occupiedCellsByOneGen <- unique(genOne$cell)

# plot on top
allCol <- "#0000FF"
focalCol <- "#FF0000"
plot(coarser, occupiedCellsByOne, col=paste0(allCol, "55"), add=TRUE)
plot(coarser, occupiedCellsByOneGen, col=paste0(focalCol, "55"), add=TRUE)
legend("left", legend=c("All", focalGenus),
	fill=paste0(c(allCol, focalCol), "55"), bty="n")

# Proportional occupancy:
# Occupancy of focal group/Occupancy of all sampled groups
length(occupiedCellsByOneGen)/length(occupiedCellsByOne)


########################################----------------------------------------
# Calculate range - for everything???
########################################----------------------------------------
# iterate process for:
# every taxon, and every stage!

stgVals <- sort(unique(dat$stg))
genusVals <- sort(unique(dat$genus))

# the raw occupancy count
occups <- matrix(NA, nrow=length(stgVals), ncol=length(genusVals))
colnames(occups) <- genusVals
rownames(occups) <- stgVals

# all records have to have cells
dat$cell <- locate(coarser, dat[,paleocoords])

# the total number of sampled cells
sampledCells <- rep(NA, length(stgVals))

for(i in 1:length(stgVals)){

	# subset the data to the focal time slice
	stgDat <- dat[which(stgVals[i]==dat$stg), ]

	# unique genus-cell combinations
	genCell <- unique(stgDat[, c("genus", "cell")])

	# the number of cells in which a genus occurs
	cellTab <- table(genCell$genus)

	# store
	occups[i, names(cellTab)] <- cellTab

	# the total number of cells sampled in the time bin
	sampledCells[i] <- length(unique(stgDat$cell))
}


# proportional occupancy
propOccups <- occups
for(i in 1:length(sampledCells))
	propOccups[i, ] <- propOccups[i, ]/sampledCells[i]

# spatial sampling extent
tsplot(stages, boxes="sys", shading="sys", ylim=c(0, 130))
lines(stages$mid[stgVals], sampledCells)

# occupancy lines
tsplot(stages, boxes="sys", shading="sys", ylim=c(0, 1))
for(i in 1:ncol(propOccups))
	lines(stages$mid[stgVals], propOccups[,i])


# Relationship between average occupancy and genus duration
avOccup <- apply(propOccups, 2, mean, na.rm=T)

# the genus duration
fl<- fadlad(dat, bin="stg", tax="genus")

# adding proportional occupancy
fl$propOccup <- avOccup[rownames(fl)]


# Plotting
plot(fl$duration, fl$propOccup, xlab="Duration",ylab="Proportional occupancy" )
cor.test(fl$duration, fl$propOccup)
cor.test(fl$duration, fl$propOccup, method="spearman")
mod<- lm(propOccup ~ duration, data=fl)
abline(mod, col="red")
