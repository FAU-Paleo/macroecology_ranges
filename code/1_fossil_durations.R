# Stratigraphic durations

################################################################################
# Coral example dataset from divDyn
################################################################################
# Example data from divDyn
library(divDyn)

# coral dataset
data(corals)

# FAD-LAD
fl <- divDyn::fadlad(corals, bin="stg", tax="genus")

# a simple data frame
View(fl)

# Histogram
hist(fl$duration, breaks=15)

# Check out the fossilbrush package!


################################################################################
# Reapeated on the entire marine PBDB 
################################################################################
library(chronosphere)
library(fossilx) # install_github("adamkocsis/fossilx")

# a copy of the PBDB from zenodo
pbdb <- chronosphere::fetch("pbdb")

# example use
dat <- fossilx::pbdb_extend(pbdb,
	tax.level="genus",
	tax.combine="clgen",
	include=list("tax.marine_1.0"),
	env.categories="divDyn",
	strat=c("stg_1.0", "ten_1.0", "stb"),
	omit=list("env.nonmarine_1.0", "lithification1=unlithified")
)

# FAD-LAD
fl <- divDyn::fadlad(dat, bin="stg", tax="genus")

# a simple data frame
View(fl)

# Histogram
hist(fl$duration, breaks=15)
