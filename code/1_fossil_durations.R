# Example data from divDyn
library(divDyn)

# coral dataset
data(corals)

# FAD-LAD
fl <- fadlad(corals, bin="stg", tax="genus")

# a simple data frame
View(fl)

# Histogram
hist(fl$duration, breaks=15)
