# install packages
pkg <- c("poppr", "mmod", "magrittr", "treemap")
install.packages(pkg, repos = "http://cran.rstudio.com", dependencies = TRUE)

# load library
library("poppr")

# read microsatelite file
file.name <- "data/monopop.csv"
monopop <- read.genalex(file.name)



