# install packages
pkg <- c("poppr", "mmod", "magrittr", "treemap")
install.packages(pkg, repos = "http://cran.rstudio.com", dependencies = TRUE)

# load library
library("poppr")
library("tools")

# read microsatelite file
zero.file.name <- "data/monopop.csv"
relapse.file.name <- "data/monopop.csv"

# sanity checks
if (!file.exists(zero.file.name) | !file.exists(relapse.file.name)) {
  print("You need to provide a valid relapse and day zero file")
  stop()
}

if (tools::file.ext(zero.file.name) != "csv" | tools::file.ext(relapse.file.name) != "csv") {
  print("Expected file format is csv")
  stop()
}

# read the files (hack version)
zero.df <- read.csv(zero.file.name)
relapse.df <- read.csv(relapse.file.name)

if (nrow(zero.df) != nrow(relapse.df)) {
  print(sprintf("Row count mismatch -> %v and %v", nrow(zero.df), nrow(relapse.df)))
  stop()
}

# generate genotype accumulation curve
zero.gac <- genotype_curve(zero.df, sample = 1000, quiet = TRUE)
relapse.gac <- genotype_curve(relapse.df, sample = 1000, quiet = TRUE)

# data check - allele frequencies, missing data and ploidy
zero.lt <- locus_table(zero.df)
relapse.lt <- locus_table(relapse.df)

zero.it <- info_table(zero.df, type="missing", plot=TRUE)
relapse.it <- info_table(relapse.df, type="missing", plot=TRUE)




zero.gac
relapse.gac






monopop <- read.genalex(file.name)
