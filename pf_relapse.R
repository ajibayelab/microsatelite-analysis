install.packages("pacman")

# Install and load packages
pkg <- as.vector(c("poppr", "pegas", "ade4", "dplyr", "ggplot"))
pacman::p_load(pkg, character.only = TRUE)

pf <- read.genalex("data/plasmodiumfalciparum.csv")

# generate genotype accumulation curve
gac <- genotype_curve(pf, sample = 1000, quiet = TRUE)

it <- info_table(pf, type = "missing", plot = TRUE)

# calculate genotypic diversity
poppr(pf)

# compute AMOVA
pf.amova <- poppr.amova(pf, ~Pop)
pf.amova.cc <- poppr.amova(pf, ~pop, clonecorrect = TRUE)

# compute complexity of infection
# Extract genotype data
genotypes <- tab(pf) # Genotype matrix

# Compute allele frequencies
allele_freq <- apply(genotypes, 2, function(x) {
  freq <- table(x) / sum(table(x))
  return(freq)
})


# calculate complexity of infection per loci for
# each population

do.moi <- function(genotype.column) {
  unique.alleles <- unique(na.omit(genotype.column))
  length(unique.alleles)
}

do.coi <- function(genotype.column) {
  allele.freq <- table(na.omit(genotype.column)) / sum(table(na.omit(genotype.column)))
  heterozygosity <- 1 - sum(allele.freq^2)
  coi <- 1 / (1 - heterozygosity)
  return(coi)
}

populations <- unique(pf$pop)
for (population in populations) { # Loop through all the population
  filtered.data <- popsub(pf, sublist = population)
  genotype.data <- filtered.data@tab

  # compute COI using MOI
  loci_moi <- apply(genotype.data, 2, do.moi)

  # compute coi
  loci_coi <- apply(genotype.data, 2, do.coi)

  locus_results <- data.frame(
    Locus = colnames(genotype.data),
    MOI = loci_moi,
    COI = loci_coi
  )
  # Extract base locus names
  locus_base <- gsub("\\..*", "", locus_results$Locus)  # Remove everything after the first dot
  locus_results$BaseLocus <- locus_base

  # Aggregate MOI and COI by base locus
  locus_summary <- locus_results %>%
    group_by(BaseLocus) %>%
    summarise(
      MOI = mean(MOI, na.rm = TRUE),  # Average MOI across alleles
      COI = mean(COI, na.rm = TRUE)   # Average COI across alleles
    )

  # Display summarized results
  print(sprintf("%s coi:", population))
  print(locus_summary)

  # Barplot for COI by locus
  barplot(locus_summary$COI, names.arg = locus_summary$BaseLocus,
          main = "Complexity of Infection (COI) by Locus",
          xlab = "Locus", ylab = "COI", col = "lightblue", las = 2)
}

# compuute allele frequencies number of alleles per locus, allelic diversity withinn each population
# and allele frequencies per locus per population
num.alleles <- nAll(pf)

# Calculate allele frequencies
allele_freqs <- rraf(pf, by_pop = TRUE)

# Extract base locus names
locus_names <- gsub("\\..*", "", colnames(allele_freqs))  # Remove allele suffix

# Summarize frequencies by locus
locus_freqs <- apply(allele_freqs, 1, function(row) {
  tapply(row, locus_names, sum)  # Sum frequencies for each locus
})

# Transpose to get loci as columns
locus_freqs <- t(locus_freqs)

# Display the result
print(locus_freqs)
s.populations <- seppop(pf)
allele.freq.by.pop <- lapply(s.populations, function(pop) tab(pop, freq = TRUE))

ls.pop <- seppop(pf) %>% lapply(locus_table)

# reinfection and recrudescence
loci.name <- locNames(pf)
pre.loci <- grep("0", loci.name, value = TRUE)
post.loci <- grep("R", loci.name, value = TRUE)

initial.pf <- pf[loc = pre.loci]
relapse.pf <- pf[, loc = post.loci]

# genetic distance
combined.data <- repool(initial.pf, relapse.pf)
distance.matrix <- prevosti.dist(combined.data)
dm <- as.matrix(distance.matrix)
heatmap(as.matrix(distance.matrix),
        main = "Genetic Distance Between Pre- and Post-Treatment Samples",
        xlab = "Samples", ylab = "Samples", col = heat.colors(10), key = TRUE, key.title = "Distance", key.xlab = "Genetic Distance")

# clustering analysis
clusters <- find.clusters(combined.data, max.n.clust = 2)
g <- scatter(x = dapc(combined.data, clusters$grp), posi.da = "bottomright", scree.pca = TRUE)

# amova
pop(combined.data) <- rep(c("initial", "relapse"), c(nInd(initial.pf), nInd(relapse.pf)))
# Perform AMOVA
amova_results <- poppr.amova(combined.data, ~pop)

# Display results
print(amova_results)

# Test significance of AMOVA
amova_test <- randtest(amova_results, nrepet = 999)
print(amova_test)
