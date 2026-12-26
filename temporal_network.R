# Temporal co-occurrence network from an OTU table
#
# Builds one Spearman correlation network per time point and combines them
# into a single dynamic network with the networkDynamic package.
#
# Input
#   otu_table.csv   first column OTU_ID, one column per sample
#   metadata.csv    columns sample_id and DAT (sampling time, numeric)
#
# Main objects created
#   edge_list         all edges, with weight and time point
#   dynamic_network   networkDynamic object
#
# Packages: install.packages(c("dplyr", "network", "networkDynamic"))

library(dplyr)
library(network)
library(networkDynamic)

## 1. Settings ---------------------------------------------------------------

otu_file      <- "otu_table.csv"
metadata_file <- "metadata.csv"
cor_threshold <- 0.2   # keep edges with |correlation| above this value

## 2. Load the data ----------------------------------------------------------

otu_table <- read.csv(otu_file)
metadata  <- read.csv(metadata_file)

# OTU counts with OTU IDs as row names
otu_data <- otu_table[, -1]
rownames(otu_data) <- otu_table$OTU_ID

# Keep only the samples present in both tables
metadata <- metadata %>% filter(sample_id %in% colnames(otu_data))
if (nrow(metadata) == 0) {
  stop("No sample_id in the metadata matches a column name in the OTU table.")
}

## 3. Correlation network for each time point --------------------------------

time_points <- sort(unique(metadata$DAT))
edge_lists  <- list()

for (time in time_points) {
  # Samples collected at this time point
  samples <- metadata %>% filter(DAT == time) %>% pull(sample_id)

  # Spearman correlation between OTUs
  cor_matrix <- cor(t(otu_data[, samples, drop = FALSE]),
                    method = "spearman", use = "pairwise.complete.obs")

  # Upper triangle only: each OTU pair once, no self-loops
  edges <- which(abs(cor_matrix) > cor_threshold & upper.tri(cor_matrix),
                 arr.ind = TRUE)

  edge_lists[[as.character(time)]] <- data.frame(
    source = rownames(cor_matrix)[edges[, 1]],
    target = rownames(cor_matrix)[edges[, 2]],
    weight = cor_matrix[edges],
    time   = rep(time, nrow(edges))
  )
}

edge_list <- bind_rows(edge_lists)
if (nrow(edge_list) == 0) {
  stop("No correlations above the threshold.")
}

# Number of edges at each time point
print(count(edge_list, time))

## 4. Build the temporal network ---------------------------------------------

# Base network with every OTU pair connected at one or more time points
base_edges   <- distinct(edge_list, source, target)
base_network <- network(base_edges, directed = FALSE)

# Each edge is active from its time point (onset) for one unit of time
vertex_names <- network.vertex.names(base_network)
edge_spells <- data.frame(
  onset    = edge_list$time,
  terminus = edge_list$time + 1,
  tail     = match(edge_list$source, vertex_names),
  head     = match(edge_list$target, vertex_names),
  weight   = edge_list$weight
)

# The correlation is stored as a time-varying edge attribute called "weight"
dynamic_network <- networkDynamic(
  base.net       = base_network,
  edge.spells    = edge_spells,
  create.TEAs    = TRUE,
  edge.TEA.names = "weight"
)

print(dynamic_network)
