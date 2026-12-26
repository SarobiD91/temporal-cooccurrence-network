# Temporal Co-occurrence Network

R script for building temporal co-occurrence networks from OTU tables. Calculates a separate Spearman correlation network for each sampling time point and combines them into one dynamic network.

## Features

- One correlation network per time point
- Adjustable correlation threshold
- Keeps positive and negative correlations as edge weights
- Combined edge list with weight and time point
- `networkDynamic` object for temporal network analysis

## Requirements

- R
- dplyr
- network
- networkDynamic

```r
install.packages(c("dplyr", "network", "networkDynamic"))
```

## Input

Two CSV files in the working directory.

`otu_table.csv`: OTUs in rows, samples in columns

| OTU_ID | S1 | S2 | S3 |
|---|---|---|---|
| OTU1 | 120 | 98 | 143 |
| OTU2 | 15 | 22 | 9 |

`metadata.csv`: one row per sample

| sample_id | DAT |
|---|---|
| S1 | 0 |
| S2 | 0 |
| S3 | 7 |

`DAT` is the sampling time and must be numeric. Each time point needs several samples for the correlations to be meaningful.

## Usage

```r
source("temporal_network.R")
```

File names and the correlation threshold are set at the top of the script.

| Setting | Default | Description |
|---|---|---|
| `otu_file` | `otu_table.csv` | OTU table |
| `metadata_file` | `metadata.csv` | Sample metadata |
| `cor_threshold` | `0.2` | Minimum absolute correlation for an edge |

## Output

| Object | Description |
|---|---|
| `edge_list` | OTU pairs with correlation (`weight`) and time point (`time`) |
| `dynamic_network` | Dynamic network with edges active at their time points |

Extract the network at a single time point:

```r
network.extract(dynamic_network, at = 7)
```

## Notes

- Edges are selected by correlation strength only. No significance test is applied.
- Edges show association between OTUs, not direct interaction.
- OTUs with no edge at any time point are not included in the network.

## Author

Sarobi Das
