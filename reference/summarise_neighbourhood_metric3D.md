# Summarise neighbourhood metric data.

This function summarises the data from either neighbourhood counts,
cells in neighbourhood or neighbourhood entropy, showing, min, max,
median and standard deviation for each reference and target cell type
pair.

## Usage

``` r
summarise_neighbourhood_metric3D(neighbourhood_metric_df)
```

## Arguments

- neighbourhood_metric_df:

  A data frame obtained from the output of either the
  calculate_neighbourhood_counts3D, calculate_cells_in_neighbourhood3D
  or calculate_neighbourhood_entropy3D function.

## Value

A data frame containing the summarised data.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate neighbourhood counts from simulated spe
result <- calculate_neighbourhood_counts3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radius = 30,
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found

# Get summary
neighbourhood_counts_summary <- summarise_neighbourhood_metric3D(
    neighbourhood_metric_df = result
)
#> Error: object 'result' not found

print(neighbourhood_counts_summary)
#> Error: object 'neighbourhood_counts_summary' not found
```
