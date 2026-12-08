# Summarise distances between cell types.

This function summarises the distances between cell types data, showing
mean, min, max, median and standard deviation for each cell type pair.

## Usage

``` r
summarise_distances_between_cell_types3D(distances_df)
```

## Arguments

- distances_df:

  A data frame obtained from the output of the
  calculate_pairwise_distances_between_cell_types3D or
  calculate_minimum_distances_between_cell_types3D functions.

## Value

A data frame containing the summarised data.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate minimum distances between cells in simulated spe
minimum_distances <- calculate_minimum_distances_between_cell_types3D(
    spe = simulated_spe,
    cell_types_of_interest = NULL,
    feature_colname = "Cell.Type",
    show_summary = FALSE,
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Get summary
distances_summary <- summarise_distances_between_cell_types3D(
    distances_df = minimum_distances
)
#> Error: object 'minimum_distances' not found

print(distances_summary)
#> Error: object 'distances_summary' not found
```
