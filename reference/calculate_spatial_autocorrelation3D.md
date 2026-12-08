# Calculate spatial autocorrelation of 3D grid metrics.

This functions calculates the spatial autocorrelation of 3D grid
metrics, which quantifies the interaction of rectangular prisms with
similar proportion/entropy values in the 3D grid metrics.

## Usage

``` r
calculate_spatial_autocorrelation3D(
  grid_metrics,
  metric_colname,
  weight_method
)
```

## Arguments

- grid_metrics:

  A data frame containing the proportion/entropy and spatial information
  for each rectangular prism. Obtained from the output of the
  calculate_cell_proportion_grid_metrics3D and
  calculate_entropy_grid_metrics3D functions.

- metric_colname:

  A string specifying the name of the column in `grid_metrics`
  containing the proportion/entropy information. Should be 'proportion'
  or 'entropy'.

- weight_method:

  A string specifying the method to use to determining whether
  rectangular prisms are interacting or not, via a weight. A weight of 1
  means the rectangular prisms are interacting, while a weight 0 means
  they are not. Methods include "IDW" (inverse distance weighting),
  "rook" (adjacent rectangular prisms have a weight of 1, else 0), and
  "queen" (adjacent rectangular prisms, including diagonally, have a
  weight of 1, else 0).

## Value

A numeric representing the spatial autocorrelation value.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Get cell proportion grid metrics
cell_prop_grid_metrics <- calculate_cell_proportion_grid_metrics3D(
    spe = simulated_spe,
    n_splits = 10,
    reference_cell_types = c("Tumour"),
    target_cell_types = c("Immune"),
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found

# Calculate spatial autocorrelation from cell proportion grid metrics
spatial_autocorrelation <- calculate_spatial_autocorrelation3D(
    grid_metrics = cell_prop_grid_metrics,
    metric_colname = "proportion",
    weight_method = "queen"
)
#> Error: object 'cell_prop_grid_metrics' not found
```
