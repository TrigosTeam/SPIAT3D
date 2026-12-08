# Calculate prevalence gradient of 3D grid metrics.

This functions calculates the 'prevalence gradient', or equivalently,
the proportion of rectangular prisms of the 3D grid metrics that have a
value above the required threshold, for a gradient of thresholds.

## Usage

``` r
calculate_prevalence_gradient3D(
  grid_metrics,
  metric_colname,
  show_AUC = TRUE,
  plot_image = TRUE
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

- show_AUC:

  A logical indicating whether to print out the prevalence gradient AUC
  value. Defaults to TRUE.

- plot_image:

  A logical indicating whether to plot a line graph showing prevalence
  vs threshold values. Defaults to TRUE.

## Value

A data frame containing the prevalence values for each threshold.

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

# Get prevalence gradient from cell proportion grid metrics
prevalence_gradient <- calculate_prevalence_gradient3D(
    grid_metrics = cell_prop_grid_metrics,
    metric_colname = "proportion",
    show_AUC = TRUE,
    plot_image = TRUE
)
#> Error: object 'cell_prop_grid_metrics' not found
```
