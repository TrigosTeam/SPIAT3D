# Plot 3D grid metrics (continuous method).

This functions plots the 3D grid metrics, showing the proportion/entropy
values of each rectangular prism using a continuous color scale for the
proportion/entropy values.

## Usage

``` r
plot_grid_metrics_continuous3D(grid_metrics, metric_colname)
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

## Value

A Plotly object containing the 3D grid metrics plot.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Get cell proportion grid metrics from simulated spe
cell_prop_grid_metrics <- calculate_cell_proportion_grid_metrics3D(
    spe = simulated_spe,
    n_splits = 10,
    reference_cell_types = c("Tumour"),
    target_cell_types = c("Immune"),
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_grid_metrics_continuous3D(
    grid_metrics = cell_prop_grid_metrics,
    metric_colname = "proportion"
)
#> Error: object 'cell_prop_grid_metrics' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
