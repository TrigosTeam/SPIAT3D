# Function to plot distances between cell types as a set of violin plots.

This function plots the distances between cell types data as violin
plots, showing the distances for each cell type pair.

## Usage

``` r
plot_distances_between_cell_types_violin3D(distances_df, scales = "free_x")
```

## Arguments

- distances_df:

  A data frame obtained from the output of the
  calculate_pairwise_distances_between_cell_types3D or
  calculate_minimum_distances_between_cell_types3D functions.

- scales:

  A string to control the facet wrap scales of the ggplot object. Either
  "fixed", "free_x", "free_y" or "free". Would not recommend "free_y".
  Defaults to "free_x".

## Value

A ggplot object containing the violin plots.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate minimum distances from simulated spe
minimum_distances <- calculate_minimum_distances_between_cell_types3D(
    spe = simulated_spe,
    cell_types_of_interest = NULL,
    feature_colname = "Cell.Type",
    show_summary = TRUE,
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_distances_between_cell_types_violin3D(
    distances_df = minimum_distances,
    scales = "free_x"
)
#> Error: object 'minimum_distances' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
