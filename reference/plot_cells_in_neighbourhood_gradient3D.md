# Function to plot cells in neighbourhood gradient data.

This function plots the cells in neighbourhood gradient data as a line
graph, showing average cells in neighbourhood vs radius.

## Usage

``` r
plot_cells_in_neighbourhood_gradient3D(
  cells_in_neighbourhood_gradient_df,
  reference_cell_type = NULL
)
```

## Arguments

- cells_in_neighbourhood_gradient_df:

  A data frame obtained from the output of
  calculate_cells_in_neighbourhood_gradient3D function.

- reference_cell_type:

  A string specifying the reference cell type. If NULL, no reference
  cell type label will be showed on the plot. Defaults to NULL.

## Value

A ggplot object containing the line graph.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate cells in the neighbourhood gradient for simulated spe
result <- calculate_cells_in_neighbourhood_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_cells_in_neighbourhood_gradient3D(
    cells_in_neighbourhood_gradient_df = result,
    reference_cell_type = "Tumour"
)
#> Error: object 'result' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
