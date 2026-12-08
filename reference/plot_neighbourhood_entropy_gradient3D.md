# Function to plot neighbourhood entropy gradient data.

This function plots the neighbourhood entropy gradient data as a line
graph, showing average neighbourhood entropy vs radius.

## Usage

``` r
plot_neighbourhood_entropy_gradient3D(
  neighbourhood_entropy_gradient_df,
  reference_cell_type = NULL
)
```

## Arguments

- neighbourhood_entropy_gradient_df:

  A data frame obtained from the output of
  calculate_neighbourhood_entropy_gradient3D function.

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

# Calculate neighbourhood entropy gradient from simulated spe
result <- calculate_neighbourhood_entropy_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_neighbourhood_entropy_gradient3D(
    neighbourhood_entropy_gradient_df = result,
    reference_cell_type = "Tumour"
)
#> Error: object 'result' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
