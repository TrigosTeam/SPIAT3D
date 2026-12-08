# Function to plot cross K gradient data.

This function plots the cross K gradient data as a line graph, showing
cross K vs radius.

## Usage

``` r
plot_cross_K_gradient3D(cross_K_gradient_df)
```

## Arguments

- cross_K_gradient_df:

  A data frame obtained from the output of the
  calculate_cross_K_gradient3D function.

## Value

A ggplot object containing the line graph.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate cross K gradient from simulated spe
result <- calculate_cross_K_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_cross_K_gradient3D(
    cross_K_gradient_df = result
)
#> Error: object 'result' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
