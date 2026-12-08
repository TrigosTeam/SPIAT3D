# Function to plot mixing scores gradient data.

This function plots the mixing scores gradient data as a line graph,
showing either mixing scores or normalised mixing scores vs radius.

## Usage

``` r
plot_mixing_scores_gradient3D(mixing_scores_gradient_df, metric = "MS")
```

## Arguments

- mixing_scores_gradient_df:

  A data frame obtained from the output of
  calculate_mixing_scores_gradient3D function.

- metric:

  A string specifying the chosen metric. Either "MS" (mixing score) or
  "NMS" (normalised mixing score).

## Value

A ggplot object containing the line graph.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Calculate mixing scores gradient from simulated spe
result <- calculate_mixing_scores_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_type = "Immune",
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_mixing_scores_gradient3D(
    mixing_scores_gradient_df = result,
    metric = "MS"
)
#> Error: object 'result' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
