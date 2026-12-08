# Calculate cell proportions in 3D spatial data.

This function calculates the proportions of different cell types in a 3D
SpatialExperiment object. It can optionally plot a bar chart of the cell
proportions.

## Usage

``` r
calculate_cell_proportions3D(
  spe,
  cell_types_of_interest = NULL,
  feature_colname,
  plot_image = TRUE
)
```

## Arguments

- spe:

  A SpatialExperiment object containing 3D spatial information for the
  cells.

- cell_types_of_interest:

  A character vector specifying the cell types of interest. If NULL, all
  cell types in the `feature_colname` column will be considered.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

- plot_image:

  A logical indicating whether to plot bar plots of the cell proportions
  of each cell type. Defaults to TRUE.

## Value

A data frame containing the cell types, their frequencies, proportions,
and percentages.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

cell_proportions <- calculate_cell_proportions3D(
    spe = simulated_spe,
    cell_types_of_interest = NULL,
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found

print(cell_proportions)
#> Error: object 'cell_proportions' not found
```
