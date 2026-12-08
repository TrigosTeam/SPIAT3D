# Calculate grid metrics in 3D spatial data.

This functions divides a 3D SpatialExperiment Object into a 3D grid of
rectangular prisms. The number and types of cells in each rectangular
prism and the coordinate of each rectangular prism is calculated. The is
a supporting function used in calculate_cell_proportion_grid_metrics3D,
calculate_entropy_grid_metrics3D and grid_based_clustering3D.

## Usage

``` r
get_spe_grid_metrics3D(spe, n_splits, feature_colname)
```

## Arguments

- spe:

  A SpatialExperiment object containing 3D spatial information for the
  cells. Naming of spatial coordinates MUST be "Cell.X.Position",
  "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate,
  y-coordinate and z-coordinate of each cell.

- n_splits:

  A positive numeric integer specifying the number of splits used to
  divide the x-axis, y-axis and z-axis.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A list containing the number and type of cells in each rectangular
prism, and the coordinate of each rectangular prism.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

spe_with_grid_metrics <- get_spe_grid_metrics3D(
    spe = simulated_spe,
    n_splits = 10,
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found
```
