# Find cell clusters in 3D spatial data using grid based clustering algorithm.

This function finds cell clusters in a 3D SpatialExperiment object using
the grid based clustering algorithm.

## Usage

``` r
grid_based_clustering3D(
  spe,
  cell_types_of_interest,
  n_splits,
  minimum_cells_in_cluster,
  feature_colname,
  plot_image = TRUE
)
```

## Arguments

- spe:

  A SpatialExperiment object containing 3D spatial information for the
  cells. Naming of spatial coordinates MUST be "Cell.X.Position",
  "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate,
  y-coordinate and z-coordinate of each cell.

- cell_types_of_interest:

  A character vector specifying the cell types of interest. Clusters
  containing only these cells will be found.

- n_splits:

  A positive numeric integer specifying the number splits used to divide
  the x-axis, y-axis and z-axis.

- minimum_cells_in_cluster:

  A positive numeric. Clusters identified which have less than this
  specified value are relabelled as not a cluster.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

- plot_image:

  A logical indicating whether to plot 3D spatial data with grid based
  clusters. Defaults to TRUE.

## Value

The same 3D SpatialExperiment object used as input for spe, with an
added column in the `colData` slot to specify which grid based cluster
each cell belongs to, and added metadata containing information needed
to plot the grid based clusters.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

grid_based_spe <- grid_based_clustering3D(
    spe = simulated_spe,
    cell_types_of_interest = c("Tumour", "Immune"),
    n_splits = 10,
    minimum_cells_in_cluster = 30,
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found
```
