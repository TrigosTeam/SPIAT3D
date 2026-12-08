# Algorithm to determine the volume of cell clusters in 3D spatial data.

This function finds the volume of cell clusters in a 3D
SpatialExperiment Object, where the cell clusters have already been
identified using an existing SPIAT3D cell clustering algorithm function.

## Usage

``` r
calculate_volume_of_clusters3D(spe, cluster_colname)
```

## Arguments

- spe:

  A SpatialExperiment object containing 3D spatial information for the
  cells. Naming of spatial coordinates MUST be "Cell.X.Position",
  "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate,
  y-coordinate and z-coordinate of each cell. It must also contain the
  cell clustering information, obtained by passing the SpatialExperiment
  object through one of the cell clustering algorithm functions in
  SPIAT3D (alpha_hull_clustering3D, grid_based_clustering3D,
  dbscan_clustering3D).

- cluster_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell clustering
  information. Should be 'alpha_hull_cluster', 'dbscan_cluster', or
  'grid_based_cluster'.

## Value

A data frame containing the volume of each cluster, using different
volume calculation methods, depending on the clustering method used.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Get dbscan clusters
dbscan_spe <- dbscan_clustering3D(
    spe = simulated_spe,
    cell_types_of_interest = c("Tumour", "Immune"),
    radius = 30,
    minimum_cells_in_radius = 10,
    minimum_cells_in_cluster = 30,
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found

volume_of_clusters <- calculate_volume_of_clusters3D(
    spe = dbscan_spe,
    cluster_colname = "dbscan_cluster"
)
#> Error: object 'dbscan_spe' not found

print(volume_of_clusters)
#> Error: object 'volume_of_clusters' not found
```
