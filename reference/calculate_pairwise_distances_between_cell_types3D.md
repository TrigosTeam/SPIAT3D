# Calculate pairwise distances between cell types in 3D spatial data.

This function calculates the pairwise distances between different cell
types in a 3D SpatialExperiment object. It allows you to specify a
subset of cell types to analyse and provides the option to summarise the
results and plot violin plots of the pairwise distances between cell
types.

## Usage

``` r
calculate_pairwise_distances_between_cell_types3D(
  spe,
  cell_types_of_interest = NULL,
  feature_colname,
  show_summary = TRUE,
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

  A character vector specifying the cell types of interest. If NULL, all
  cell types in the `feature_colname` column will be considered.
  Defaults to NULL.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

- show_summary:

  A logical indicating whether to print a summary of the pairwise
  distances for each cell type pair. Defaults to TRUE.

- plot_image:

  A logical indicating whether to plot violin plots of the pairwise
  distances between cell type pairs. Defaults to TRUE.

## Value

A data frame containing information about the reference cell, target
cell, and the distance between them for all reference and target cells
and for each cell type pair.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

pairwise_distances <- calculate_pairwise_distances_between_cell_types3D(
    spe = simulated_spe,
    cell_types_of_interest = c("Tumour", "Immune"),
    feature_colname = "Cell.Type",
    show_summary = TRUE,
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found
```
