# Calculate cells in neighbourhood gradient on 3D spatial data.

This function calculates the cells in neighbourhood gradient on a 3D
SpatialExperiment Object. This metric finds the proportion of target
cells around each reference cell, for each target cell type, and
calculates the average proportion across all radii.

## Usage

``` r
calculate_cells_in_neighbourhood_gradient3D(
  spe,
  reference_cell_type,
  target_cell_types,
  radii,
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

- reference_cell_type:

  A string specifying the reference cell type.

- target_cell_types:

  A character vector specifying the target cell types.

- radii:

  A positive, ascending numeric vector specifying the set of radius
  values to calculate over a gradient.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

- plot_image:

  A logical indicating whether to plot cells in neighbourhood gradient
  as a line graph. Defaults to TRUE.

## Value

A data frame containing the average cells in neighbourhood values for
each target cell type (columns) across each radii (rows).

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

result <- calculate_cells_in_neighbourhood_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found
```
