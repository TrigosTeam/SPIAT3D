# Calculate cross G gradient on 3D spatial data.

This function calculates the cross G gradient on a 3D SpatialExperiment
Object. This metric finds the proportion of reference cells which have
at least one interaction with a target cell as well as the expected
cross G values if the 3D spatial data followed a complete spatial
randomness pattern. This is calculated across all radii.

## Usage

``` r
calculate_cross_G_gradient3D(
  spe,
  reference_cell_type,
  target_cell_type,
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

- target_cell_type:

  A string specifying the target cell type.

- radii:

  A positive, ascending numeric vector specifying the set of radius
  values to calculate over a gradient.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

- plot_image:

  A logical indicating whether to plot cross G gradient as a line graph
  showing both the observed and expected cross G values. Defaults to
  TRUE.

## Value

A data frame containing observed and expected cross G values across each
radii (rows).

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

result <- calculate_cross_G_gradient3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_type = "Immune",
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type",
    plot_image = TRUE
)
#> Error: object 'simulated_spe' not found
```
