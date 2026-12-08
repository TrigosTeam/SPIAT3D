# Calculate cross G on 3D spatial data.

This function calculates the cross G on a 3D SpatialExperiment Object.
This metric finds the proportion of reference cells which have at least
one interaction with a target cell as well as the expected cross G
values if the 3D spatial data followed a complete spatial randomness
pattern. This is calculated for a single radius value.

## Usage

``` r
calculate_cross_G3D(
  spe,
  reference_cell_type,
  target_cell_type,
  radius,
  feature_colname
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

- radius:

  A positive numeric specifying the radius value.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A data frame containing observed and expected cross G value.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

result <- calculate_cross_G3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_type = "Immune",
    radius = 5,
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found
```
