# Calculate mixing scores on 3D spatial data.

This function calculates the mixing scores on a 3D SpatialExperiment
Object. See paper or cell colocalization metrics vignette on theory
behind mixing scores (I ain't explaining it here).

## Usage

``` r
calculate_mixing_scores3D(
  spe,
  reference_cell_types,
  target_cell_types,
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

- reference_cell_types:

  A character vector specifying the reference cell types.

- target_cell_types:

  A character vector specifying the target cell types.

- radius:

  A positive numeric specifying the radius value.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A data frame containing the mixing score values and associated
information for each valid reference and target cell type combination.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

result <- calculate_mixing_scores3D(
    spe = simulated_spe,
    reference_cell_types = c("Tumour", "Immune"),
    target_cell_types = c("Tumour", "Immune"),
    radius = 30,
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found
```
