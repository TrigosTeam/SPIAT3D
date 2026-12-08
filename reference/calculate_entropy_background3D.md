# Calculate the background entropy of 3D spatial data.

This function calculates the background entropy of a 3D
SpatialExperiment object across a subset of cell types chosen by the
user.

## Usage

``` r
calculate_entropy_background3D(spe, cell_types_of_interest, feature_colname)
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

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A numeric representing the background entropy.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

background_entropy <- calculate_entropy_background3D(
    spe = simulated_spe,
    cell_types_of_interest = c("Tumour", "Immune"),
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found
```
