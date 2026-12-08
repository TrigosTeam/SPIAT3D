# Apply all cell colocalization metrics (gradient version) on 3D spatial data.

This function finds the output of all cell colocalization metrics
(gradient version) on a 3D SpatialExperiment Object. Metrics include:
mixing score, normalized mixing score, neighbourhood counts, cells in
neighbourhood, neighbourhood entropy, cross K, cross L, cross G, fast
co-occurrence.

## Usage

``` r
calculate_all_gradient_cc_metrics3D(
  spe,
  reference_cell_type,
  target_cell_types,
  radii,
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

- target_cell_types:

  A character vector specifying the target cell types.

- radii:

  A positive, ascending numeric vector specifying the set of radius
  values used to calculate each metric over a gradient.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A list containing the output of each metric, for each applicable
reference-target cell pair.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

result <- calculate_all_gradient_cc_metrics3D(
    spe = simulated_spe,
    reference_cell_type = "Tumour",
    target_cell_types = c("Tumour", "Immune"),
    radii = seq(20, 100, 10),
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found
```
