# Function to plot cells in 3D spatial data.

This functions plots the cells of 3D spatial data in a 3D
SpatialExperiment Object.

## Usage

``` r
plot_cells3D(spe, plot_cell_types = NULL, plot_colours = NULL, feature_colname)
```

## Arguments

- spe:

  A SpatialExperiment object containing 3D spatial information for the
  cells. Naming of spatial coordinates MUST be "Cell.X.Position",
  "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate,
  y-coordinate and z-coordinate of each cell.

- plot_cell_types:

  A string vector specifying the cell types to plot. If NULL, all cell
  types in the `feature_colname` column will be considered. Defaults to
  NULL.

- plot_colours:

  A string vector specifying the colours of the cell types when
  plotting. Must match the number of cell types specified in
  `plot_cell_types`. If NULL, the viridis color pallete will be used.
  Defaults to NULL.

- feature_colname:

  A string specifying the name of the column in the `colData` slot of
  the SpatialExperiment object that contains the cell type information.

## Value

A Plotly object plotting the cells of the 3D SpatialExperiment Object.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

fig <- plot_cells3D(
    spe = simulated_spe,
    plot_cell_types = c("Tumour", "Immune", "Endothelial", "Others"),
    plot_colours = c("orange", "skyblue", "tomato", "lightgray"),
    feature_colname = "Cell.Type"
)
#> Error: object 'simulated_spe' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
