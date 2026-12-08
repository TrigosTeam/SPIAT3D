# Function to plot alpha hull clusters in 3D spatial data.

This functions plots the cells of 3D spatial data and also displays the
alpha cluster clusters in a 3D SpatialExperiment Object where alpha hull
clusters have already been identified.

## Usage

``` r
plot_alpha_hull_clusters3D(
  spe_with_alpha_hull,
  plot_cell_types = NULL,
  plot_colours = NULL,
  feature_colname
)
```

## Arguments

- spe_with_alpha_hull:

  A SpatialExperiment object containing 3D spatial information for the
  cells. Naming of spatial coordinates MUST be "Cell.X.Position",
  "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate,
  y-coordinate and z-coordinate of each cell. It must also contain the
  cell clustering information, obtained by passing the SpatialExperiment
  object through the alpha_hull_clustering3D function.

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

A Plotly object plotting the cells and alpha hull clusters of the 3D
SpatialExperiment Object.

## Examples

``` r
# Get simulated SpatialExperiment object to use as an example for analysis
simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#> Warning: cannot open compressed file '', probable reason 'No such file or directory'
#> Error in gzfile(file, "rb"): cannot open the connection

# Get alpha hull clusters
alpha_hull_spe <- alpha_hull_clustering3D(
    spe = simulated_spe,
    cell_types_of_interest = c("Tumour", "Immune"),
    alpha = 8,
    minimum_cells_in_cluster = 5,
    feature_colname = "Cell.Type",
    plot_image = FALSE
)
#> Error: object 'simulated_spe' not found

# Plot
fig <- plot_alpha_hull_clusters3D(
    spe_with_alpha_hull = alpha_hull_spe,
    plot_cell_types = NULL,
    plot_colours = NULL,
    feature_colname = "Cell.Type"
)
#> Error: object 'alpha_hull_spe' not found

methods::show(fig)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'show': object 'fig' not found
```
