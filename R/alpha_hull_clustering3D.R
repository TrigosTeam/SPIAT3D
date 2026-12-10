#' @title Find cell clusters in 3D spatial data using alpha hull clustering
#'     algorithm.
#'
#' @description This function finds cell clusters in a 3D SpatialExperiment
#'     object using the alpha hull clustering algorithm.
#'
#' @param spe A SpatialExperiment object containing 3D spatial information for
#'     the cells. Naming of spatial coordinates MUST be "Cell.X.Position",
#'     "Cell.Y.Position", "Cell.Z.Position" for the x-coordinate, y-coordinate
#'     and z-coordinate of each cell.
#' @param cell_types_of_interest A character vector specifying the cell types of
#'     interest. Clusters containing only these cells will be found.
#' @param alpha A positive numeric. A smaller alpha value results in clusters
#'     with more intricate borders. A large alpha value results in clusters with
#'     smooth and simple boundaries.
#' @param minimum_cells_in_cluster A positive numeric. Clusters identified which
#'     have less than this specified value are relabelled as not a cluster.
#' @param feature_colname A string specifying the name of the column in the
#'     `colData` slot of the SpatialExperiment object that contains the cell
#'     type information.
#' @param plot_image A logical indicating whether to plot 3D spatial data with
#'     alpha hull clusters. Defaults to TRUE.
#'
#' @return The same 3D SpatialExperiment object used as input for spe, with an
#'     added column in the `colData` slot to specify which alpha hull cluster
#'     each cell belongs to, and added metadata containing information needed to
#'     plot the alpha hull clusters.
#'
#' @examples
#' \dontrun{
#' # Get simulated SpatialExperiment object to use as an example for analysis
#' simulated_spe <- readRDS(system.file("extdata", "simulated_spe.rds", package = "SPIAT3D"))
#'
#' # Alpha hull clustering depends on alphashape3d package, which depends on rgl
#' # package, and you might need to run this code, as newer mac versions don't
#' # support rgl.
#' if (Sys.info()[["sysname"]] == "Darwin") {
#'    options(rgl.useNULL = TRUE)
#'    options(rgl.printRglwidget = TRUE)
#' }
#'
#' # Alpha hull clustering
#' alpha_hull_spe <- alpha_hull_clustering3D(
#'     spe = simulated_spe,
#'     cell_types_of_interest = c("Tumour", "Immune"),
#'     alpha = 8,
#'     minimum_cells_in_cluster = 5,
#'     feature_colname = "Cell.Type",
#'     plot_image = TRUE
#' )
#' }
#'
#' @export

alpha_hull_clustering3D <- function(spe,
                                    cell_types_of_interest,
                                    alpha,
                                    minimum_cells_in_cluster,
                                    feature_colname,
                                    plot_image = TRUE) {

    if (!requireNamespace("alphashape3d", quietly = TRUE)) {
        stop(
            "The alphashape3d package is required for this function.",
            call. = FALSE
        )
    }

    # Check input parameters
    if (!is(spe, "SpatialExperiment")) {
        stop("`spe` is not a SpatialExperiment object.")
    }
    # Check if there are empty strings or string of only spaces in 'cell_types_of_interest'
    if (length(spe[[feature_colname]][trimws(spe[[feature_colname]]) == ""]) > 0) {
        stop("spe cannot contain cell types that are an empty string or a string of only spaces.")
    }

    ## Check cell types of interest are found in the spe object
    unknown_cell_types <- setdiff(cell_types_of_interest, spe[[feature_colname]])
    if (length(unknown_cell_types) != 0) {
        stop(paste("The following cell types in cell_types_of_interest are not found in the spe object:\n   ",
                   paste(unknown_cell_types, collapse = ", ")))
    }
    if (!(is.numeric(alpha) && length(alpha) == 1 && alpha > 0)) {
        stop("`alpha` is not a positive numeric.")
    }
    if (!(is.integer(minimum_cells_in_cluster) && length(minimum_cells_in_cluster) == 1 || (is.numeric(minimum_cells_in_cluster) && length(minimum_cells_in_cluster) == 1 && minimum_cells_in_cluster > 0 && minimum_cells_in_cluster%%1 == 0))) {
        stop("`minimum_cells_in_cluster` is not a positive integer.")
    }
    if (!is.character(feature_colname)) {
        stop("`feature_colname` is not a character.")
    }
    if (is.null(spe[[feature_colname]])) {
        stop(paste("No column called", feature_colname, "found in spe object."))
    }
    if (!is.logical(plot_image)) {
        stop("`plot_image` is not a logical (TRUE or FALSE).")
    }

    ## Subset for the chosen cell_types_of_interest
    spe_subset <- spe[ , spe[[feature_colname]] %in% cell_types_of_interest]
    spe_subset_coords <- spatialCoords(spe_subset)

    ## Get the alpha hull
    alpha_hull <- alphashape3d::ashape3d(as.matrix(spe_subset_coords), alpha = alpha)

    if (sum(alpha_hull$triang[, 9]) == 0) stop("alpha value is too small? No alpha hulls identified")

    ## Determine which alpha hull cluster each cell_type_of_interest belongs to
    alpha_hull_clusters <- alphashape3d::components_ashape3d(alpha_hull)

    ## Convert spe object to data frame
    df <- data.frame(spatialCoords(spe), colData(spe))

    df_cell_types_of_interest <- df[df[[feature_colname]] %in% cell_types_of_interest, ]
    df_other_cell_types <- df[!(df[[feature_colname]] %in% cell_types_of_interest), ]

    df_cell_types_of_interest$alpha_hull_cluster <- alpha_hull_clusters
    df_other_cell_types$alpha_hull_cluster <- 0

    ## Ignore cell_types_of_interest which belong to an alpha hull cluster with less than minimum_cells_in_cluster
    alpha_hull_clusters_table <- table(alpha_hull_clusters)
    maximium_alpha_hull_cluster <- Position(function(x) x < minimum_cells_in_cluster, alpha_hull_clusters_table)
    maximium_alpha_hull_cluster <- as.numeric(names(alpha_hull_clusters_table[maximium_alpha_hull_cluster]))

    if (!is.na(maximium_alpha_hull_cluster) && maximium_alpha_hull_cluster != -1) {
        spe_subset_coords <- spe_subset_coords[alpha_hull_clusters >= 1 & alpha_hull_clusters < maximium_alpha_hull_cluster, ]

        df_cell_types_of_interest$alpha_hull_cluster <- ifelse(alpha_hull_clusters >= 1 & alpha_hull_clusters < maximium_alpha_hull_cluster,
                                                               alpha_hull_clusters, 0)

        ## Get the alpha hull again...
        alpha_hull <- alphashape3d::ashape3d(as.matrix(spe_subset_coords), alpha = alpha)
    }

    ## Convert data frame to spe object
    df <- rbind(df_cell_types_of_interest, df_other_cell_types)

    spe <- SpatialExperiment(
        assay = matrix(data = NA, nrow = 0, ncol = nrow(df)),
        colData = df,
        spatialCoordsNames = c("Cell.X.Position", "Cell.Y.Position", "Cell.Z.Position"),
        metadata = spe@metadata)

    ## Get the information of the vertices and faces of the alpha hull (what 3 vertices make up each face triangle?)
    vertices <- alpha_hull$x
    faces <- alpha_hull$triang[alpha_hull$triang[, 9] == 2, c("tr1", "tr2", "tr3")]
    spe@metadata$alpha_hull <- list(vertices = vertices, faces = faces, ashape3d_object = alpha_hull)

    ## Plot
    if (plot_image) {
        fig <- plot_alpha_hull_clusters3D(spe, feature_colname = feature_colname)
        show(fig)
    }

    return(spe)
}
