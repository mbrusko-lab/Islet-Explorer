args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
builder <- new.env()
sys.source(args[[1]], envir=builder)
geometry <- sf::st_read(builder$release_geometry_dsn(args[[2]]), quiet=TRUE,
                        options="ARRAY_AS_STRING=YES", promote_to_multi=FALSE)
sf::st_crs(geometry) <- NA
sf::st_write(geometry,args[[3]],layer="segmentation",driver="GPKG",
             layer_options="SPATIAL_INDEX=YES",quiet=TRUE)
