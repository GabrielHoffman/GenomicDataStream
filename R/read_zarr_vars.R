
# library(Rarr)
# library(ZarrArray)
# library(DelayedDataFrame)
# library(parallel)

# Helper: read one obs variable — auto-detects categorical vs continuous

#' @importFrom Rarr read_zarr_array
#' @importFrom ZarrArray ZarrArray
read_var <- function(zarr_path, field, variable) {
  var_path <- file.path(zarr_path, field, variable)
  
  has_subpath <- function(...) file.exists(file.path(var_path, ...))  
  
  if (has_subpath("categories") && has_subpath("codes")) {
    # Categorical
    cats_path  <- file.path(var_path, "categories")
    cats  <- read_zarr_array(cats_path)

    codes_path <- file.path(var_path, "codes")
    codes <- read_zarr_array(codes_path)

    idx   <- codes + 1L
    idx[codes == -1L] <- NA
    factor(cats[idx], levels = cats)
    
  } else if (has_subpath("values") && has_subpath("mask")) {
    # Nullable boolean
    values_path <- file.path(var_path, "values")
    values <- as.logical(as.vector(read_zarr_array(values_path)))

    mask_path <- file.path(var_path, "mask")
    mask   <- read_zarr_array(mask_path)

    values[mask] <- NA
    values
    
  } else {
    # Continuous / plain array
    tryCatch(
      ZarrArray(var_path),
      error = function(e){
        warning(paste0("Cannot read: ", field, "/", variable))
        NULL
    })
  }
}

# Read all variables into a DelayedDataFrame
#' @importFrom parallel mclapply
#' @importFrom DelayedDataFrame DelayedDataFrame
#' @importFrom Rarr zarr_overview
read_zarr_vars <- function(zarr_path, field, targets, ncores=1) {

  # clean path string
  zarr_path <- gsub("//", "/", zarr_path)
  zarr_path <- gsub("/$", "", zarr_path)

  obs_path <- file.path(zarr_path, field)
  
  # List all variables 
  overview <- zarr_overview(zarr_path, as_data_frame = TRUE)

  if( ! all(overview$zarr_format == 3) ){
    stop("Only zarr v3 is supported")
  }

  # get variable names
  overview$path <- sub(paste0("^", path.expand(zarr_path)), "", overview$path, fixed=FALSE)

  # entries to keep in field
  overview$path <- gsub("^/", "", overview$path)
  keep <- grepl(paste0(field, "/"), overview$path)

  # variable names
  target_vars <- overview$path[keep]
  target_vars <- gsub(paste0("^", field, "/"), "", target_vars)
  target_vars <- gsub("/categories", "", target_vars)
  target_vars <- gsub("/codes", "", target_vars)
  target_vars <- gsub("/mask", "", target_vars)
  target_vars <- gsub("/values", "", target_vars)
  target_vars <- unique(target_vars)
  
  if( ! missing(targets) ){
    target_vars <- intersect(target_vars, targets)
  }

  if( length(target_vars) == 0){
    # return empty result
    return(list())
  }

  # read variables in parallel
  cols <- mclapply(target_vars, function(v){
    read_var(zarr_path, field, v)
  }, mc.cores=ncores)
  names(cols) <- target_vars

  cols
}
