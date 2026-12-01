
# library(Rarr)
# library(ZarrArray)
# library(DelayedDataFrame)
# library(parallel)

# Helper: read one obs variable — auto-detects categorical vs continuous

#' @importFrom Rarr read_zarr_array
#' @importFrom ZarrArray ZarrArray
read_var <- function(zarr_path, field, variable) {
  var_path <- file.path(zarr_path, field, variable)
  
  cats_path  <- file.path(var_path, "categories")
  codes_path <- file.path(var_path, "codes")
  
  is_categorical <- file.exists(cats_path) && file.exists(codes_path)
  
  if (is_categorical) {
    cats  <- read_zarr_array(cats_path)
    codes <- read_zarr_array(codes_path)
    idx   <- codes + 1L
    idx[codes == -1L] <- NA
    factor(cats[idx], levels = cats)
  } else {
    ZarrArray(var_path)
  }
}

# Read all variables into a DelayedDataFrame
#' @importFrom parallel mclapply
#' @importFrom DelayedDataFrame DelayedDataFrame
#' @importFrom Rarr zarr_overview
read_zarr_vars <- function(zarr_path, field, targets, ncores=1) {

  obs_path <- file.path(zarr_path, field)
  
  # List all variables 
  overview <- zarr_overview(zarr_path, as_data_frame = TRUE)

  overview$path <- gsub(path.expand(zarr_path), '', overview$path)

  # entries to keep in field
  overview$path <- gsub("^/", "", overview$path)
  keep <- grepl(paste0(field, "/"), overview$path)

  # variable names
  target_vars <- overview$path[keep]
  target_vars <- gsub(paste0("^", field, "/"), "", target_vars)
  target_vars <- gsub("/categories", "", target_vars)
  target_vars <- gsub("/codes", "", target_vars)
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
