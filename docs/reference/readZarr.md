# Read Zarr as SingleCellExperiment

Read Zarr as SingleCellExperiment where counts and other fields are
file-backed

## Usage

``` r
readZarr(file, target = "X", ondisk = TRUE, verbose = FALSE, ncores = 1)
```

## Arguments

- file:

  Zarr file

- target:

  (default: `"X"`) name of the matrix to read

- ondisk:

  if `TRUE` (default), only stream count data into memory when needed.
  If `FALSE`, read count data into memory now as a `sparseMatrix`

- verbose:

  print messages

- ncores:

  number of cores to use for reading zarr files

## Value

`SingleCellExperiment`

## Examples

``` r
# read zip'ed zarr to zarr
getZarr <- function(zipfile, storeID){

  exdir <- file.path(tempdir(), "ZarrSparseMatrix-example")
  store <- file.path(exdir, storeID)
  if (!dir.exists(store)) {
    unzip(zipfile, exdir=exdir)
  }
  store
}

loc <- getZarr(system.file("extdata", "example_csc.zarr.zip", package = "GenomicDataStream"), "example_csc.zarr")

sce <- readZarr(loc)
#> Warning: Cannot read: uns/rank_genes_groups/logfoldchanges
#> Warning: Cannot read: uns/rank_genes_groups/names
#> Warning: Cannot read: uns/rank_genes_groups/pvals
#> Warning: Cannot read: uns/rank_genes_groups/pvals_adj
#> Warning: Cannot read: uns/rank_genes_groups/scores
#> Warning: Cannot read: uns/pca/params_var

sce
#> class: SingleCellExperiment 
#> dim: 100 50 
#> metadata(43): Bool Int ... umap/params/a umap/params/b
#> assays(1): counts
#> rownames(100): Gene000 Gene001 ... Gene098 Gene099
#> rowData names(11): dispersions dispersions_norm ... String total_counts
#> colnames(50): Cell000 Cell001 ... Cell048 Cell049
#> colData names(12): Float FloatNA ... IntNA leiden
#> reducedDimNames(2): X_pca X_umap
#> mainExpName: NULL
#> altExpNames(0):
```
