#' @include generics.R
#' @importFrom methods callGeneric
#' @importFrom SeuratObject DefaultAssay
#' @importFrom Seqinfo seqinfo seqnames
NULL

# seqlevels(), seqlengths(), genome() and isCircular() work on GRangesAssay and
# Seurat objects through the Seqinfo methods for ANY, which call seqinfo()
#' @importFrom Seqinfo seqlengths
#' @export
Seqinfo::seqlengths

#' @importFrom Seqinfo genome
#' @export
Seqinfo::genome

#' @importFrom Seqinfo isCircular
#' @export
Seqinfo::isCircular

#' Access sequence information for GRangesAssay objects
#'
#' Methods for accessing the [Seqinfo::Seqinfo()] object information stored in a
#' [GRangesAssay-class] or Seurat object. [Seqinfo::seqlevels()],
#' [Seqinfo::seqlengths()], [Seqinfo::genome()] and [Seqinfo::isCircular()]
#' also work on these objects, through their `seqinfo` method.
#'
#' @name seqinfo-methods
#' @param x A [GRangesAssay-class] object
#'
#' @aliases seqinfo seqinfo,GRangesAssay-method
#' @seealso
#' * [seqinfo][Seqinfo::seqinfo] in the **Seqinfo** package.
#' * [GRangesAssay-class]
#' @exportMethod seqinfo
#' @concept seqinfo
setMethod(
  f = "seqinfo",
  signature = "GRangesAssay",
  definition = function(x) {
    seqinfo(x = granges(x = x))
  }
)

#' @aliases seqnames
#' @describeIn seqinfo-methods get method for GRangesAssay objects
#' @exportMethod seqnames
#' @concept seqinfo
setMethod(
  f = "seqnames",
  signature = "GRangesAssay",
  definition = function(x) {
    x <- granges(x = x)
    callGeneric()
  }
)

#' @describeIn seqinfo-methods get method for Seurat objects
#' @concept seqinfo
setMethod(
  f = "seqinfo",
  signature = "Seurat",
  definition = function(x) {
    assay <- DefaultAssay(object = x)
    seqinfo(x = x[[assay]])
  }
)

#' @describeIn seqinfo-methods get method for Seurat objects
#' @concept seqinfo
setMethod(
  f = "seqnames",
  signature = "Seurat",
  definition = function(x) {
    x <- granges(x = x)
    callGeneric()
  }
)

