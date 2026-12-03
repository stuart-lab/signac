#' Add DNA sequence motif information
#'
#' Construct a [Motif-class] object containing DNA sequence motif
#' information and add it to an existing Seurat object or ChromatinAssay.
#' If running on a Seurat object, `AddMotifs` will also run
#' [RegionStats()] to compute the GC content of each peak and store
#' the results in the feature metadata. PFMs or PWMs are matched to the genome
#' sequence using the [motifmatchr::matchMotifs()] function to construct a
#' matrix of motif positions in genomic regions.
#'
#' @param object A Seurat object or ChromatinAssay object
#' @param ... Additional arguments passed to other methods
#' @export AddMotifs
#' @rdname AddMotifs
#' @return When running on a `ChromatinAssay` or `Seurat` object,
#' returns a modified version of the input object. When running on a matrix,
#' returns a `Motif` object.
#' @seealso The **motifmatchr** package
AddMotifs <- function(object, ...) {
  UseMethod(generic = "AddMotifs", object = object)
}

#' Quantify aggregated genome tiles
#'
#' Quantifies fragment counts per cell in fixed-size genome bins across the
#' whole genome, then removes bins with less than a desired minimum number of
#' counts in the bin, then merges adjacent tiles into a single region.
#'
#' @param object A Seurat object or ChromatinAssay object
#' @param ... Additional arguments passed to other methods
#' @export AggregateTiles
#' @rdname AggregateTiles
AggregateTiles <- function(object, ...) {
  UseMethod(generic = "AggregateTiles", object = object)
}

#' Compute scATAC-seq QC metrics
#'
#' Wrapper function to run `fragtk qc` and add the metadata to the Seurat
#' object.
#'
#' @param object A [SeuratObject::Seurat] object, [ChromatinAssay5-class] object
#' , or path to a fragment file.
#' @param fragtk.path Path to `fragtk` executable. If NULL, try to find `fragtk`
#' automatically.
#' @param cells Cell barcodes, as they appear in the fragment file, to compute
#' QC metrics for. If NULL, use every barcode in the file. Only used when
#' `object` is a path to a fragment file; otherwise the cells stored in the
#' fragment object are used.
#' @param annotations [GenomicRanges::GRanges()] object containing
#' gene annotations. If `NULL`, attempt to extract this from the
#' [ChromatinAssay5-class] object if provided.
#' @param outdir Path for output directory
#' @param cleanup Remove output files created by fragtk
#' @param verbose Display messages
#' @param ... Arguments passed to other methods
#'
#' @return When run on a [SeuratObject::Seurat] object, returns the input
#' object with per-cell QC metrics added to the cell metadata. When run on a
#' [ChromatinAssay5-class], [Fragment2-class], or path to a fragment file,
#' returns a `data.frame` of per-cell QC metrics with cell barcodes as row
#' names. Column names correspond to the metrics produced by `fragtk qc`.
#'
#' @export ATACqc
#' @rdname ATACqc
ATACqc <- function(object, ...) {
  UseMethod(generic = "ATACqc", object = object)
}

#' Convert objects to a [ChromatinAssay5-class] object
#'
#' @param x An object to convert to class [ChromatinAssay5-class]
#' @param ... Arguments passed to other methods
#' @rdname as.ChromatinAssay5
#' @export as.ChromatinAssay5
as.ChromatinAssay5 <- function(x, ...) {
  UseMethod(generic = "as.ChromatinAssay5", object = x)
}

#' Convert objects to a [GRangesAssay-class] object
#'
#' @param x An object to convert to class [GRangesAssay-class]
#' @param ... Arguments passed to other methods
#' @rdname as.GRangesAssay
#' @export as.GRangesAssay
as.GRangesAssay <- function(x, ...) {
  UseMethod(generic = "as.GRangesAssay", object = x)
}

#' Convert objects to a [Fragment2-class] object
#'
#' @param x An object to convert to class [Fragment2-class]
#' @param ... Arguments passed to other methods
#' @rdname as.Fragment2
#' @export as.Fragment2
as.Fragment2 <- function(x, ...) {
  UseMethod(generic = "as.Fragment2", object = x)
}

#' Compute allele frequencies per cell
#'
#' Collapses allele counts for each strand and normalize by the total number of
#' counts at each nucleotide position.
#'
#' @param object A [SeuratObject::Seurat] object, Assay, or matrix
#' @param variants A character vector of informative variants to keep. For
#' example, `c("627G>A","709G>A","1045G>A","1793G>A")`.
#' @param ... Arguments passed to other methods
#'
#' @export
#' @return Returns a [SeuratObject::Seurat] object with a new assay
#' containing the allele frequencies for the informative variants.
AlleleFreq <- function(object, ...) {
  UseMethod(generic = "AlleleFreq", object = object)
}

#' Annotation
#'
#' Get the annotation from a [ChromatinAssay5-class] object
#'
#' @param ... Arguments passed to other methods
#' @return Returns a [GenomicRanges::GRanges()] object
#' if the annotation data is present, otherwise returns NULL
#' @rdname Annotation
#' @export Annotation
Annotation <- function(object, ...) {
  UseMethod(generic = "Annotation", object = object)
}

#' @param value A value to set. Can be `NULL`, to remove the current annotation
#' information, or a [GenomicRanges::GRanges()] object.
#'
#' @rdname Annotation
#' @export Annotation<-
#'
"Annotation<-" <- function(object, ..., value) {
  UseMethod(generic = "Annotation<-", object = object)
}

#' Bias
#'
#' Get the bias information from a [ChromatinAssay5-class] object
#'
#' @param ... Arguments passed to other methods
#' @return Returns a numeric vector or `NULL`
#' @rdname Bias
#' @export Bias
Bias <- function(object, ...) {
  UseMethod(generic = "Bias", object = object)
}

#' @param value A value to set. Can be `NULL`, to remove the current bias
#' information, or a numeric vector object.
#'
#' @rdname Bias
#' @export Bias<-
#'
"Bias<-" <- function(object, ..., value) {
  UseMethod(generic = "Bias<-", object = object)
}

#' Binarize counts
#'
#' Set counts >1 to 1 in a count matrix
#'
#' @param object A [SeuratObject::Seurat] object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat] object
#' @rdname BinarizeCounts
#' @export BinarizeCounts
BinarizeCounts <- function(object, ...) {
  UseMethod(generic = "BinarizeCounts", object = object)
}

#' Call peaks
#'
#' Call peaks using `MACS`. Fragment files linked to the specified assay will be
#' used to call peaks. If multiple fragment files are present, all will be used
#' in a single MACS invocation unless the `cells` or `group.by` parameters are
#' used. Returns the `.narrowPeak` MACS output as a [GenomicRanges::GRanges]
#' object.
#'
#' See <https://macs3-project.github.io/MACS/> for MACS documentation.
#'
#' If you call peaks using MACS3 please cite:
#' \doi{10.1186/gb-2008-9-9-r137}
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#'
#' @return Returns a [GenomicRanges::GRanges()] object
#' @rdname CallPeaks
#' @export CallPeaks
CallPeaks <- function(object, ...) {
  UseMethod(generic = "CallPeaks", object = object)
}

#' Set and get cell barcode information for a [Fragment2-class] object
#'
#' @param x A Seurat object
#' @param value A character vector of cell barcodes
#' @param ... Arguments passed to other methods
#' @export Cells<-
#' @concept assay
"Cells<-" <- function(x, ..., value) {
  UseMethod(generic = "Cells<-", object = x)
}

#' Convert between motif name and motif ID
#'
#' Converts from motif name to motif ID or vice versa. To convert common names
#' to IDs, use the `name` parameter. To convert IDs to common names, use
#' the `id` parameter.
#'
#' @param object A [SeuratObject::Seurat], [ChromatinAssay5-class], or
#' [Motif-class] object
#' @param ... Arguments passed to other methods
#'
#' @return Returns a character vector with the same length and order as the
#' input. Any names or IDs that were not found will be stored as `NA`.
#'
#' @rdname ConvertMotifID
#' @export ConvertMotifID
#'
ConvertMotifID <- function(object, ...) {
  UseMethod(generic = "ConvertMotifID", object = object)
}

#' Find variable features fitting LOESS
#'
#' Find highly variable features by fitting a locally polynomial regression
#' model to the log(mean) and log(variance) of downsampled features.
#'
#' This function is similar to the [Seurat::FindVariableFeatures()]
#' function (with `selection.method="vst"`), but downsamples the features
#' evenly across the range of mean values. This speeds up fitting of the loess
#' curve when the number of features is large.
#'
#' The function also provides the ability to combine ranking of features
#' according to their mean count and their residual variance, using a weighted
#' rank sum with weights set by the `weight.mean` parameter. This can help
#' to avoid selecting features with high residual variance but very low mean.
#'
#' @param object A [SeuratObject::Seurat] object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname FitMeanVar
#' @export FitMeanVar
FitMeanVar <- function(object, ...) {
  UseMethod(generic = "FitMeanVar", object = object)
}

#' Find most frequently observed features
#'
#' Find top features for a given assay based on total number of counts for the
#' feature. Can specify a minimum cell count, or a lower percentile
#' bound to determine the set of variable features. Running this function will
#' store the total counts and percentile rank for each feature in the feature
#' metadata for the assay. To only compute the feature metadata, without
#' changing the variable features for the assay, set `min.cutoff=NA`.
#'
#' @param object A [SeuratObject::Seurat] object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname FindTopFeatures
#' @export FindTopFeatures
FindTopFeatures <- function(object, ...) {
  UseMethod(generic = "FindTopFeatures", object = object)
}

#' Feature Matrix
#'
#' Construct a sparse feature x cell count matrix from one or more genomic
#' fragment files. Rows of the returned matrix correspond to features
#' (genomic intervals supplied in `features`) and columns correspond to cells.
#' Each entry records the number of fragments from that cell overlapping that
#' feature.
#'
#' # Counting
#'
#' Two counting schemes are supported:
#'
#' * Paired Insertion Counting (PIC, the default, `pic = TRUE`): each fragment
#'   contributes at most one count per feature, regardless of whether one or
#'   both insertion sites (fragment start and end) fall inside the feature.
#'   See Martens et al. (2024) \doi{10.1038/s41592-023-02103-7}.
#' * Insertion counting (`pic = FALSE`): each Tn5 insertion site is counted
#'   independently, so a fragment with both ends inside a feature contributes 2
#'   counts.
#'
#' # Backends
#'
#' Quantification is performed by one of two backends:
#'
#' * `fragtk` (default, `fragtk = TRUE`): fast, memory-efficient Rust
#'   implementation suitable for large feature sets or many fragment files.
#'   Requires the `fragtk` executable on `PATH` (or an explicit path passed as
#'   a character string to `fragtk`). See <https://crates.io/crates/fragtk>.
#' * R implementation (`fragtk = FALSE`): a pure-R path built on
#'   [Rsamtools::TabixFile()]. Lower overhead for small feature sets (for
#'   example, a handful of peaks) and useful when `fragtk` is not installed.
#'
#' # Dispatch
#'
#' `FeatureMatrix` is a generic function able to be called using multiple
#' inputs. Methods are provided for
#' [SeuratObject::Seurat], [ChromatinAssay5-class], [Fragment2-class], and for
#' a character fragment file path (`default`). Higher-level methods extract
#' the fragment information they need and delegate to the `default` method,
#' which operates directly on a single fragment file path.
#'
#' When multiple fragment files are associated with an assay (for example, a
#' merged dataset), each is quantified independently and the resulting
#' matrices are merged by adding counts for shared cells and features. Cells
#' that appear in only a subset of fragment files are still represented in the
#' output (zero-filled for the files in which they are absent).
#'
#' # On-disk output via BPCells
#'
#' Setting `bpcells = TRUE` writes the count matrix to disk in BPCells format
#' at `bpcells.dir` and returns a `BPCells::IterableMatrix` instead of an
#' in-memory sparse matrix. This is recommended for large datasets where the
#' dense count matrix would not fit in memory. With the `fragtk` backend, the
#' matrix is streamed from fragtk's 10x Matrix Market output into BPCells
#' without materializing a dense in-memory copy. With the R backend, the
#' matrix is built in memory first and then written out; the benefit there is
#' on-disk persistence, not reduced memory use. `bpcells.dir` is required when
#' `bpcells = TRUE` and must point to a directory that does not already exist
#' or is empty. Requires the `BPCells` package.
#'
#' @param object A [SeuratObject::Seurat] object, [ChromatinAssay5-class]
#' object, [Fragment2-class] object, or a character path to a tabix-indexed
#' fragment file.
#' @param ... Arguments passed to other methods.
#' @return If `bpcells = FALSE` (the default) returns a sparse feature x cell
#' [Matrix::CsparseMatrix-class]. If `bpcells = TRUE`, returns a
#' `BPCells::IterableMatrix` backed by an on-disk BPCells directory.
#' @seealso [GenomeBinMatrix()], [GeneActivity()], [CreateFragmentObject()],
#' [Fragment2-class].
#' @rdname FeatureMatrix
#' @export FeatureMatrix
FeatureMatrix <- function(object, ...) {
  UseMethod(generic = "FeatureMatrix", object = object)
}

#' Transcription factor footprinting analysis
#'
#' Compute the normalized observed/expected Tn5 insertion frequency
#' for each position surrounding a set of motif instances.
#'
#' @param object A [SeuratObject::Seurat] or [ChromatinAssay5-class] object
#' @param overwrite Logical; overwrite existing [RegionAggregation-class] object
#' with same name
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat] object
#' @rdname Footprint
#' @export Footprint
Footprint <- function(object, ...) {
  UseMethod(generic = "Footprint", object = object)
}

#' Get the Fragment objects
#'
#' @param ... Arguments passed to other methods
#' @return Returns a list of [Fragment2-class] objects. If there are
#' no [Fragment2-class] objects present, returns an empty list.
#' @rdname Fragments
#' @export Fragments
Fragments <- function(object, ...) {
  UseMethod(generic = "Fragments", object = object)
}

#' @param value A [Fragment2-class] object or list of Fragment objects. The
#' cells contained in each fragment object must be distinct from those in the
#' fragment objects already stored in the assay.
#'
#' @rdname Fragments
#' @export Fragments<-
#'
"Fragments<-" <- function(object, ..., value) {
  UseMethod(generic = "Fragments<-", object = object)
}

#' Compute Tn5 insertion bias
#'
#' Counts the Tn5 insertion frequency for each DNA hexamer.
#' @param object A [SeuratObject::Seurat] or [ChromatinAssay5-class] object
#' @param ... Arguments passed to other methods
#' @return Returns a Seurat object
#' @rdname InsertionBias
#' @export InsertionBias
InsertionBias <- function(object, ...) {
  UseMethod(generic = "InsertionBias", object = object)
}


#' Get genes linked to peaks
#'
#' Retrieve genomic link information for a given set of regions.
#'
#' @param object A [SeuratObject::Seurat] object
#' @param ... Arguments passed to other methods
#' @return Returns a character vector of genes
#'
#' @export GetLinkedGenes
#' @rdname GetLinkedGenes
#' @seealso GetLinkedPeaks
GetLinkedGenes <- function(object, ...) {
  UseMethod(generic = "GetLinkedGenes", object = object)
}

#' Get peaks linked to genes
#'
#' Retrieve genomic link information for a given set of genes.
#'
#' @param object A [SeuratObject::Seurat] object
#' @param ... Arguments passed to other methods
#' @return Returns a character vector of peaks (the `peak` link column if
#' present, otherwise the first anchor as chr:start-end)
#'
#' @export GetLinkedPeaks
#' @rdname GetLinkedPeaks
#' @seealso GetLinkedGenes
GetLinkedPeaks <- function(object, ...) {
  UseMethod(generic = "GetLinkedPeaks", object = object)
}

#' Retrieve a motif matrix
#'
#' Get motif matrix for given assay
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname GetMotifData
#' @export GetMotifData
GetMotifData <- function(object, ...) {
  UseMethod(generic = "GetMotifData", object = object)
}

#' Get or set a motif information
#'
#' Get or set the [Motif-class] object for a Seurat object or
#' [ChromatinAssay5-class].
#'
#' @param ... Arguments passed to other methods
#' @rdname Motifs
#' @export Motifs
Motifs <- function(object, ...) {
  UseMethod(generic = "Motifs", object = object)
}

#' @param value A [Motif-class] object
#' @rdname Motifs
#' @export Motifs<-
"Motifs<-" <- function(object, ..., value) {
  UseMethod(generic = "Motifs<-", object = object)
}

#' Get or set links information
#'
#' Get or set the genomic link information for a Seurat object or
#' [ChromatinAssay5-class]
#'
#' @param ... Arguments passed to other methods
#' @rdname Links
#' @export Links
Links <- function(object, ...) {
  UseMethod(generic = "Links", object = object)
}

#' @param value A [GenomicRanges::GRanges()] object
#' @rdname Links
#' @export Links<-
"Links<-" <- function(object, ..., value) {
  UseMethod(generic = "Links<-", object = object)
}

#' Identify mitochondrial variants
#'
#' Identify mitochondrial variants present in single cells.
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @rdname IdentifyVariants
#' @export IdentifyVariants
IdentifyVariants <- function(object, ...) {
  UseMethod(generic = "IdentifyVariants", object = object)
}

#' Compute analytic Pearson residual variance
#'
#' Find the top features for a given assay based on analytic Pearson residual
#' variance. This function computes the Pearson residual variance for each
#' feature without constructing the entire dense matrix of Pearson residuals to
#' reduce the memory required.
#'
#' As in Lause et al. (2021), the expected count for a feature in a cell is
#' the feature total multiplied by the cell total, divided by the overall
#' total, so that sequencing depth does not appear as feature variability.
#' Residuals are clipped at the square root of the number of cells. Cells with
#' zero total counts are excluded.
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname PearsonResidualVar
#' @export PearsonResidualVar
#' @references
#' Lause, J., Berens, P. & Kobak, D. Analytic Pearson residuals for
#' normalization of single-cell RNA-seq UMI data. Genome Biol 22, 258 (2021).
#' \doi{10.1186/s13059-021-02451-7}
PearsonResidualVar <- function(object, ...) {
  UseMethod(generic = "PearsonResidualVar", object = object)
}

#' Region Aggregation
#'
#' Get the region aggregation information from a [ChromatinAssay5-class] object
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a list of [RegionAggregation-class] objects
#' @rdname RegionAggr
#' @export RegionAggr
RegionAggr <- function(object, ...) {
  UseMethod(generic = "RegionAggr", object = object)
}

#' @param value A [RegionAggregation-class] object or list of
#' [RegionAggregation-class] objects
#'
#' @rdname RegionAggr
#' @export RegionAggr<-
#'
"RegionAggr<-" <- function(object, ..., value) {
  UseMethod(generic = "RegionAggr<-", object = object)
}

#' List stored RegionAggregation objects
#'
#' Generic function for listing stored RegionAggregation objects
#'
#' @param object A Seurat or ChromatinAssay5 object
#' @param ... Additional arguments passed to methods
#' @return Character vector of stored result names
#' @export
RegionAggNames <- function(object, ...) {
  UseMethod("RegionAggNames")
}

#' Region enrichment analysis
#'
#' Count fragments within a set of regions for different groups of
#' cells.
#'
#' @param object A Seurat or [ChromatinAssay5-class] object
#' @param ... Arguments passed to other methods
#' @return Returns a list containing two elements:
#' - `matrix`: a named list of sparse region by position matrices
#' (`dgCMatrix`), one for each group of cells, with the name of each element
#' corresponding to the group identity.
#' - `parameters`: a list of function parameters "upstream", "downstream" and
#' "cells". When called on a Seurat object, this also contains "assay", the
#' name of the assay used.
#' This is the input data format required by the [RegionHeatmap()] and
#' [RegionPlot()] functions, or you can extract the data matrix for other
#' plotting or downstream processing steps
#' @rdname RegionMatrix
#' @export RegionMatrix
RegionMatrix <- function(object, ...) {
  UseMethod(generic = "RegionMatrix", object = object)
}

#' Compute base composition information for genomic ranges
#'
#' Compute the GC content, region lengths, and dinucleotide base frequencies
#' for regions in the assay and add to the feature metadata.
#'
#' @param object A Seurat object, Assay object, or set of genomic ranges
#' @param ... Arguments passed to other methods
#' @return Returns a dataframe
#' @rdname RegionStats
#' @export RegionStats
RegionStats <- function(object, ...) {
  UseMethod(generic = "RegionStats", object = object)
}

#' Run chromVAR
#'
#' Wrapper to run [chromVAR::chromVAR()] on an assay with a motif
#' object present. Will return a new Seurat assay with the motif activities
#' (the deviations in chromatin accessibility across the set of regions) as
#' a new assay.
#'
#' See the chromVAR documentation for more information:
#' <https://greenleaflab.github.io/chromVAR/index.html>
#'
#' See the chromVAR paper: <https://www.nature.com/articles/nmeth.4401>
#'
#' @param object A Seurat object
#' @param genome A `BSgenome` object or string stating the genome build
#' recognized by `getBSgenome`.
#' @param motif.matrix A peak x motif matrix. If NULL, pull the peak x motif
#' matrix from a Motif object stored in the assay.
#' @param verbose Display messages
#' @param ... Additional arguments passed to
#' [chromVAR::getBackgroundPeaks()]
#' @return Returns a [SeuratObject::Seurat()] object with a new assay
#' @rdname RunChromVAR
#' @export RunChromVAR
RunChromVAR <- function(object, ...) {
  UseMethod(generic = "RunChromVAR", object = object)
}

#' Run singular value decomposition
#'
#' Run partial singular value decomposition using [RSpectra::svds()]
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname RunSVD
#' @export RunSVD
RunSVD <- function(object, ...) {
  UseMethod(generic = "RunSVD", object = object)
}

#' Compute the term-frequency inverse-document-frequency
#'
#' Run term frequency inverse document frequency (TF-IDF) normalization on a
#' matrix.
#'
#' Four different TF-IDF methods are implemented. We recommend using method 1
#' (the default).
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname RunTFIDF
#' @export RunTFIDF
#' @references <https://en.wikipedia.org/wiki/Latent_semantic_analysis#Latent_semantic_indexing>
RunTFIDF <- function(object, ...) {
  UseMethod(generic = "RunTFIDF", object = object)
}

#' Set motif data
#'
#' Set motif matrix for given assay
#'
#' @param object A Seurat object
#' @param ... Arguments passed to other methods
#' @return Returns a [SeuratObject::Seurat()] object
#' @rdname SetMotifData
#' @export SetMotifData
SetMotifData <- function(object, ...) {
  UseMethod(generic = "SetMotifData", object = object)
}
