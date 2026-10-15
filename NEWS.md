# Signac 1.9999.13

***v2 beta release***

This is a major version release and includes many changes to the package,
including new functionality and internal improvements to existing functionality.
Some of these updates involve breaking changes to previous code. To the greatest
extent possible, we have signalled this by marking functions as deprecated in 
the previous Signac release.

The largest changes to the structure of the Signac package are in the new
`ChromatinAssay5` and `GRangesAssay` object classes introduced in Signac v2.
These classes replace the `ChromatinAssay` class, with benefits in terms of
scalability and flexibility of data storage.

New classes:

* New `ChromatinAssay5` class: this is an updated chromatin assay class
definition based on the Seurat `Assay5` object class, and enables storing data
in a variety of formats including as an `IterableMatrix`. The `ChromatinAssay5`
class does not require that each feature corresponds to a genomic region.
* New `GRangesAssay` class: this is a new class that inherits from the
`ChromatinAssay5` class and adds the requirement that each feature corresponds
to a genomic region, described by a `GRanges` object.
* New `Fragment2` class: this is an updated version of the `Fragment` object
class. We have added the ability to store the fragment file index path, and to
store a vector of `seqnames`. Storing the `seqnames` enables renaming fragment
file chromosomes in the R session without needing to change the file on-disk.
* New `RegionAggregation` class: this is a new class used for storing results of
`RegionEnrichment` functions in Signac, and is mostly used internally rather
than being user-facing.

New features:

* Added the ability to use a `BPCells` matrix in `CreateChromatinAssay5()` and `CreateGRangesAssay()`.  
* Added GWAS visualization function `GWASTrack()` to enable plotting of GWAS and QTL data
alongside single-cell accessibility data. This has also been added to the `CoveragePlot()` function
with the addition of the parameters `gwas`, `gwas.ld.file`, `gwas.ld.lead.snp`, `gwas.credset.file`, and `gwas.credset.threshold`.  
* Added functions to load GWAS and QTL data from various sources: `LoadGWAS()`, `LoadLDData()`, `LoadCredibleSets()`.  
* Added `AVITrack()` to plot AlphaGenome Atlas AVI SHAP feature attributions
(Cheng et al. 2026) as a genome browser track. Features can be shown
individually or grouped by modality, with the total AVI score optionally
overlaid. AVI SHAP tracks can be added to `CoveragePlot()` with the new
parameters `avi`, `avi.features`, `avi.type`, `avi.bins`, `avi.api.key`,
`avi.max.workers`, and `avi.verbose`; the track is only shown for hg38
annotations, since the Atlas covers hg38 only.  
* Added `LoadAVIFromAtlas()` and `ListAtlasScorers()` to query the AlphaGenome
Atlas API. These require the `reticulate` package, the `alphagenome` Python
package, and an AlphaGenome API key (`ALPHA_GENOME_API_KEY` environment
variable). Results are cached for the session (see `ClearAtlasCache()`).  
* More flexible storage of genomic links: you can now store multiple sets of
genomic links within the same assay. We have also moved to storing this information
using the well-established `GInteractions` format from the [InteractionSet](https://www.bioconductor.org/packages/InteractionSet/)
package.  
* New peak calling methods: Signac now uses `macs3` in `CallPeaks()`. We
have also enabled parallelization of peak calling across groups of cells, and
include an option to use the `hmmratac` peak calling method in `macs3`.  
* Converted `FeatureMatrix()` to a generic function able to be called on a `Seurat`
object, `ChromatinAssay5` object, `Fragment2` object, or a character string giving
the path to a single fragment file
* Added the `fragtk` parameter to `GeneActivity()`
* Signac now requires `fragtk` >= 1.7.0, and checks the installed version
before running it rather than failing later with an error from `fragtk`
* The fraction-in-promoters column returned by `ATACqc()` is now named `FIP`,
following the rename in `fragtk` v1.7.0.
* Added the `fragtk` parameter to `FeatureMatrix()`
* Added `bpcells` and `bpcells.dir` parameters to `FeatureMatrix()`,
`GeneActivity()`, and `GenomeBinMatrix()` to return a `BPCells::IterableMatrix`
backed by an on-disk BPCells directory instead of an in-memory sparse matrix
* Added the `pic` parameter to `FeatureMatrix()` and `GeneActivity()` to enable paired insertion counting
* Added the `group` parameter to `FeatureMatrix()` to enabled grouped region quantification
* Added the `raster` and `raster.dpi` parameters to `DensityScatter()`
* Added `MultiCoveragePlot()` function for plotting multiple genomic
regions side-by-side with shared formatting and axis labels
* Added `ReadMQuad()` function to import output from [MQuad](https://github.com/single-cell-genetics/MQuad) for mitochondrial variant analysis
* Added `ReadPWM()` function to read `.pwm` files from a directory into a `PWMatrixList`
* Added `ReadJASPAR()` function to read motifs from a JASPAR-format file into a `PWMatrixList`
* Added `ExportBigwig()` function to export per-group Tn5 insertion coverage tracks as bigwig files
* Added `max.length` argument to `FragmentHistogram()`
* Added `VariantTrack()` to mark variant positions within a genomic region
* Added `Bias()` and `Bias<-` to get and set the Tn5 insertion bias stored in an assay
* Added `RegionAggr()`, `RegionAggr<-`, `RegionAggNames()`, and
`CreateRegionAggregationObject()` for working with `RegionAggregation` objects
* Added `as.ChromatinAssay5()`, `as.GRangesAssay()`, and `as.Fragment2()` to
convert v1 `ChromatinAssay` and `Fragment` objects, and standard `Assay5`
objects, to the new classes
* Added `header()` to return the comment lines at the start of a fragment file
* Added `seqlevelsStyle()` and `renameSeqlevels()` methods for `Fragment2`
objects to rename fragment file chromosomes without changing the file on disk

Removed functions:

* Removed `CoverageBrowser()`
* Removed `NucleosomeSignal()` and `TSSEnrichment()`: replaced by `ATACqc()`
* Removed blacklist region data objects (`blacklist_hg38`, etc.)
* Removed `CreateChromatinAssay()` and `as.ChromatinAssay()`: replaced by
`CreateChromatinAssay5()`, `CreateGRangesAssay()`, `as.ChromatinAssay5()`, and
`as.GRangesAssay()`
* Removed `TSSPlot()`, `GRangesToString()`, and `StringToGRanges()` (deprecated in 1.17.0)
* Removed `ClosestFeature()`, `CountsInRegion()`, `FractionCountsInRegion()`,
`GetIntersectingFeatures()`, `IntersectMatrix()`, and `UnifyPeaks()` (deprecated in 1.17.0)
* Removed `MotifCounts()`
* Removed the `seqinfo<-`, `seqlevels<-`, `seqnames<-`, `seqlengths<-`,
`genome<-`, and `isCircular<-` replacement methods for chromatin assays

Other changes:

* Added a check for duplicated fragment files when merging objects. If multiple
assays have the same fragment file, they are now consolidated into one fragment
object.
* Changed the behavior of object merging to follow the standard Seurat merge method. Previously, 
overlapping peaks were treated as the same feature.  
* Fixed p-value calculation in `LinkPeaks()`. The reported p-value was
previously one-sided while the test statistic was two-sided.
* Added `seqlengths` parameter to `CallPeaks()` to automatically clip peaks
beyond the ends of chromosomes.
* Updated `CoveragePlot()` to accept multi-range `GRanges` objects as input.
* `SplitFragments()` now skips fragment files that contain none of the requested
cells, avoiding an unnecessary scan of the whole file.
* Functions no longer reset the random number seed.
* Added back `RunChromVAR()` and `AddChromatinModule()`
* Changed the behavior of `LinkPeaks()`: zscores are not computed by default;
the distance parameter now checks the distance to any gene TSS, not just the TSS
of the longest transcript; `score_cutoff` parameter renamed to `cor.cutoff`;
output includes the distance to the gene TSS, the fraction of the peak that
overlaps the gene, and whether the gene is the closest gene to the peak.
* Raised the R dependency to >=4.5. 
* `RegionHeatmap()`, `RegionPlot()`, and `TilePlot()` now label each bin by
its centre position.
* `RegionMatrix()` now returns a sparse `dgCMatrix` for each group, drops cells
with an `NA` group, and stores the assay name in its parameters.
`RegionHeatmap()` and `RegionPlot()` reuse the stored flanks by default and no
longer show an assay title or legend when plotting a single assay.
* `InsertionBias()` now centres each hexamer on the insertion site (3 bases
upstream and 2 downstream; previously 4 and 1). Rerun `InsertionBias()` on
existing objects, and recompute footprints made with `compute.expected = TRUE`.
* Changed the default `scoreType` in `EnrichedTerms()` from `"std"` to `"pos"`,
and added a warning when `scoreType` and `direction` select no terms.
* A precomputed `idf` passed to `RunTFIDF()` is now the raw IDF for every
method; previously methods 2 and 3 expected an already log-transformed value.
Integer `idf` vectors are now accepted.
* `FeatureMatrix()` with several fragment files keeps features whose
chromosome is present in any file; with `keep_all_features = TRUE`, a file
with none of the requested chromosomes now gives zero counts instead of an error.
* `ValidateCells()` counts duplicated barcodes once and no longer passes
trivially for a single cell; `tolerance = 1` now requires at least one cell.
* A factor CCAN column in `ConnectionsToLinks()` output now returns its labels
rather than its integer codes.
* `ClusterClonotypes()` now excludes cells with an `NA` group.
* Fragment file readers now raise an error for truncated or corrupt gzip files,
malformed or overlong lines, and invalid numeric fields, instead of returning
partial or empty results. Blank lines are skipped. Output files from
`SplitFragments()` and `FilterCells()` are no longer truncated when the input is invalid.
* Deprecated the `expression.slot` and `peak.slot` parameters in `LinkPeaks()`
in favor of `expression.layer` and `peak.layer`, the `slot` parameter in
`ExpressionPlot()` in favor of `layer`, and the `expression.slot` parameter in
`CoveragePlot()` in favor of `expression.layer`.
* `Seqinfo` is a package dependency again in v2.
* Raised the `GenomeInfoDb` dependency to >= 1.46.0 and the `ggplot2` dependency
to >= 4.0.0.
* Listed `fragtk`, `MACS3`, and `zlib` in `SystemRequirements`.
* Removed unused suggested packages `shiny`, `miniUI`, and `wrswoR`.

Bug fixes:

* Fixed Tn5 insertion positions. Cut matrices (used by `CoveragePlot()`,
`TilePlot()`, and `Footprint()`) placed every insertion 3 bp to the left, and
`RegionMatrix()` placed insertions 2 bp to the left for + strand regions. Each
insertion is now placed at base `start + 1` and `end + 1`, where `start` and
`end` are the values in the fragment file. Tabix queries now also include
insertions on the first base of a region.
* Fixed the expected footprint profile in `Footprint()`, which was offset by
2 bp from the observed profile and used reverse-complement hexamers for
minus strand regions.
* The `Fragment2` seqlevels mapping is now used by every fragment file reader
(`CoveragePlot()`, `TilePlot()`, `RegionMatrix()`, `Footprint()`,
`InsertionBias()`), not only by `FeatureMatrix()`.
* `LoadLDData()` and `LoadCredibleSets()` no longer pass the file path to
`data.table::fread(input = )`, which ran paths containing spaces as shell commands.
* `LoadCredibleSets()` now drops variants with a missing `pip` or `cs` value.
* Fixed `merge()` for chromatin assays: fragment and `RegionAggregation` cell
names now stay in sync with the merged assay, `add.cell.ids` is applied in the
fallback path, and `seqinfo` and feature names of stranded ranges are kept.
`as.GRangesAssay()` also keeps `seqinfo`.
* Fixed `subset()` on chromatin assays: `RegionAggregation` objects with the
same name and numeric `cells` are kept, numeric and absent features are
accepted, motif matrices missing assay features no longer cause an error, and
the "Overwriting motif information" warning is no longer raised.
* `subset()` on a `Motif` object no longer creates `NULL` entries and works on
objects that store only PWMs.
* `SetAssayData()` no longer duplicates cells.
* `GetAssayData()` now returns any layer, including `layer = NULL`.
* `CreateMotifObject()` accepts a PWM list without a data matrix.
* `CreateChromatinAssay5()` now raises an error for a single `Fragment2`
object with no cells in the assay, instead of silently dropping it.
* `RenameCells()` on a `Fragment2` object keeps cells not covered by `new.names`.
* `CoveragePlot()` now works when the Seurat object has cells that are not in
the chromatin assay, and when `group.by` contains `NA`.
* `CoveragePlot(show.bulk = TRUE)` now works with multiple assays.
* `CoveragePlot()` and `MultiCoveragePlot()` accept `bigwig.type` as a list.
* `MultiCoveragePlot()` now counts the tracks that were actually produced
rather than the requested options, so `peaks = TRUE` on an assay without peak
ranges no longer causes an error, and an empty link set is ignored.
* `RegionHeatmap()` and `RegionPlot()` now work with zero-width flanks.
* `CombineTracks()` returns `NULL` for an empty or all-`NULL` plot list.
* `AnnotationPlot()` now draws exons that cross the edge of the plotted region,
which were previously dropped, by clipping them to the region.
* `PeakPlot()` no longer warns for regions on sequences with no peaks.
* `AddChromatinModule()` now works with the default layer.
* `Extend()` no longer returns a start position below 1 when `seqlengths` are unknown.
* All-zero matrices from `FeatureMatrix()` and other functions are now numeric
`dgCMatrix` objects rather than logical pattern matrices. `GeneActivity()` and
`AggregateTiles()` now work when only a single gene or bin is returned.
* Fixed several `FeatureMatrix()` issues with `keep_all_features`, `group`,
multiple fragment files, the `fragtk` backend, and features that start before
position 1.
* `FeatureMatrix()` on a fragment file path now raises an error when none of
the requested `cells` occur in the file, instead of returning all-zero columns.
* `FRiP()` now uses every counts layer of a split assay, and raises an error
when the `total.fragments` column is missing.
* `BinarizeCounts()` keeps explicitly stored zeros as zero, and works on
`BPCells` matrices and logical or pattern sparse matrices.
* `FindTopFeatures(min.cutoff = NA)` no longer raises an error or removes the
existing variable features.
* `FitMeanVar()` now works on `atac_small` with the default `loess.span`, and
the Seurat method passes on the `key` argument.
* `CallPeaks(group.by = )` skips groups with fewer than 5 cells instead of
stopping, and handles group names and output paths containing spaces, quotes,
or `/`.
* Fixed the stabilized variance of the last variant in `IdentifyVariants()`.
* `LinkPeaks()` now tests genes with a single candidate peak.
* `ClusterClonotypes()` and `FindClonotypes()` now work with singleton
clonotypes, and `AlleleFreq()` works for a single cell.
* `InsertionBias()` and `Footprint(compute.expected = TRUE)` now work with
`FaFile` genomes.
* `FindMotifs()` falls back to motif IDs when no motif names are stored, and
the default background now uses the requested assay.
* Fixed CCAN group assignment in `ConnectionsToLinks()` when the peak columns
are factors.
* `SplitFragments()` no longer crashes R when a cell identity is missing from
the list of identities.

# Signac 1.17.1

* Removed `Seqinfo` package dependency

# Signac 1.17.0

New features:

* Added the `ATACqc()` function to run `fragtk qc` and store the results
* Added `FitMeanVar()` and `PearsonResidualVar()` functions for highly variable feature selection
* Added `pca` parameter to `RunSVD()` to compute PCA dimension reduction without storing standardized matrix
* Added the `EnrichedTerms()` function to run `fgsea()` on differential testing results from each group of cell identities
* Added `layer` parameter to `RunSVD()` to select which layer to use

Bug fixes:

* Added `seqinfo` to motif positions in `AddMotifs()` to prevent the extension
of motif regions beyond the ends of chromosomes
([#1983](https://github.com/stuart-lab/signac/pull/1983); [@chenyenchung](https://github.com/chenyenchung))

Other changes:

* Deprecated `NucleosomeSignal` and `TSSEnrichment` functions in favor of the
new `ATACqc` function
* Deprecated `TSSPlot`
* Deprecated `GRangesToString` and `StringToGRanges`
* Deprecated the blacklist region data objects in favor of using the
[excluderanges](https://github.com/dozmorovlab/excluderanges) package
* Changed SVD function in `RunSVD()` from `irlba::irlba()` to `RSpectra::svds()`
* Removed `irlba.work` parameter from `RunSVD()`
* Added `sparseMatrixStats` and `RSpectra` to package dependencies; removed `irlba`
* Added `fgsea` to suggested packages
* Added `Seqinfo` to dependencies
* Removed `RunChromVAR()` and `AddChromatinModule()` due to the chromVAR package
being unavailable in Bioconductor 3.23
* Removed `chromVAR` from suggested packages

# Signac 1.16.0

* Check that `macs2` exists at the `macs2.path` in `CallPeaks()` ([#1678](https://github.com/stuart-lab/signac/issues/1678))
* Fix bug in `LinkPeaks()` that incorrectly excluded additional chromosomes from background peak set

Other changes:

* Remove broken `seqinfo` links from documentation as functions are moved from `GenomeInfoDb` to `Seqinfo`
* Enable faster selection of background peaks if the `wrswoR` package is installed
* Add `wrswoR` to suggested packages
* Updated `MatchRegionStats()` to use likelihood-ratio weighting (query/background probability) to sample regions.
This produces more accurate matching distributions between query and background features.
This change will affect how background peaks are selected for the `FindMotifs()` and `LinkPeaks()` functions.

# Signac 1.15.0

New features:

* Added `group.order` parameter to `RegionPlot()` and `RegionHeatmap()` functions to control order of plotted groups ([#1745](https://github.com/stuart-lab/signac/issues/1745))

Bug fixes:

* Fix object subsetting when `RegionMatrix()` position enrichment information is present in the object.
* Fix error in `RegionPlot()` x-axis (@cmf1997; [#1899](https://github.com/stuart-lab/signac/pull/1899))

Other changes:

* Enable using a 6-column fragment file ([#1945](https://github.com/stuart-lab/signac/issues/1945))
* Improve error messages for `FindMotifs()` ([#1788](https://github.com/stuart-lab/signac/issues/1788))
* Add documentation about the required format for gene annotations, and ensure this format is present when creating the assay ([#1797](https://github.com/stuart-lab/signac/pull/1797); [@lldelisle](https://github.com/lldelisle))
* Add an option to force `FeatureMatrix()` to return as many rows as input granges ([@lldelisle](https://github.com/lldelisle); [#1803](https://github.com/stuart-lab/signac/pull/1803))

# Signac 1.14.0

New features:

* Added `SortIdents()` function to automatically order cell metadata according
to similarity ([@JavenTyr](https://github.com/JavenTyr))

Other changes:

* Change to SeuratObject v5.0.2 dependency
* Increase R dependency to 4.1
* Deprecate `CoverageBrowser()`
* Add informative error message for `ClosestFeature()` when gene annotations are not present in the object ([#1681](https://github.com/stuart-lab/signac/issues/1681))
* Fix error in `CreateChromatinAssay()` when supplying a pre-computed Motif object ([#1657](https://github.com/stuart-lab/signac/issues/1657))
* Fix error in `CoveragePlot()` when combining `cells` and `group.by` parameters ([#1724](https://github.com/stuart-lab/signac/issues/1724))
* Added warning in `FeatureMatrix()` when requested features are on seqnames not
present in the fragment file ([#1754](https://github.com/stuart-lab/signac/issues/1754))

# Signac 1.13.0

Bug fixes:

* Fix bug in `SetAssayData()` for `ChromatinAssay` objects ([#1538](https://github.com/stuart-lab/signac/issues/1538))
* Fix bug in `TSSEnrichment()` causing error on small example dataset ([#1563](https://github.com/stuart-lab/signac/issues/1563))
* Fix errors when using a CSI index ([#1494](https://github.com/stuart-lab/signac/issues/1494))
* Fix error in `Footprint()` when running on a small number of regions ([#1614](https://github.com/stuart-lab/signac/issues/1614))
* Fix error in `CoveragePlot()` and `PlotFootprint()` when setting both `ident` and `split.by` parameters ([#1660](https://github.com/stuart-lab/signac/issues/1660))
* Fix bug in `MatchRegionStats()` when NA values are present in only some of the feature metadata rows ([#1655](https://github.com/stuart-lab/signac/issues/1655))

Other changes:

* Add ability to plot links for certain genes only in `CoveragePlot()` ([#1459](https://github.com/stuart-lab/signac/issues/1459))
* Add `corSparse()`, remove qlcMatrix from suggested packages ([#1570](https://github.com/stuart-lab/signac/issues/1570)) 
* Update documentation for `GetLinkedPeaks()` and `GetLinkedGenes()` ([#1654](https://github.com/stuart-lab/signac/issues/1654))

# Signac 1.12.0

Bug fixes:

* Fixed bug in fragment file filtering with `FilterCells()` ([#1509](https://github.com/stuart-lab/signac/issues/1509))

Other changes:

* Add support for SeuratObject v5

# Signac 1.11.0

Bug fixes:

* Fix error when supplying genome string to `AddMotifs()` function ([#1437](https://github.com/stuart-lab/signac/issues/1437))
* Fix error in quantification with multiple fragment files ([#1474](https://github.com/stuart-lab/signac/issues/1474))

Other changes:

* Added `region_extension` parameter to `TSSEnrichment()` function to enable changing the size of the region used to compute TSS enrichment scores ([#1444](https://github.com/stuart-lab/signac/pull/1402); @twmcart)
* Allow fragment files with a CSI index ([#1494](https://github.com/stuart-lab/signac/issues/1494))

# Signac 1.10.0

New functionality:

* Added `DensityScatter()` function
* Added `scale.linewidth` parameter to `LinkPlot()` ([#1412](https://github.com/stuart-lab/signac/issues/1412))

Bug fixes:

* Fixed error in `GetReadsInRegion()` when no fragments present that overlap the region (@nrockweiler; [#1348](https://github.com/stuart-lab/signac/pull/1348))
* Make motif names unique to avoid errors in motif-related functions ([#1311](https://github.com/stuart-lab/signac/issues/1311))
* Ignore missing seqnames when constructing a Motif object ([#1381](https://github.com/stuart-lab/signac/issues/1381))
* Fixed error in `BigwigTrack()` ([#1389](https://github.com/stuart-lab/signac/issues/1389))
* Fixed bug in `RegionMatrix()` where regions on minus strand were not handled correctly ([#1368](https://github.com/stuart-lab/signac/issues/1368))

Other changes:

* Improved documentation for `AddMotifs()` function ([#1361](https://github.com/stuart-lab/signac/issues/1361))

# Signac 1.9.0

Bug fixes:

* Fixed Motif object subsetting when using only one feature ([#1266](https://github.com/stuart-lab/signac/discussions/1266))
* Avoid error in chromVAR when matrix contains NA values ([#1254](https://github.com/stuart-lab/signac/issues/1254))
* Fixed error in `CoveragePlot()` when setting `show.bulk=TRUE` ([#1294](https://github.com/stuart-lab/signac/issues/1294))

Other changes:

* Improved error message when no fragment file information stored ([#1236](https://github.com/stuart-lab/signac/issues/1236))
* Add `tol` parameter to `RunSVD()` to control the `irlba::irlba()` `tol` parameter
* Added `split.by` parameters to `CoveragePlot()` and `PlotFootprint()` ([#523](https://github.com/stuart-lab/signac/issues/523))

# Signac 1.8.0

Bug fixes:

* Fixed bug in Motif object subsetting ([#1162](https://github.com/stuart-lab/signac/issues/1162))
* Fixed bug in `FeatureMatrix()` where cell names would not be converted correctly when running
with `cells=NULL` ([#1198](https://github.com/stuart-lab/signac/issues/1198))
* Fixed bug causing crash when fragment file line lengths are very large ([#723](https://github.com/stuart-lab/signac/issues/723))

Other changes:

* Improved fold change calculation ([#1174](https://github.com/stuart-lab/signac/issues/1174))
* Added `subset()` method for `Fragment`-class objects
* Set random seed within `CoverageTrack` to enable reproducible coverage plots ([#1206](https://github.com/stuart-lab/signac/issues/1206))
* Add ability to plot region using gene name in `PeakPlot()`, `LinkPlot()`, and 
`AnnotationPlot()` ([#919](https://github.com/stuart-lab/signac/issues/919))
* Change `Motif` class definition to allow any `CsparseMatrix` in the data slot

# Signac 1.7.0

New functionality:

* Added `method` parameter to `LinkPeaks()` ([@saketkc](https://github.com/saketkc); [#1030](https://github.com/stuart-lab/signac/pull/1030))
* Added ability to plot transcript isoforms (set `annotation="transcript"` in `CoveragePlot()`)
* Added multiple testing correction to `FindMotifs()`, and new `p.adjust` column in output dataframe
* Added `p.adjust.method` parameter to `FindMotifs()` to control multiple testing correction method used

Bug fixes:

* Fixed bug in `CallPeaks()` when project name contained whitespace ([#981](https://github.com/stuart-lab/signac/issues/981))
* Fixed bug in `CoveragePlot()` when `tile=TRUE`
* Fixed bug in `InsertionBias()` that set the coordinates beyond the end of some chromosomes ([#986](https://github.com/stuart-lab/signac/issues/986))
* Fixed bug in `BigwigTrack()` when supplying a single bigwig file ([#1053](https://github.com/stuart-lab/signac/issues/1053))
* Fixed bug in `GeneActivity()` when specifying biotypes ([#1058](https://github.com/stuart-lab/signac/issues/1058))
* Fixed bug in `GeneActivity()` when gene name is an empty string ([#1055](https://github.com/stuart-lab/signac/issues/1055))
* Fixed bug in `FeatureMatrix()` when using list of Fragment objects ([#1056](https://github.com/stuart-lab/signac/issues/1056))
* Fixed bug in `RegionMatrix()` when running on objects containing renamed cells ([#1076](https://github.com/stuart-lab/signac/issues/1076))
* Fixed bug in `Footprint()` when using a FASTA file ([#1092](https://github.com/stuart-lab/signac/issues/1092))
* Fixed bug in `Footprint()` when using list of genomic regions ([#1098](https://github.com/stuart-lab/signac/issues/1098))
* Add check for invalid features in `FindMotifs()` ([#1109](https://github.com/stuart-lab/signac/issues/1109))

Other changes:

* Improved error message when no fragment file is supplied in `CallPeaks()` ([#1062](https://github.com/stuart-lab/signac/issues/1062))
* Moved `Seurat`, `ggforce`, `ggrepel`, `ggseqlogo`, `lsa`, `qlcMatrix` to suggested packages
* Added progress bar to `GetGRangesFromEnsDb()`

# Signac 1.6.0

New functionality:

* Added `RegionHeatmap()` function
* Added `RegionPlot()` function
* Added `RegionMatrix()` function
* Added `MotifCounts()` function
* Added ability to plot multiple assays simultaneously in `CoveragePlot()` by providing a list of assay names
* Added `assay.scale`, `bigwig.scale`, and `split.assay` parameters to `CoveragePlot()`
* Added new option to provide quantile `ymax` value in `CoveragePlot()`
* Added `bigwig.scale` and `ymax` parameters to `BigwigTrack()`
* Added `peak.slot` parameter to `LinkPeaks()` ([#932](https://github.com/stuart-lab/signac/issues/932))

Bug fixes:

* Fixed behaviour of `min.features` parameter in `CreateChromatinAssay()` to retain cells with `>= min.features` (#[902](https://github.com/stuart-lab/signac/discussions/902))
* Fixed behaviour of `min.cells` parameter in `LinkPeaks()` ([#932](https://github.com/stuart-lab/signac/issues/932))

Other changes:

* Updated documentation for `CoveragePlot()` ([#992](https://github.com/stuart-lab/signac/issues/992))
* Removed `method` parameter from `LinkPeaks()` ([#932](https://github.com/stuart-lab/signac/issues/932))

# Signac 1.5.0

Bug fixes:

* Fixed bug in `FeatureMatrix()` when cells information not present in Fragment object ([#803](https://github.com/stuart-lab/signac/issues/803))
* Fixed bug in object merging ([#804](https://github.com/stuart-lab/signac/issues/804))
* Add ability to run `LinkPeaks()` using Ensembl IDs ([#858](https://github.com/stuart-lab/signac/issues/858))
* Fix issue in `GeneActivity()` when gene names are `NA` ([#865](https://github.com/stuart-lab/signac/issues/865))
* Fix bug in `FeatureMatrix()` when only one region supplied
* Allow negative values in `ExpressionPlot()` when using scaled data ([#893](https://github.com/stuart-lab/signac/issues/893))

Other changes:

* Added `idf` parameter to `RunTFIDF()` to use precomputed IDF vector
* Added `gene.id` parameter to `GeneActivity()` to allow output genes named using gene ID ([#837](https://github.com/stuart-lab/signac/issues/837))
* Added `sep` parameter to `ConnectionsToLinks()` ([#841](https://github.com/stuart-lab/signac/issues/841))

# Signac 1.4.0

New functionality:

* Added ability to display multiple assays in `CoveragePlot()`. The `assay` parameter can now be a list of assays to plot data from, with signal colored by assay of origin.

Bug fixes:

* Fixed bug in `FindMotifs()` when using only one region as input ([#732](https://github.com/stuart-lab/signac/issues/732))
* Add check for correct number of columns in fragment file ([#748](https://github.com/stuart-lab/signac/issues/748))
* Fixed gene lookup when annotations contain NA values ([#771](https://github.com/stuart-lab/signac/issues/771))
* Fixed error in `ClosestFeature()` when query contained regions on contigs not present in gene annotation ([#758](https://github.com/stuart-lab/signac/issues/758))
* Fixed bug in `TSSEnrichment()` when using multiple fragment files ([#783](https://github.com/stuart-lab/signac/issues/783))
* Fixed bug in `CallPeaks()` when multiple fragment files used as input
* Fixed bug in `CallPeaks()` to account for 0-based starts in called peaks
* Fixed bug in gene name lookup when gene names contain `-` characters ([#759](https://github.com/stuart-lab/signac/issues/759))

Other changes:

* Updated documentation for `genome` parameter in `AddMotifs()` and `RunChromVAR()` ([#712](https://github.com/stuart-lab/signac/issues/712))
* Updated the `FoldChange()` function to use normalized counts rather than raw counts ([#795](https://github.com/stuart-lab/signac/issues/795))
* Improved error checking in `GeneActivity()` ([#797](https://github.com/stuart-lab/signac/issues/797))
* Added `format` parameter to `CallPeaks()` ([#682](https://github.com/stuart-lab/signac/issues/682))

# Signac 1.3.0 

Bug fixes:

* Fixed `LinkPeaks()` function when running on a single gene ([#629](https://github.com/stuart-lab/signac/issues/629))
* Added `fragment.tempdir` parameter to `CallPeaks()` to enable setting directory
that split fragment files are written to during peak calling ([#579](https://github.com/stuart-lab/signac/issues/579))
* Fixed error in `FeatureMatrix()` when setting `sep` parameter ([#626](https://github.com/stuart-lab/signac/discussions/626))
* Fixed peak calling error when group names contain special characters
* Fixed issue with `RenameCells()` when cell information not present in Fragment object ([#704](https://github.com/stuart-lab/signac/issues/704))

Other changes: 

* Improved error checking for `GeneActivity()` ([#625](https://github.com/stuart-lab/signac/issues/625))
* Added `FoldChange()` method for `ChromatinAssay()` object that sets proper parameters for 
chromatin data. This fixes the calculation of fold changes when running `Seurat::FindMarkers()` on
single-cell chromatin data.

# Signac 1.2.1

New functionality:

* Added `head()` method for `Fragment`-class objects.

Bug fixes:

* Fixed bug in `ChromatinAssay` merging ([#596](https://github.com/stuart-lab/signac/pull/596))

Other changes:

* Added support for fragment files containing headers (cellranger-atac v2; [#609](https://github.com/stuart-lab/signac/issues/609))

# Signac 1.2.0

New functionality:

* Added `BigwigTrack()` function to plot data from bigWig files
* Added `bigwig` and `bigwig.type` arguments to `CoveragePlot()` to
include bigWig files in `CoveragePlot()`
* Added `region.highlight` parameter to `CoveragePlot()`
* Added `biotypes` parameter to `GeneActivity()` and `GetTSSPositions()` functions
* Added `max.width` parameter to `GeneActivity()`
* Added `min.distance` parameter to `LinkPeaks()` ([#561](https://github.com/stuart-lab/signac/pull/561))

Bug fixes:

* Fixed fragment file reading when only one fragment found in requested region ([#474](https://github.com/stuart-lab/signac/issues/474))
* Fixed `standard.chromosomes` parameter in `GetGRangesFromEnsDb()` ([#513](https://github.com/stuart-lab/signac/issues/513))
* Fixed `group.by` parameter in `PlotFootprint()` ([#522](https://github.com/stuart-lab/signac/issues/522))
* Fixed bug that would cause some gene coordinates used by `GeneActivity()` to be 
incorrect ([#521](https://github.com/stuart-lab/signac/issues/521))
* Fixed error message in `FindMotifs()` ([#549](https://github.com/stuart-lab/signac/issues/549))
* Fixed bug in `CountsInRegion()` ([#563](https://github.com/stuart-lab/signac/issues/563))

Other changes:

* Improved speed of ChromatinAssay merging
* Improved error message for `TSSEnrichment()` ([#485](https://github.com/stuart-lab/signac/issues/485))
* Improved error messages when trying to run `ChromatinAssay`-specific functions
on non-`ChromatinAssay` assays
* Performance improvements
* Changed default value for `n` in `NucleosomeSignal()`
* Enabled parallization in `TSSEnrichment()` when `fast=TRUE`
* Added early error checking in `LinkPeaks()` ([#550](https://github.com/stuart-lab/signac/pull/550))
* Change to sparse matrix correlation in `LinkPeaks()` ([#550](https://github.com/stuart-lab/signac/pull/550))
* Moved `biovizBase` and `Biostrings` to suggested packages
* Removed `ggbio` dependency
* Re-implemented `AnnotationPlot()`

# Signac 1.1.1 

New functionality:

* Added `group.by` parameter to `PeakPlot()` to allow coloring plotted genomic 
ranges by metadata variables.
* Added `peaks.group.by` and `ranges.group.by` parameters to `CoveragePlot()` to
allow coloring plotted genomic ranges in `CoveragePlot()` to be colored by metadata
variables.

Bug fixes:

* Update meta feature information (overall peak accessibility) when subsetting 
objects to avoid counts becoming inaccurate ([#332](https://github.com/stuart-lab/signac/issues/332))
* Prevent dropping features when creating a merged ChromatinAssay ([#340](https://github.com/stuart-lab/signac/pull/340))
* Fix compilation error when using g++ version <5 ([#326](https://github.com/stuart-lab/signac/issues/326))
* Retain motif positions during subset ([#364](https://github.com/stuart-lab/signac/issues/364))
* Fix `assay` parameter in `CoveragePlot()`
* Fix error when merging ChromatinAssay object ([#355](https://github.com/stuart-lab/signac/issues/355))
* Add more informative error message when all features or cells removed by parameter choices in `CreateChromatinAssay()` ([#387](https://github.com/stuart-lab/signac/issues/387))
* Fix bug in `CreateChromatinAssay()` when setting both `min.cells` and `min.features` arguments ([#390](https://github.com/stuart-lab/signac/issues/390))
* Improved support for remote fragment files
* Fixed bug in `PlotFootprint()` when only one cell in an identity class ([#406](https://github.com/stuart-lab/signac/issues/406))

Other changes:

* Added citation information to the package
* Added `SeuratObject` dependency

# Signac 1.1.0

New functionality:

* Added `CallPeaks()` function to call peaks using MACS2. Peaks can be called
for different groups of cells separately by setting the `group.by` parameter
* Added `LinkPeaks()` function to link peaks to correlated genes.
* Added `AddMotifs()` function to add motif information to a Seurat object or ChromatinAssay.
* Added `AggregateTiles()` function to combine adjacent genome tiles
* Added `ranges` parameter to `CoveragePlot()` to plot addition sets of genomic ranges
* Added `show.bulk` parameter to `CoveragePlot()` to plot accessibility of all cells combined
* Added ability to remove `Fragment` objects and modify the file path for existing
fragment objects ([#206](https://github.com/stuart-lab/signac/issues/206))

Bug fixes: 

* Fixed bugs in `AlleleFreq()` ([#196](https://github.com/stuart-lab/signac/issues/196)
and [#260](https://github.com/stuart-lab/signac/issues/260))
* Fixed bug in `FeatureMatrix()` ([#205](https://github.com/stuart-lab/signac/issues/205), [#291](https://github.com/stuart-lab/signac/issues/291))
* Fixed bug in `CreateChromatinAssay()` when setting `min.features` argument ([#194](https://github.com/stuart-lab/signac/issues/194))
* Fixed bug in `CreateChromatinAssay()` when setting `min.cells` argument ([#292](https://github.com/stuart-lab/signac/issues/292))
* Fixed bug in `TSSEnrichment()` when cell information not set for fragment files ([#203](https://github.com/stuart-lab/signac/issues/203))
* Fixed bug in `TSSEnrichment()` when no fragments present in TSS region ([#244](https://github.com/stuart-lab/signac/issues/244))
* Removed `qvalue` calculation from `FindMotifs()` ([#223](https://github.com/stuart-lab/signac/issues/223))
* Fixed bug in `SetAssayData()` when setting the `scale.data` slot

Other changes:

* Improved feature matching in `MatchRegionStats()` function when matching distribution of multiple features (eg, GC content and overall accessibility)
* Changed parameter names in `MatchRegionStats()`

# Signac 1.0.0

This release includes major updates to the Signac package, including new
functionality, performance improvements, and new data structures.

The entire package has been updated to use the new `ChromatinAssay` class for the
storage of single-cell chromatin data. This is an extension of the standard 
Seurat `Assay` that adds additional slots needed for the analysis of chromatin 
data, including genomic ranges, genome information, fragment file information,
motifs, gene annotations, and genomic links.

In addition, we have defined a new `Fragment` class to store information 
relating to a fragment file. This makes use of the fragment files within Signac
more robust, as checks are now performed to verify that the expected cells are
present in the fragment file, and that the fragment file or index are not
modified on disk.

Key new functionality:

* **Store multiple fragment files**: you can now store as many fragment
files as needed in a single object, and all functions that use the fragment file
will pull data from each of the files. Cell barcodes in the fragment files do
_not_ need to match the cell barcodes in the object.
* **Use remote fragment files**: you can now use all the same functionality with
fragment files hosted on remote servers accessible through `http` or `ftp`.
* **Transcription factor footprinting**: New `Footprint()` and `PlotFootprint()`
functions for TF footprinting analysis.
* **Bioconductor methods**: call `granges()`, `findOverlaps()`, `seqinfo()`, and
other Bioconductor generic functions directly on the `ChromatinAssay` or
`Seurat` object.
* **New multi-modal visualization methods**: Jointly visualize RNA expression
and chromatin accessibility using the `CoveragePlot()` function.
* **New interactive visualizations**: Interactively browse the genome using the
`CoverageBrowser()` function.
* **Mitochondrial lineage tracing**: New functions to identify informative
mitochondrial alleles, find clonotypes, and predict cell lineage relationships
using mitochondrial mutations.

Other changes:

* Updates to `NucleosomeSignal()`: we have greatly improved the scalability of
`NucleosomeSignal()`, and fixed a bug present in previous versions. The score
computed by `NucleosomeSignal()` in 1.0.0 will be different to that computed by
previous versions of Signac.
* New `CountFragments()` function: a fast, memory-efficient function implemented
in C++ that counts the total number of fragments for each cell barcode present
in a fragment file.
* New `fast` option in the `TSSEnrichment()` function. Setting this to `TRUE`
will compute the TSS enrichment score per cell without storing the entire
cell by TSS position matrix. This can significantly reduce memory requirements
for large datasets, but does not allow subsequent plotting of the TSS signal
for different groups of cells.
* New `TilePlot()` function and `tile` parameter for `CoveragePlot()` to plot
Tn5 integration events in a genomic region for individual cells.
* Performance improvements for `FeatureMatrix()`, `CoveragePlot()`, and
`TSSEnrichment()`
* Added the manually curated hg38 genomic blacklist regions curated by Anshul
Kundaje and Anna Shcherbina. These are available as the `blacklist_hg38_unified`
object.
* Updated the `FRiP()` function to use total fragment counts per cell stored
in object metadata.

# Signac 0.2.5

* New `DepthCor` function to compute the correlation between sequencing depth and
reduced dimension components. 
* Performance improvements for `RunTFIDF`. 
* Removed option to use EnsDb object in `ClosestFeatures` and `CoveragePlot`. Use GRanges instead. 
* Removed `ucsc` parameter from `CoveragePlot`. 
* Fixed bug in FeatureMatrix that would cause fragments to be counted multiple
times if `nchunk` was greater than the number of features used. 
* Fixed bug in `CoveragePlot` that would prevent plotting multiple regions when
using `GRanges`. 
* Fixed bug in `CoveragePlot` that would prevent plotting when a different 
assay was active. 
* Removed dependencies: GenomicFeatures
* Moved dependencies to suggests: Biostrings, BSgenome
* Removed from suggests: BSgenome.Hsapiens.UCSC.hg19, EnsDb.Hsapiens.v75, JASPAR2018

# Signac 0.2.4

* First CRAN release.
* New `SubsetMatrix` function to subset a matrix based on number of non-zero elements 
in the rows or columns.
* Removed `seed.use` parameter from `RunSVD`.

# Signac 0.2.3

* New `UnifyPeaks` function to create a merged set of peaks from multiple samples.

# Signac 0.2.2

* Bug fix for `RunSVD`: previously, scaling was applied to each cell rather than each component.
Now, mean centering and SD scaling are applied to the cell embeddings within a component.
* Added `scale.embeddings` option to `RunSVD` to control whether embeddings are scaled
and centered.
* Added `irlba.work` parameter to `RunSVD`.
* Update to allow comment characters in fragment file cell names

# Signac 0.2.1

* Removed `SingleCoveragePlot` from exported functions
* Added executable examples for all functions
* Store raw SVD output in DimReduc misc slot in `RunSVD`
* Fixed strand orientation for gene plot in `CoveragePlot`
* Fix missing x-axis when plotting peaks but not genes in `CoveragePlot`

# Signac 0.2.0

* Removed dependency on TFBSTools, motifmatchr, AnnotationDbi, ggbio, AnnotationFilter
* Renamed `PeriodPlot` to `FragmentHistogram`
* Removed motif dimension reduction functions
* Removed motif clustering functions
* Removed `neighbors` and `reductions` slots from `motif` class
* Added `motif.names` slot to `motif` class
* Added ability to plot peak ranges in `CoveragePlot`
* Added ability to plot gene annotations from `GRanges` object
* Changed gene plot style in `CoveragePlot`
* Allow passing additional arguments to `FilterFragments`
* Add inst/extdata 
* Change DESCRIPTION file so that Bioconductor dependencies are automatically installed

# Signac 0.1.6

* Bug fix for `GetCellsInRegion`
* Improve documentation

# Signac 0.1.5

* New `TSSEnrichment` and `TSSPlot` functions for TSS enrichment scoring
* New `InsertionBias` function
* New options in `CoveragePlot` for scaling tracks 
* Major speed improvements for `CoveragePlot` 
* Improved documentation (added examples)

# Signac 0.1.4

* Updates to `CoveragePlot`: now plots a Tn5 integration score per base, rather than the whole fragment.

# Signac 0.1.3

* New `GetIntersectingFeatures` function to find overlapping peaks between objects  
* New `MergeWithRegions` function to perform region-aware Seurat object merging  

# Signac 0.1.2

* New `RunChromVAR` function to run chromVAR through Signac  
* New `RegionStats` function to add statistics about peak sequences to the feature metadata  
* Improvements to `FindMotifs`: now selects a set of background peaks matching the sequence characteristics of the input

# Signac 0.1.1

* Added `IntersectMatrix`  
* Added unit tests  
* Bug fixes for `ChunkGRanges`

# Signac 0.1.0

* This is the first release of Signac!
