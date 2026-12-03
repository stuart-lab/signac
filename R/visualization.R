#' @include generics.R
#' @importFrom utils globalVariables
#'
NULL

globalVariables(
  names = c("bin", "score", "bw", "position"),
  package = "Signac"
)
#' Plot multiple coverage plots
#' @param object A [SeuratObject::Seurat] object
#' @param regions List of genes or a
#' [GenomicRanges::GRanges()] object to plot
#' @param region_names List of plot titles for each region.
#' If NULL, no title is added.
#' @param extend.upstream Number of bases to extend the region
#' upstream. Default is 0. Can be a vector the same length as
#' `regions`, or a single integer. If supplied with a single
#' integer, extend upstream the same number of bases for
#' every region in `regions`.
#' @param extend.downstream Number of bases to extend the
#' region downstream. Follows the same logic as
#' `extend.upstream`, but applying to downstream bases.
#' @param region.highlight List of regions to highlight for
#' each plotted region, should be the same length as `regions`.
#' Each item should be a [GenomicRanges::GRanges] object
#' containing the coordinates to highlight, or `NULL` if no
#' highlight is needed for that particular region. By default,
#' regions will be highlighted in grey. To change the color of
#' the highlighting, include a metadata column in the GRanges
#' object named "color" containing the color to use for each
#' region.
#' @param assay Name of the assay to plot. If a list of assays is provided,
#' data from each assay will be shown overlaid on each track. The first assay in
#' the list will define the assay used for gene annotations, links, and peaks
#' (if shown). The order of assays given defines the plotting order. If NULL,
#' use the default assay.
#' @param split.assays When plotting data from multiple assays, display each
#' assay as a separate track. If FALSE, data from different assays are overlaid
#' on a single track with transparency applied.
#' @param assay.scale Scaling to apply to data from different
#' assays. Can be:
#'  - common: plot all assays on a common scale (default)
#'  - separate: plot each assay on a separate scale ranging
#' from zero to the maximum value for that assay within the
#' plotted region
#' @param annotation Display gene annotations. Set to `TRUE`
#' or `FALSE` to control whether genes models are displayed,
#' or choose "transcript" to display all transcript isoforms,
#' or "gene" to display gene models only (same as setting
#' TRUE).
#' @param peaks Display peaks
#' @param group.by Name of one or more metadata columns to
#' group (color) the cells by. Default is the current cell
#' identities
#' @param idents Which identities to include in the plot.
#' Default is all identities.
#' @param split.by A metadata variable to split the tracks by.
#' For example, grouping by "celltype" and splitting by
#' "batch" will create separate tracks for each combination of
#' celltype and batch.
#' @param cells Which cells to plot. Default all cells
#' @param show.bulk Include coverage track for all cells
#' combined (pseudo-bulk). Note that this will plot the
#' combined accessibility for all cells included in the plot
#' (rather than all cells in the object).
#' @param ranges_list List of additional genomic ranges to
#' plot for each region, should be the same length as
#' `regions`. Each item should be a [GenomicRanges::GRanges]
#' object or `NULL` if no additional ranges is needed for a
#' region. Can also be a single GRanges object to be plotted
#' for every region.
#' @param ranges.title Y-axis title for ranges track. Only
#' relevant if `ranges_list` parameter is set.
#' @param max.downsample Maximum amount of downsampling to apply. Corresponds to
#' the minimum number of positions to be kept when downsampling. The
#' downsampling rate is adaptive to the window size, but this parameter will set
#' the minimum possible number of positions to include so that plots do not
#' become too sparse when the window size is small.
#' @param downsample.rate Fraction of positions to retain when
#' downsampling. Retaining more positions can give a
#' higher-resolution plot but can make the number of points
#' large, resulting in larger file sizes when saving the plot
#' and a longer period of time needed to draw the plot.
#' @param scale.factor Scaling factor for track height. If
#' NULL (default), use the median group scaling factor
#' determined by the total number of counts (`nCount_`
#' metadata column for the assay) in each group, using only
#' the cells included in the plot.
#' @param ymax Maximum value for Y axis. Can be one of:
#'  - `NULL`: set to the highest value among all the tracks
#' (default)
#'  - qXX: clip the maximum value to the XX quantile (for
#' example, q95 will set the maximum value to 95% of the
#' maximum value in the data). This can help remove the effect
#' of extreme values that may otherwise distort the scale.
#'  - numeric: manually define a Y-axis limit
#'
#' A `qXX` value is also applied to each bigWig track, relative to that
#' track's own data. A numeric value applies to the coverage tracks only.
#' @param window Smoothing window size. Use `NA` or `NULL` for no smoothing.
#' The window is limited to half the width of the region.
#' @param bigwig A named list or named character vector of bigWig file paths to
#' plot data from. Files can be remotely hosted. The name of each element
#' determines the y-axis label given to the track.
#' @param bigwig.type Type of track to use for bigWig files
#' ("line" or "coverage"). Should either be a single value,
#' or a list of values giving the type for each individual
#' track in the provided list of bigwig files.
#' @param bigwig.scale Same as `assay.scale` parameter,
#' except for bigWig files when plotted with
#' `bigwig.type="coverage"`
#' @param title_size Size of plot title, only applicable if
#' `region_names` is not NULL. Default is 6
#' @param subtitle_size Size of plot subtitle (coverage plot
#' range). Default is 5
#' @param coords_size Size of plot coordinate text. Default
#' is 6
#' @param links Character vector containing the keys of link 
#' information present in the assay to display. Default is 
#' "linkpeaks" which is the default key for peak-gene links 
#' stored using the [LinkPeaks()] function. If `NULL` or `FALSE`, links
#' will not be displayed. `TRUE` is the same as "linkpeaks". Color gradient
#' will take into account all links in `regions` and a common legend will be
#' shown.
#' @return Returns a ggplot object
#' @importFrom patchwork wrap_plots plot_layout guide_area plot_annotation
#' @export
#' @concept visualization
MultiCoveragePlot <- function(
  object,
  regions,
  region_names = NULL,
  extend.upstream = NULL,
  extend.downstream = NULL,
  region.highlight = NULL,
  assay = NULL,
  assay.scale = "common",
  split.assays = FALSE,
  annotation = TRUE,
  peaks = TRUE,
  group.by = NULL,
  idents = NULL,
  split.by = NULL,
  cells = NULL,
  show.bulk = FALSE,
  ranges_list = NULL,
  ranges.title = "Ranges",
  max.downsample = 3000,
  downsample.rate = 0.1,
  scale.factor = NULL,
  ymax = NULL,
  window = 100,
  bigwig = NULL,
  bigwig.type = "coverage",
  bigwig.scale = "common",
  title_size = 6,
  subtitle_size = 5,
  coords_size = 6,
  links = "linkpeaks"
) {
  # check valid.assay.scale
  valid.assay.scale <- c("common", "separate")
  if (!(assay.scale %in% valid.assay.scale)) {
    stop(
      "Unknown assay.scale requested. Please choose from: ",
      paste(valid.assay.scale, collapse = ", ")
    )
  }

  # check bigwig.type. This can be one value per bigwig file, so every element
  # is checked rather than relying on a length-1 condition
  enabled.bigwig.type <- c("line", "coverage")
  if (!all(unlist(x = bigwig.type) %in% enabled.bigwig.type)) {
    stop(
      paste0(
        "Unknown bigwig.type requested. Please choose from: ",
        paste(enabled.bigwig.type, collapse = ", "),
        ". bigwig.type=`heatmap` is not enabled ",
        "for MultiCoveragePlot"
      )
    )
  }

  # check assay
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = assay, what = "list")) {
    assay <- as.list(x = assay)
  }
  lapply(X = assay, FUN = function(x) {
    if (!inherits(x = object[[x]], what = "ChromatinAssay5")) {
      stop("Requested assay is not a ChromatinAssay5.")
    }
  })

  links <- CheckLinks(links = links)

  # a GRanges cannot be indexed with [[
  if (inherits(x = regions, what = "GRanges")) {
    regions <- as.list(x = split(x = regions, f = seq_along(regions)))
  }

  # check if requested link key is present. An empty set of links produces no
  # link track (LinkPlot returns NULL), so treat it as absent: the shared
  # link colour scale below is then only added when every region ends with a
  # link track
  if (!is.null(links)) {
    obj.links <- Links(object = object[[assay[[1]]]])
    links <- links[vapply(
      X = links,
      FUN = function(x) length(x = obj.links[[x]]) > 0,
      FUN.VALUE = logical(length = 1)
    )]
    if (length(x = links) == 0) {
      links <- NULL
    }
  }

  # get region highlights from regions
  if (!is.null(x = region.highlight)) {
    stopifnot(
      "region.highlight must be a list of the same length as regions" =
        length(x = region.highlight) == length(regions)
    )
    region.to.highlight <- region.highlight
  } else {
    region.to.highlight <- vector("list", length(regions))
  }

  # get additional ranges from ranges_list
  if (is.null(x = ranges_list) || is(ranges_list, "GRanges")) {
    ranges.to.plot <- rep(x = list(ranges_list), times = length(x = regions))
  } else if (is(ranges_list, "list")) {
    stopifnot(
      "ranges_list must be a list of the same length as regions" =
        length(ranges_list) == length(regions)
    )
    ranges.to.plot <- lapply(X = ranges_list, FUN = function(x) {
      x %||% GRanges()
    })
  } else {
    stop(
      "Invalid ranges_list, choose either a single ",
      "GRanges object to plot for every plot or a ",
      "list of GRanges objects for each plot"
    )
  }

  # check region_names
  if (!is.null(region_names) &&
        length(region_names) != length(regions)) {
    stop("Supplied region list and region names differ in length.")
  }

  # upstream/downstream extension
  extend.upstream <- extend.upstream %||% 0
  if (length(x = extend.upstream) == 1) {
    extend.upstream <- rep(x = extend.upstream, times = length(x = regions))
  }
  if (length(x = extend.upstream) != length(x = regions)) {
    stop(
      "Supplied region list and extend.upstream ",
      "vector differ in length."
    )
  }
  extend.downstream <- extend.downstream %||% 0
  if (length(x = extend.downstream) == 1) {
    extend.downstream <- rep(x = extend.downstream, times = length(x = regions))
  }
  if (length(x = extend.downstream) != length(x = regions)) {
    stop(
      "Supplied region list and extend.downstream ",
      "vector differ in length."
    )
  }

  # call SingleCoveragePlot
  single.plots <- c()
  for (i in seq_along(regions)) {
    single.plots[[i]] <- SingleCoveragePlot(
      object = object,
      region = regions[[i]],
      extend.upstream = extend.upstream[[i]],
      extend.downstream = extend.downstream[[i]],
      region.highlight = region.to.highlight[[i]],
      assay = assay,
      split.assays = split.assays,
      assay.scale = assay.scale,
      annotation = annotation,
      peaks = peaks,
      group.by = group.by,
      idents = idents,
      split.by = split.by,
      cells = cells,
      show.bulk = show.bulk,
      ranges = ranges.to.plot[[i]],
      ranges.title = ranges.title,
      max.downsample = max.downsample,
      downsample.rate = downsample.rate,
      scale.factor = scale.factor,
      ymax = ymax,
      window = window,
      bigwig = bigwig,
      bigwig.type = bigwig.type,
      bigwig.scale = bigwig.scale,
      links = links
    )
  }

  # count the tracks that were actually produced for each region. A track can
  # be requested but not produced (for example, peaks for an assay that is
  # not a GRangesAssay, or a bigWig track when rtracklayer is unavailable).
  # A combined plot stores every track but the last in $patches$plots, and
  # the last track is the patchwork object itself
  n.tracks <- function(p) {
    if (inherits(x = p, what = "patchwork")) {
      return(length(x = p$patches$plots) + 1)
    }
    return(1)
  }
  get.track <- function(p, j) {
    if (j < n.tracks(p = p)) {
      return(p$patches$plots[[j]])
    }
    return(p)
  }
  set.track <- function(p, j, value) {
    if (j < n.tracks(p = p)) {
      p$patches$plots[[j]] <- value
      return(p)
    }
    return(value)
  }
  # a nested patchwork as the last track (several link keys, or several
  # bigWig types) leaves a filler as the top-level plot of the combined plot,
  # so the last track is then at n.tracks(p) - 1
  is.filler <- function(p) {
    return(
      inherits(x = p, what = "patchwork") &&
        inherits(x = p, what = "plot_filler")
    )
  }
  # regions without links have no link track
  is.link.plot <- function(p) {
    cols <- colnames(x = p$data)
    return(
      "score" %in% cols && !("bw" %in% cols) && is.numeric(x = p$data$score)
    )
  }
  # position of the bigWig track among the tracks of a combined plot, or NA
  # if no bigWig track was produced. The bigWig track follows the coverage
  # track and, if shown, the pseudobulk track
  bigwig.index <- function(p) {
    if (is.null(x = bigwig)) {
      return(NA_integer_)
    }
    j <- 2L + as.integer(x = isTRUE(x = show.bulk))
    if (j > n.tracks(p = p)) {
      return(NA_integer_)
    }
    if (!("bw" %in% colnames(x = get.track(p = p, j = j)$data))) {
      return(NA_integer_)
    }
    return(j)
  }
  n_plots <- vapply(
    X = single.plots,
    FUN = n.tracks,
    FUN.VALUE = numeric(length = 1)
  )
  bw_idx <- vapply(
    X = single.plots,
    FUN = bigwig.index,
    FUN.VALUE = integer(length = 1)
  )

  # move region name to title and range to subtitle, and remove legends
  for (i in seq_along(single.plots)) {
    p <- single.plots[[i]]
    covplot <- get.track(p = p, j = 1)
    range <- sub(".*range ([^)]*).*", "\\1", covplot@labels$y)
    if (i == 1) {
      range <- paste0(range, " (range)")
    }
    covplot <- covplot +
      labs(title = region_names[[i]], subtitle = range) +
      theme(
        plot.title = element_text(size = title_size, hjust = 0.5),
        plot.subtitle = element_text(size = subtitle_size, hjust = 1)
      )
    covplot@labels$y <- "Normalized accessibility"
    p <- set.track(p = p, j = 1, value = covplot)
    if (n_plots[[i]] > 1) {
      p <- p & theme(legend.position = "none")
    }
    single.plots[[i]] <- p
  }

  # remove y axis text from 2nd plot on
  # the last track keeps its x axis line
  last.theme <- theme(
    axis.title.y = element_blank(),
    strip.text.y.left = element_blank(),
    strip.background = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )
  for (i in seq_along(single.plots)[-1]) {
    for (j in seq_len(length.out = n_plots[[i]] - 1)) {
      currentplot <- single.plots[[i]]$patches$plots[[j]]
      if (inherits(x = currentplot, what = "patchwork")) {
        # a nested patchwork (link or bigWig tracks) is the last track
        currentplot <- currentplot & last.theme
      } else {
        currentplot <- currentplot + theme(
          axis.title.y = element_blank(),
          strip.text.y.left = element_blank(),
          axis.text.y = element_blank(),
          strip.background = element_blank(),
          axis.ticks.y = element_blank(),
          line = element_blank()
        )
      }
      single.plots[[i]]$patches$plots[[j]] <- currentplot
    }
    single.plots[[i]] <- single.plots[[i]] + last.theme
  }

  ## move bigwig plot range to sub title
  for (i in seq_along(single.plots)) {
    if (is.na(x = bw_idx[[i]])) {
      next
    }
    bwplot <- get.track(p = single.plots[[i]], j = bw_idx[[i]])

    # get min max range for bigwig plot
    # keep significant digits, so that a small range is not shown as "0 - 0"
    max_range <- signif(x = max(bwplot@data$score), digits = 3)
    min_range <- signif(x = min(bwplot@data$score), digits = 3)
    bw_range <- paste0(min_range, " - ", max_range)
    if (i == 1) {
      bw_range <- paste0(bw_range, " (score range)")
    }

    # add as sub title
    bwplot <- bwplot +
      labs(subtitle = bw_range) +
      theme(
        plot.subtitle = element_text(
          size = subtitle_size, hjust = 1
        ),
        axis.text.y = element_blank()
      )

    single.plots[[i]] <- set.track(
      p = single.plots[[i]], j = bw_idx[[i]], value = bwplot
    )
  }

  ## make common legend for links
  if (!is.null(links)) {
    # the link plots are the last track, or every plot of a nested last track
    scores <- unlist(x = lapply(X = single.plots, FUN = function(p) {
      last <- get.track(p = p, j = n.tracks(p = p) - is.filler(p = p))
      plots <- if (is.filler(p = p)) {
        c(last$patches$plots, list(last))
      } else {
        list(last)
      }
      return(lapply(
        X = Filter(f = is.link.plot, x = plots),
        FUN = function(x) x$data$score
      ))
    }))
    add.link.scale <- function(x) {
      if (!is.link.plot(p = x)) {
        return(x)
      }
      x <- x +
        scale_color_gradient2(
          low = "red", mid = "grey", high = "blue",
          limits = c(min(scores, 0), max(scores, 0)),
          n.breaks = 3
        ) +
        theme(legend.position = "right")
      return(x)
    }
    for (i in seq_along(single.plots)) {
      p <- single.plots[[i]]
      j <- n.tracks(p = p) - is.filler(p = p)
      last <- get.track(p = p, j = j)
      if (is.filler(p = p)) {
        last$patches$plots <- lapply(
          X = last$patches$plots,
          FUN = add.link.scale
        )
      }
      single.plots[[i]] <- set.track(
        p = p, j = j, value = add.link.scale(x = last)
      )
    }
  }

  # adjust plot text, dimensions & add grid lines
  for (i in seq_along(single.plots)) {
    # change x axis text to chr start-end. Use the axis limits, as smoothing
    # and downsampling drop positions from the data
    p <- single.plots[[i]]
    xrange <- get.track(p = p, j = 1)$scales$get_scales("x")$limits
    startpos <- format(x = xrange[[1]], scientific = FALSE)
    endpos <- format(x = xrange[[2]], scientific = FALSE)
    j <- n.tracks(p = p) - is.filler(p = p)
    bottom <- get.track(p = p, j = j) + theme(
      axis.text.x = element_blank(),
      axis.title.x.bottom = element_text(size = coords_size, hjust = 0.5)
    )
    chrpos <- sub(" position \\(bp\\)", "", bottom@labels$x)
    bottom@labels$x <- paste0(chrpos, "\n", startpos, "-\n", endpos)
    single.plots[[i]] <- set.track(p = p, j = j, value = bottom)
  }

  # combine plots
  multi.plot <- wrap_plots(
    single.plots, ncol = length(single.plots)
  ) &
    theme(
      axis.line.y = element_line(
        linewidth = 1 / 2, color = "darkgrey"
      ),
      plot.margin = margin(2, 0, 2, 0, "pt")
    )

  # place the collected link legend at the bottom of the guide area. Using `&`
  # would override legend.position = "none" on the other tracks
  if (!is.null(links)) {
    multi.plot <- (multi.plot | guide_area()) +
      plot_layout(guides = "collect", widths = c(15, 1)) +
      plot_annotation(
        theme = theme(
          legend.position = "inside",
          legend.position.inside = c(1, 0),
          legend.justification = c(1, 0)
        )
      )
  }

  return(multi.plot)
}


#' Plot data from BigWig files
#'
#' Create coverage tracks, heatmaps, or line plots from bigwig files.
#'
#' Note that this function does not work on windows.
#'
#' @param region GRanges object specifying region to plot
#' @param bigwig A named list or named character vector of bigwig file paths.
#' The name of each element will be displayed alongside the track in the final
#' plot.
#' @param smooth Number of bases to smooth data over (rolling mean). If NULL,
#' do not apply smoothing.
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#' @param type Plot type. Can be one of "line", "heatmap", or "coverage"
#' @param y_label Y-axis label
#' @param bigwig.scale Scaling to apply to data from different bigwig files.
#' Can be:
#' * "common": plot each bigwig on a common scale (default)
#' * "separate": plot each bigwig on a separate scale ranging from zero to the
#'   maximum value for that bigwig file within the plotted region
#' @param ymax Maximum value for Y axis. Can be one of:
#'  - `NULL`: set to the highest value among all the tracks (default)
#'  - `qXX`: clip the maximum value to the XX quantile (for example, q95 will
#'  set the maximum value to 95% of the maximum value in the data). This can
#'  help remove the effect of extreme values that may otherwise distort the
#'  scale.
#'  - numeric: manually define a Y-axis limit
#'
#' Values above `ymax` are clipped to `ymax`. For `type = "heatmap"`, `ymax`
#' sets the top of the colour scale.
#' @param max.downsample Maximum amount of downsampling to apply. Corresponds to
#' the minimum number of positions to be kept when downsampling. The
#' downsampling rate is adaptive to the window size, but this parameter will set
#' the minimum possible number of positions to include so that plots do not
#' become too sparse when the window size is small. Downsampling is applied to
#' each bigWig file separately.
#' @param downsample.rate Fraction of positions to retain when downsampling.
#' Retaining more positions can give a higher-resolution plot but can make the
#' number of points large, resulting in larger file sizes when saving the plot
#' and a longer period of time needed to draw the plot.
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_tile xlab ylab geom_area scale_fill_viridis_c scale_color_grey scale_fill_grey facet_wrap
#' @importFrom RcppRoll roll_mean
#' @importFrom GenomicRanges start end seqnames width
#' @importFrom dplyr slice_sample group_by summarize ungroup
#' @importFrom ggplot2 ylim
#' @importFrom withr with_seed
#' @concept visualization
#' @return Returns a ggplot object
#'
#' @export
BigwigTrack <- function(
  region,
  bigwig,
  smooth = 200,
  extend.upstream = 0,
  extend.downstream = 0,
  type = "coverage",
  y_label = "bigWig",
  bigwig.scale = "common",
  ymax = NULL,
  max.downsample = 3000,
  downsample.rate = 0.1
) {
  if (!inherits(x = bigwig, what = "list")) {
    # accept a (named) character vector of file paths
    bigwig <- as.list(x = bigwig)
  }
  if (is.null(x = names(x = bigwig))) {
    names(x = bigwig) <- paste0("bigWig_", seq_along(along.with = bigwig))
  }
  possible_types <- c("line", "heatmap", "coverage")
  if (!(type %in% possible_types)) {
    stop(
      "Invalid type requested. Choose ",
      paste(possible_types, collapse = ", ")
    )
  }
  if (.Platform$OS.type == "windows") {
    message("BigwigTrack not supported on Windows")
    return(NULL)
  }
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    message(
      "Please install rtracklayer. ",
      "http://www.bioconductor.org/packages/rtracklayer/"
    )
    return(NULL)
  }
  region <- FindRegion(
    object = NULL,
    region = region,
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  # a window wider than the region gives only NA values, so limit the window
  # to half the region width
  if (!is.null(x = smooth)) {
    smooth <- max(1L, min(smooth, floor(x = width(x = region) / 2)))
  }
  all.data <- list()
  for (i in seq_along(bigwig)) {
    region_data <- rtracklayer::import(
      con = bigwig[[i]],
      which = region,
      as = "NumericList"
    )[[1]]
    if (!is.null(x = smooth)) {
      region_data <- roll_mean(x = region_data, n = smooth, fill = 0L)
    }
    region_data <- data.frame(
      position = start(x = region):end(x = region),
      score = region_data,
      stringsAsFactors = FALSE,
      bw = names(x = bigwig)[[i]]
    )
    if (bigwig.scale == "separate") {
      # scale to fraction of max for each separately
      file.max <- max(region_data$score, na.rm = TRUE)
      region_data$score <- region_data$score / file.max
    }
    all.data[[i]] <- region_data
  }
  all.data <- do.call(what = rbind, args = all.data)
  all.data$bw <- factor(x = all.data$bw, levels = names(x = bigwig))
  if (type == "heatmap") {
    # average within bins of `smooth` bases, with each tile spanning the
    # genomic positions in its bin
    bin.width <- smooth %||% 1
    all.data$bin <- (all.data$position - start(x = region)) %/% bin.width
    coverages <- group_by(.data = all.data, bw, bin)
    coverages <- summarize(
      .data = coverages,
      score = mean(x = score),
      bin.start = min(position),
      bin.end = max(position),
      .groups = "drop"
    )
    coverages$position <- (coverages$bin.start + coverages$bin.end) / 2
    coverages$tile.width <- coverages$bin.end - coverages$bin.start + 1
  } else {
    # downsample each bigWig track separately, keeping at least two positions
    window.size <- width(x = region)
    sampling <- max(
      2L,
      as.integer(x = min(max.downsample, window.size * downsample.rate))
    )
    coverages <- group_by(.data = all.data, bw)
    coverages <- with_seed(
      seed = 1234,
      code = slice_sample(.data = coverages, n = sampling)
    )
    coverages <- ungroup(x = coverages)
  }

  # round up rather than to the nearest value, so the top is never clipped
  covmax <- SignifCeiling(x = max(coverages$score, na.rm = TRUE), digits = 2)
  if (is.null(x = ymax)) {
    ymax <- covmax
  } else if (is.character(x = ymax)) {
    if (!startsWith(x = ymax, prefix = "q")) {
      stop("Unknown ymax requested. Must be NULL, a numeric value, or
           a quantile denoted by 'qXX' with XX the desired quantile value,
           e.g. q95 for 95th percentile")
    }
    percentile.use <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(x = ymax))
    ) / 100
    ymax <- covmax * percentile.use
  }
  ymin <- min(0, min(coverages$score, na.rm = TRUE))

  # perform clipping
  coverages$score[coverages$score > ymax] <- ymax

  if (type == "line") {
    p <- ggplot(
      data = coverages,
      mapping = aes(
        x = .data[["position"]], y = .data[["score"]], color = .data[["bw"]]
      )
    ) +
      geom_line() +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1) +
      scale_color_grey() +
      ylim(c(ymin, ymax))
  } else if (type == "heatmap") {
    p <- ggplot(
      data = coverages,
      mapping = aes(
        x = .data[["position"]],
        y = 1,
        width = .data[["tile.width"]],
        fill = .data[["score"]]
      )
    ) +
      geom_tile() +
      scale_fill_viridis_c(limits = c(ymin, ymax)) +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1)
  } else if (type == "coverage") {
    p <- ggplot(
      data = coverages,
      mapping = aes(
        x = .data[["position"]], y = .data[["score"]], fill = .data[["bw"]]
      )
    ) +
      geom_area() +
      facet_wrap(facets = ~bw, strip.position = "left", ncol = 1) +
      scale_fill_grey() +
      ylim(c(ymin, ymax))
  }
  chromosome <- as.character(x = seqnames(x = region))
  p <- p + theme_browser(axis.text.y = TRUE) +
    xlab(label = paste0(chromosome, " position (bp)")) +
    ylab(label = y_label)
  return(p)
}

#' Plot sequencing depth correlation
#'
#' Compute the correlation between total counts and each reduced
#' dimension component.
#'
#' @param object A [SeuratObject::Seurat()] object
#' @param reduction Name of a dimension reduction stored in the
#' input object
#' @param assay Name of assay to use for sequencing depth. If NULL, use the
#' default assay.
#' @param n Number of components to use. If `NULL`, use all components.
#' @param ... Additional arguments passed to [stats::cor()]
#' @return Returns a [ggplot2::ggplot()] object
#' @export
#' @importFrom SeuratObject Embeddings DefaultAssay
#' @importFrom ggplot2 ggplot geom_point scale_x_continuous ylab ylim theme_light ggtitle
#' @importFrom stats cor
#' @concept visualization
#' @examples
#' \donttest{
#' DepthCor(object = atac_small)
#' }
DepthCor <- function(object, assay = NULL, reduction = "lsi", n = 10, ...) {
  assay <- assay %||% DefaultAssay(object = object)
  dr <- object[[reduction]]
  embed <- Embeddings(object = dr)
  counts <- object[[paste0("nCount_", assay)]]
  # the reduction can have been computed on a subset of the cells
  cells.use <- intersect(x = rownames(x = counts), y = rownames(x = embed))
  if (length(x = cells.use) == 0) {
    stop("No cells are shared between the reduction and the assay")
  }
  embed <- embed[cells.use, , drop = FALSE]
  counts <- counts[cells.use, , drop = FALSE]
  n <- n %||% ncol(x = embed)
  if (n > ncol(x = embed)) {
    warning(
      "Requested ", n, " components but the reduction contains ",
      ncol(x = embed), ". Plotting all components",
      call. = FALSE
    )
    n <- ncol(x = embed)
  }
  embed <- embed[, seq_len(length.out = n), drop = FALSE]
  depth.cor <- as.data.frame(cor(x = embed, y = counts, ...))
  depth.cor$counts <- depth.cor[, 1]
  depth.cor$Component <- seq_len(length.out = nrow(x = depth.cor))
  # a single component gives a zero-width axis range, which has no breaks
  if (n > 1) {
    x.scale <- scale_x_continuous(n.breaks = n, limits = c(1, n))
  } else {
    x.scale <- scale_x_continuous(breaks = 1)
  }
  p <- ggplot(depth.cor, aes(x = .data[["Component"]], y = .data[["counts"]])) +
    geom_point() +
    x.scale +
    ylab("Correlation") +
    ylim(c(-1, 1)) +
    theme_light() +
    ggtitle("Correlation between depth and reduced dimension components",
      subtitle = paste0("Assay: ", assay, "\t", "Reduction: ", reduction)
    )
  return(p)
}

# Get density of points in 2 dimensions.
#
# Modified from original code by Kamil Slowikowski
# https://slowkow.com/notes/ggplot2-color-by-density/
#
# @param x A numeric vector.
# @param y A numeric vector.
# @param n_sub Number of points to sample
# @param grid.size Number of grid points in each direction for the KDE. 200
# is within about 0.1% of a 1000 x 1000 grid after interpolation.
# @return The density within each square.
get_density <- function(x, y, n_sub = 50000, grid.size = 200, ...) {
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Please install MASS: install.packages('MASS')")
  }
  if (!requireNamespace("fields", quietly = TRUE)) {
    stop("Please install fields: install.packages('fields')")
  }

  n <- length(x)
  if (n > n_sub) {
    idx <- sample.int(n, n_sub)
    xs <- x[idx]
    ys <- y[idx]
  } else {
    xs <- x
    ys <- y
  }

  # KDE on subsample, over the range of all points so that every point can be
  # interpolated
  args <- list(...)
  args$lims <- c(
    range(x, finite = TRUE),
    range(y, finite = TRUE)
  )
  dens <- do.call(
    what = MASS::kde2d,
    args = c(list(x = xs, y = ys, n = grid.size), args)
  )

  # Interpolate back onto full data
  out <- fields::interp.surface(
    obj = list(x = dens$x, y = dens$y, z = dens$z),
    loc = cbind(x, y)
  )
  return(out)
}

#' Create GWAS locus zoom track
#'
#' This function will plot the p-values associated with variants in a given
#' region of the genome (genome position: x-axis; -log10(p): y-axis).
#'
#' If an LD file is provided using the `ld.file` parameter, or a column
#' named `r2` is present in the input GWAS data, the variants will be
#' colored according to their LD value.
#'
#' If a fine mapping file is provided using the `credset.file` parameter,
#' or a column named `in_credset` is present in the input GWAS data,
#' variants in the credible set will be denoted by shape. If LD information is
#' not provided, credible variants will also be denoted by color.
#'
#' @param region Genomic region ([GenomicRanges::GRanges] or a string that can
#' be converted to `GRanges` like "chr10:112900000-113100000")
#' @param gwas Path to GWAS summary statistics file, or a dataframe
#' containing the gwas data in the GWAS-SSF format
#' @param ld.file Path to LD file. Optional.
#' @param ld.lead.snp Lead variant to highlight as a purple diamond, given as a
#' `variant_id` or base-pair position. Optional.
#' @param credset.file Path to credible set file. Optional.
#' @param credset.threshold PIP threshold for credible sets (default: 0.01)
#' @param p.threshold Genome-wide significance threshold (default: 5e-8)
#' @param ymax Maximum y-axis value (default: auto)
#' @param point.size Point size (default: 1)
#' @param point.color Point color when no LD (default: "steelblue")
#' @param show.axis Show x-axis (default: TRUE)
#' @return ggplot2 object
#'
#' @importFrom ggplot2 ggplot geom_point aes geom_hline theme_classic labs theme element_blank element_line element_text scale_shape_manual scale_size_manual scale_color_manual scale_y_continuous
#' @importFrom Seqinfo seqnames
#' @importFrom GenomicRanges start end
#' @export
#' @concept visualization
GWASTrack <- function(
  gwas,
  region,
  ld.file = NULL,
  ld.lead.snp = NULL,
  credset.file = NULL,
  credset.threshold = 0.01,
  p.threshold = 5e-8,
  ymax = NULL,
  point.size = 1,
  point.color = "steelblue",
  show.axis = TRUE
) {
  # Load GWAS data
  if (is.character(x = gwas)) {
    gwas <- LoadGWAS(gwas.file = gwas)
  }

  if (!inherits(x = region, what = "GRanges")) {
    region <- GRanges(region)
  }

  # subset to region. Compare chromosome names with the "chr" prefix removed
  # from both sides, so that a GWAS file naming chromosomes "1" matches an
  # object naming them "chr1"
  chromosome <- as.character(x = seqnames(x = region))
  gwas[["chrom.key"]] <- NormalizeChromosome(x = gwas[["chromosome"]])
  chromosomes.present <- unique(x = gwas[["chromosome"]])
  # recode LD and credible set chromosomes 23 and 24 only if the GWAS data was
  ssf.recoded <- !any(
    NormalizeChromosome(x = chromosomes.present) %in% c("23", "24")
  )
  on.chromosome <- gwas[["chrom.key"]] == NormalizeChromosome(x = chromosome)
  gwas <- gwas[
    on.chromosome &
      gwas[["base_pair_location"]] >= start(x = region) &
      gwas[["base_pair_location"]] <= end(x = region),
  ]
  # a data.frame not read with LoadGWAS may hold p-values as text (e.g. ".")
  if (!is.numeric(x = gwas[["p_value"]])) {
    gwas[["p_value"]] <- suppressWarnings(
      expr = as.numeric(x = as.character(x = gwas[["p_value"]]))
    )
  }
  gwas <- gwas[!is.na(x = gwas[["p_value"]]), ]

  # warn rather than error so that a plot of several regions can be drawn
  if (nrow(x = gwas) == 0) {
    if (!any(on.chromosome)) {
      warning(
        "No GWAS data found on ", chromosome,
        ". Chromosomes present in the GWAS data: ",
        paste(head(x = chromosomes.present), collapse = ", "),
        call. = FALSE
      )
    } else {
      warning("No GWAS data found in region", call. = FALSE)
    }
  }
  gwas[["log10p"]] <- -log10(x = gwas[["p_value"]])
  # draw variants with p = 0 (underflow) at the largest finite -log10(p)
  finite.log10p <- gwas[["log10p"]][is.finite(x = gwas[["log10p"]])]
  top.log10p <- if (length(x = finite.log10p) > 0) {
    max(finite.log10p)
  } else {
    -log10(x = p.threshold)
  }
  gwas[["log10p"]][is.infinite(x = gwas[["log10p"]])] <- top.log10p

  # LocusZoom colors
  ld_colors <- c(
    "r2_0-0.2" = "#0000CD",
    "r2_0.2-0.4" = "#00CED1",
    "r2_0.4-0.6" = "#32CD32",
    "r2_0.6-0.8" = "#FFA500",
    "r2_0.8-1.0" = "#FF0000"
  )

  # values from a file replace columns of the same name in the GWAS data,
  # which merge() would otherwise keep as suffixed duplicates
  drop.shared <- function(x, y) {
    shared <- setdiff(
      x = colnames(x = y),
      y = c("chrom.key", "base_pair_location")
    )
    return(x[, setdiff(x = colnames(x = x), y = shared), drop = FALSE])
  }

  # Merge LD data
  if (!is.null(x = ld.file)) {
    ld_data <- LoadLDData(ld.file = ld.file, ssf.chromosomes = ssf.recoded)
    ld_data[["chrom.key"]] <- NormalizeChromosome(
      x = ld_data[["chromosome"]]
    )
    ld_data[["chromosome"]] <- NULL
    gwas <- drop.shared(x = gwas, y = ld_data)
    gwas <- merge(
      x = gwas,
      y = ld_data,
      by = c("chrom.key", "base_pair_location"),
      all.x = TRUE
    )
    gwas[["r2"]] <- as.numeric(x = gwas[["r2"]])
  }

  if ("r2" %in% colnames(x = gwas)) {
    gwas[["ld_category"]] <- cut(
      gwas[["r2"]],
      breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf),
      labels = c(
        "r2_0-0.2", "r2_0.2-0.4",
        "r2_0.4-0.6", "r2_0.6-0.8", "r2_0.8-1.0"
      ),
      include.lowest = TRUE
    )
  }

  # Merge credible set data
  if (!is.null(x = credset.file)) {
    credset_data <- LoadCredibleSets(
      credset.file = credset.file, credset.threshold = credset.threshold,
      ssf.chromosomes = ssf.recoded
    )
    credset_data[["chrom.key"]] <- NormalizeChromosome(
      x = credset_data[["chromosome"]]
    )
    credset_data[["chromosome"]] <- NULL
    gwas <- drop.shared(x = gwas, y = credset_data)
    gwas <- merge(
      x = gwas,
      y = credset_data,
      by = c("chrom.key", "base_pair_location"),
      all.x = TRUE
    )
    gwas[["in_credset"]] <- !is.na(x = gwas[["pip"]])
  }

  # the join key is internal, and should not appear in the returned plot data
  gwas[["chrom.key"]] <- NULL

  # Y-axis limit
  if (is.null(x = ymax)) {
    ymax <- top.log10p * 1.1
  }

  # Build plot
  if ("in_credset" %in% colnames(x = gwas)) {
    if ("ld_category" %in% colnames(x = gwas)) {
      # LD + credible sets
      p <- ggplot(data = gwas, mapping = aes(
        x = .data[["base_pair_location"]],
        y = .data[["log10p"]],
        color = .data[["ld_category"]]
      )) +
        geom_point(
          aes(shape = .data[["in_credset"]], size = .data[["in_credset"]]),
          alpha = 0.6
        ) +
        scale_shape_manual(
          values = c("FALSE" = 16, "TRUE" = 18),
          guide = "none"
        ) +
        scale_size_manual(
          values = c("FALSE" = point.size, "TRUE" = point.size * 2),
          guide = "none"
        ) +
        scale_color_manual(
          values = ld_colors,
          name = expression(LD ~ (r^2)),
          na.value = "grey50"
        )
    } else {
      # Credible sets only
      p <- ggplot(data = gwas, mapping = aes(
        x = .data[["base_pair_location"]],
        y = .data[["log10p"]]
      )) +
        geom_point(
          mapping = aes(
            shape = .data[["in_credset"]],
            size = .data[["in_credset"]],
            color = .data[["in_credset"]]
          ),
          alpha = 0.6
        ) +
        scale_shape_manual(
          values = c("FALSE" = 16, "TRUE" = 18),
          guide = "none"
        ) +
        scale_size_manual(
          values = c("FALSE" = point.size, "TRUE" = point.size * 2),
          guide = "none"
        ) +
        scale_color_manual(
          values = c("FALSE" = point.color, "TRUE" = "#FF0000"),
          name = "Credible set",
          labels = c("FALSE" = "No", "TRUE" = "Yes")
        )
    }
  } else if ("ld_category" %in% colnames(x = gwas)) {
    # LD only
    p <- ggplot(
      data = gwas, mapping = aes(
        x = .data[["base_pair_location"]],
        y = .data[["log10p"]],
        color = .data[["ld_category"]]
      )
    ) +
      geom_point(size = point.size, alpha = 0.6) +
      scale_color_manual(
        values = ld_colors,
        name = expression(LD ~ (r^2)),
        na.value = "grey50"
      )
  } else {
    # Basic plot
    p <- ggplot(
      data = gwas, mapping = aes(
        x = .data[["base_pair_location"]],
        y = .data[["log10p"]]
      )
    ) +
      geom_point(color = point.color, size = point.size, alpha = 0.6)
  }

  # mark the lead variant
  if (!is.null(x = ld.lead.snp)) {
    if (length(x = ld.lead.snp) != 1) {
      stop("ld.lead.snp must be a single variant ID or position")
    }
    is.lead <- rep(x = FALSE, times = nrow(x = gwas))
    if ("variant_id" %in% colnames(x = gwas)) {
      is.lead <- as.character(x = gwas[["variant_id"]]) ==
        as.character(x = ld.lead.snp)
    }
    if (!any(is.lead, na.rm = TRUE)) {
      position <- suppressWarnings(expr = as.numeric(x = ld.lead.snp))
      if (!is.na(x = position)) {
        is.lead <- gwas[["base_pair_location"]] == position
      }
    }
    is.lead[is.na(x = is.lead)] <- FALSE
    if (any(is.lead)) {
      p <- p + geom_point(
        data = gwas[is.lead, , drop = FALSE],
        mapping = aes(
          x = .data[["base_pair_location"]],
          y = .data[["log10p"]]
        ),
        inherit.aes = FALSE,
        shape = 23,
        fill = "#9632B8",
        color = "black",
        size = point.size * 3
      )
    } else {
      warning(
        "Lead variant ", ld.lead.snp, " not found in the GWAS data for this ",
        "region", call. = FALSE
      )
    }
  }

  # Common elements
  p <- p +
    geom_hline(
      yintercept = -log10(x = p.threshold),
      linetype = "dashed",
      color = "red",
      alpha = 0.5
    ) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, ymax)) +
    theme_classic() +
    labs(
      x = paste0(chromosome, " position (bp)"),
      y = expression(-log[10](italic(P)))
    ) +
    theme(
      axis.title.x = if (show.axis) element_text() else element_blank(),
      axis.text.x = if (show.axis) element_text() else element_blank(),
      axis.line.x = if (show.axis) element_line() else element_blank(),
      axis.ticks.x = if (show.axis) element_line() else element_blank()
    ) +
    xlim(c(start(x = region), end(x = region)))

  return(p)
}

#' Scatterplot colored by point density
#'
#' Create a scatterplot using variables in the object metadata
#' and color cells by the density of points in the x-y space.
#'
#' @param object A Seurat object
#' @param x Name of metadata variable to plot on x axis
#' @param y Name of metadata variable to plot on y axis
#' @param log_x log10 transform x values
#' @param log_y log10 transform y values
#' @param quantiles Vector of quantiles to display
#' for x and y data distribution. Must be integer values
#' between 0 and 100.
#' TRUE can be passed as a shorthand way to set
#' `c(5, 10, 90, 95)`. If FALSE or NULL, no quantile
#' information is displayed
#' @param raster Convert points to raster format. If NULL, points will
#' automatically be rasterized if plotting more than 100,000 cells.
#' @param raster.dpi Pixel resolution for rasterized plots.
#' @return Returns a ggplot object
#' @importFrom ggplot2 ggplot aes geom_point scale_color_viridis_c theme_bw scale_x_log10 scale_y_log10 geom_vline geom_hline labs
#' @importFrom rlang .data
#' @importFrom stats quantile
#' @export
#' @concept visualization
DensityScatter <- function(
  object,
  x,
  y,
  log_x = FALSE,
  log_y = FALSE,
  quantiles = NULL,
  raster = NULL,
  raster.dpi = c(512, 512)
) {
  md <- object[[]]
  if (!(x %in% colnames(x = md))) {
    stop(x, " not found")
  }
  if (!(y %in% colnames(x = md))) {
    stop(y, " not found")
  }
  log10p <- function(x) {
    return(log10(x = x + 1))
  }
  null_fn <- function(x) {
    return(x)
  }
  logfnx <- ifelse(test = log_x, yes = log10p, no = null_fn)
  logfny <- ifelse(test = log_y, yes = log10p, no = null_fn)

  md$Density <- get_density(
    x = logfnx(md[[x]]),
    y = logfny(md[[y]]),
    h = c(1, 1)
  )
  md <- md[order(md$Density), ]

  # resolve the automatic case first, so raster is always TRUE or FALSE below
  raster <- raster %||% (nrow(x = md) > 100000)

  if (isTRUE(x = raster) &&
      !requireNamespace(package = "scattermore", quietly = TRUE)) {
    warning("scattermore is not installed, plot cannot be rasterized")
    raster <- FALSE
  }

  # quantiles
  use_quantile <- FALSE
  if (!is.null(x = quantiles)) {
    use_quantile <- TRUE
    # set default if TRUE passed
    if (is.logical(x = quantiles)) {
      if (quantiles) {
        quantiles <- c(5, 10, 90, 95)
      } else {
        use_quantile <- FALSE
      }
    }
    # make sure integers between 0 and 100
    if (!(all(quantiles >= 0) && all(quantiles <= 100))) {
      warning("Quantile values must be between 0 and 100",
        immediate. = TRUE
      )
      use_quantile <- FALSE
    }
    if (any(sapply(X = quantiles, FUN = function(x) x %% 1 != 0))) {
      warning("Quantile values must be integers",
        immediate. = TRUE
      )
      use_quantile <- FALSE
    }
  }
  if (use_quantile) {
    # convert to string
    quantiles <- paste0(quantiles, "%")

    # quantiles for x and y
    x_quant <- quantile(x = md[[x]], probs = seq(0, 1, 0.01))
    y_quant <- quantile(x = md[[y]], probs = seq(0, 1, 0.01))
    xlines <- x_quant[quantiles]
    ylines <- y_quant[quantiles]

    # round
    xlines <- round(x = xlines, digits = 2)
    ylines <- round(x = ylines, digits = 2)
  }
  p <- ggplot(
    data = md,
    mapping = aes(x = .data[[x]], y = .data[[y]], color = .data[["Density"]])
  )
  if (isTRUE(x = raster)) {
    p <- p + scattermore::geom_scattermore(pixels = raster.dpi, pointsize = 3.2)
  } else {
    p <- p + geom_point(size = 1)
  }
  p <- p + scale_color_viridis_c(option = "B") + theme_bw()
  if (log_x) {
    p <- p + scale_x_log10()
  }
  if (log_y) {
    p <- p + scale_y_log10()
  }
  if (use_quantile) {
    p <- p +
      geom_vline(xintercept = unname(obj = xlines), color = "red") +
      geom_hline(yintercept = unname(obj = ylines), color = "red") +
      labs(
        title = "Quantiles",
        subtitle = paste0(
          x, ": ", paste0(names(x = xlines), ":",
            xlines,
            collapse = " "
          ), "\n",
          y, ": ", paste0(names(x = ylines), ":",
            ylines,
            collapse = " "
          )
        )
      )
  }
  return(p)
}

globalVariables(
  names = c("feature", "group", "mn", "norm.value"),
  package = "Signac"
)
#' Plot motif footprinting results
#'
#' @param object A Seurat object
#' @param features A vector of features to plot
#' @param assay Name of assay to use
#' @param group.by A grouping variable
#' @param split.by A metadata variable to split the plot by. For example,
#' grouping by "celltype" and splitting by "batch" will create separate plots
#' for each celltype and batch.
#' @param idents Set of identities to include in the plot
#' @param show.expected Plot the expected Tn5 integration frequency below the
#' main footprint plot
#' @param normalization Method to normalize for Tn5 DNA sequence bias. Options
#' are "subtract", "divide", or NULL to perform no bias correction.
#' @param label TRUE/FALSE value to control whether groups are labeled.
#' @param repel Repel labels from each other
#' @param label.top Number of groups to label based on highest accessibility
#' in motif flanking region.
#' @param label.idents Vector of identities to label. If supplied,
#' `label.top` will be ignored.
#' @export
#' @concept visualization
#' @concept footprinting
#' @importFrom SeuratObject DefaultAssay
#' @importFrom ggplot2 ggplot aes geom_line facet_wrap xlab ylab theme element_blank geom_label guides guide_legend theme_classic
#' @importFrom dplyr group_by summarize top_n slice_max slice_min
#' @import patchwork
PlotFootprint <- function(
  object,
  features,
  assay = NULL,
  group.by = NULL,
  split.by = NULL,
  idents = NULL,
  label = TRUE,
  repel = TRUE,
  show.expected = TRUE,
  normalization = "subtract",
  label.top = 3,
  label.idents = NULL
) {
  assay <- assay %||% DefaultAssay(object = object)
  splitby_str <- "__signac_tmp__"
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("The requested assay is not a ChromatinAssay5.")
  }
  if (!is.null(x = split.by)) {
    if (is.null(x = group.by)) {
      grouping.var <- Idents(object = object)
    } else {
      grouping.var <- object[[group.by]][, 1]
    }
    # combine split.by and group.by information
    combined.var <- paste0(object[[split.by]][, 1], splitby_str, grouping.var)
    object$grouping_tmp <- combined.var
    group.by <- "grouping_tmp"
    if (!is.null(x = idents)) {
      # adjust idents parameter with new split.by information
      idents.keep <- combined.var[grouping.var %in% idents]
      idents <- unique(x = idents.keep)
    }
  }
  # TODO add option to show variance among cells
  plot.data <- GetFootprintData(
    object = object,
    features = features,
    assay = assay,
    group.by = group.by,
    idents = idents
  )
  if (is.null(x = plot.data)) {
    stop("Footprinting data not found")
  }
  motif.sizes <- GetMotifSize(
    object = object,
    features = features,
    assay = assay
  )
  obs <- plot.data[plot.data$class == "Observed", ]
  expect <- plot.data[plot.data$class == "Expected", ]

  # flanks are motif edge to 50 bp each side
  # add flank information (T/F)
  base <- ceiling(motif.sizes / 2)
  flank.pos <- abs(x = obs$position)
  flank.size <- unname(obj = base[obs$feature])
  obs$flanks <- (flank.pos > flank.size) & (flank.pos < (flank.size + 50))

  if (!is.null(normalization)) {
    # need to group by position and motif
    correction.vec <- expect$norm.value
    names(correction.vec) <- paste(expect$position, expect$feature)
    if (normalization == "subtract") {
      obs$norm.value <- obs$norm.value - correction.vec[
        paste(obs$position, obs$feature)
      ]
    } else if (normalization == "divide") {
      obs$norm.value <- obs$norm.value / correction.vec[
        paste(obs$position, obs$feature)
      ]
    } else {
      stop("Unknown normalization method requested")
    }
  }

  # split back into group.by and split.by
  if (!is.null(x = split.by)) {
    splitvar <- strsplit(x = obs[["group"]], split = splitby_str)
    obs[["group"]] <- sapply(X = splitvar, FUN = `[[`, 2)
    obs[["split"]] <- sapply(X = splitvar, FUN = `[[`, 1)
  }

  # find flanking accessibility for each group and each feature
  flanks <- obs[obs$flanks, ]
  flanks <- group_by(.data = flanks, feature, group)
  flankmeans <- summarize(.data = flanks, mn = mean(x = norm.value))

  # find top n groups for each feature
  topmean <- top_n(x = flankmeans, n = label.top, wt = mn)

  # find the top for each feature to determine axis limits, with one row per
  # feature even when groups are tied
  ymax <- slice_max(.data = flankmeans, order_by = mn, n = 1, with_ties = FALSE)
  ymin <- slice_min(.data = flankmeans, order_by = mn, n = 1, with_ties = FALSE)

  # make df for labels. Labels sit at position 75 by default, but the plotted
  # region can be narrower than that, so use the closest position available
  all.positions <- unique(x = obs$position)
  label.position <- all.positions[which.min(x = abs(x = all.positions - 75))]
  label.df <- list()
  sub <- obs[obs$position == label.position, ]
  for (i in seq_along(along.with = features)) {
    if (is.null(x = label.idents)) {
      # determine which idents to label based on flanking accessibility
      groups.use <- topmean[topmean$feature == features[[i]], ]$group
    } else {
      # supplied list of idents to label
      groups.use <- label.idents
    }
    df.sub <- sub[
      (sub$feature == features[[i]]) &
        (sub$group %in% groups.use),
    ]
    label.df[[i]] <- df.sub
  }
  label.df <- do.call(what = rbind, args = label.df)
  obs$label <- NA
  label.df$label <- label.df$group
  obs <- rbind(obs, label.df)

  plotlist <- list()
  for (i in seq_along(along.with = features)) {
    # plot each feature separately rather than using facet
    # easier to manage the "expected" track
    df <- obs[obs$feature == features[[i]], ]
    # without bias correction the values are non-negative, so start at zero
    if (is.null(x = normalization)) {
      min.use <- 0
    } else if (normalization == "subtract") {
      min.use <- -0.5
    } else {
      min.use <- 0.5
    }
    axis.min <- min(min.use, ymin[ymin$feature == features[[i]], ]$mn)
    axis.max <- ymax[ymax$feature == features[[i]], ]$mn + 0.5

    p <- ggplot(
      data = df,
      mapping = aes(
        x = .data[["position"]],
        y = .data[["norm.value"]],
        color = .data[["group"]],
        label = .data[["label"]]
      )
    )
    p <- p +
      geom_line(linewidth = 0.2) +
      xlab("Distance from motif") +
      ylab(label = "Tn5 insertion\nenrichment") +
      theme_classic() +
      ggtitle(label = features[[i]]) +
      ylim(c(axis.min, axis.max)) +
      guides(color = guide_legend(override.aes = list(linewidth = 1)))
    if (!is.null(x = split.by)) {
      p <- p + facet_wrap(facets = ~split)
    }
    if (label) {
      if (repel) {
        if (!requireNamespace(package = "ggrepel", quietly = TRUE)) {
          warning(
            "Please install ggrepel to enable repel=TRUE: ",
            "install.packages('ggrepel')"
          )
          p <- p + geom_label(show.legend = FALSE)
        } else {
          p <- p + ggrepel::geom_label_repel(
            box.padding = 0.5, show.legend = FALSE
          )
        }
      } else {
        p <- p + geom_label(show.legend = FALSE)
      }
    }
    if (show.expected) {
      if (!is.null(x = split.by)) {
        warning("Cannot plot expected enrichment with split.by")
      } else {
        df <- expect[expect$feature == features[[i]], ]
        p1 <- ggplot(
          data = df,
          mapping = aes(x = .data[["position"]], y = .data[["norm.value"]])
        ) +
          geom_line(linewidth = 0.2) +
          xlab("Distance from motif") +
          ylab(label = "Expected\nTn5 enrichment") +
          theme_classic()

        # remove x-axis labels from top plot
        p <- p + theme(
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.line.x.bottom = element_blank(),
          axis.ticks.x.bottom = element_blank()
        )
        p <- p + p1 + plot_layout(ncol = 1, heights = c(3, 1))
      }
    }
    plotlist[[i]] <- p
  }
  plots <- wrap_plots(plotlist)
  return(plots)
}

#' Region heatmap
#'
#' Plot fragment counts within a set of regions.
#'
#' @param object The output of [RegionMatrix()]: a list containing two elements:
#' - `matrix`: a named list of region by position matrices (sparse or dense),
#' one for each group of cells, with the name of each element corresponding to
#' the group identity.
#' - `parameters`: a list of function parameters "upstream", "downstream",
#' "cells" and, optionally, "assay".
#' Optionally, a list of such lists can be supplied for multi-assay plotting.
#' Each element is labelled by its name in the list, or, if the list is
#' unnamed, by the "assay" parameter stored by [RegionMatrix()].
#' @param window Smoothing window to apply (number of bases summed into each
#' bin). Defaults to `(upstream + downstream) / 30`, rounded and at least 1.
#' @param normalize Normalize by number of cells in each group
#' @param order Order regions by the total number of fragments in the region
#' across all included identities
#' @param upstream Number of bases to include upstream of region. If NULL
#' (default), use all bases that were included in the `RegionMatrix` function
#' call (when several matrices are supplied, the smallest stored value). This
#' value cannot be larger than the value for `upstream` given in the original
#' `RegionMatrix` function call; an error is raised if it is.
#' @param downstream Number of bases to include downstream of region. See
#' documentation for `upstream`
#' @param max.cutoff Maximum cutoff value. Data above this value will be clipped
#' to the maximum value. A quantile maximum can be specified in the form of
#' "q##" where "##" is the quantile (eg, "q90" for 90th quantile). If NULL, no
#' cutoff will be set
#' @param cols Vector of colors to use as the maximum value of the color scale.
#' One color must be supplied for each assay. If NULL, the default ggplot2
#' colors are used.
#' @param min.counts Minimum total counts to display region in plot
#' @param idents Cell identities to include. Note that cells cannot be
#' regrouped, this will require re-running `RegionMatrix` to generate a
#' new set of matrices
#' @param group.order Order of groups to be shown in the plot. This should be a
#' character vector. If NULL, the group order will not be changed.
#' @param nrow Number of rows to use when creating plot. If NULL, chosen
#' automatically by ggplot2
#'
#' @seealso RegionMatrix
#'
#' @return Returns a ggplot2 object
#'
#' @importFrom Matrix sparseMatrix
#' @importFrom tidyselect all_of
#' @importFrom tidyr pivot_longer
#' @importFrom ggplot2 ggplot aes facet_wrap geom_raster guides theme .data vars element_blank element_text scale_fill_gradient ylab guide_legend xlab
#' @importFrom scales hue_pal
#' @importFrom patchwork wrap_plots
#'
#' @export
#' @concept visualization
#' @concept heatmap
RegionHeatmap <- function(
  object,
  idents = NULL,
  group.order = NULL,
  normalize = TRUE,
  upstream = NULL,
  downstream = NULL,
  max.cutoff = "q95",
  cols = NULL,
  min.counts = 1,
  window = max(1L, round(x = (upstream + downstream) / 30)),
  order = TRUE,
  nrow = NULL
) {
  # for multiassay support
  object <- NameRegionMatrixList(object = object)
  assay <- names(x = object)

  # resolve the flanking regions before the window default is evaluated
  flanks <- ResolveRegionFlanks(
    object = object,
    upstream = upstream,
    downstream = downstream
  )
  upstream <- flanks$upstream
  downstream <- flanks$downstream

  if (is.null(x = cols)) {
    colors_all <- hue_pal()(length(x = assay))
    names(x = colors_all) <- assay
  } else {
    if (length(x = cols) != length(x = assay)) {
      stop("Wrong number of colors supplied. Must give one color per assay")
    }
    colors_all <- cols
    if (is.null(x = names(x = colors_all))) {
      names(x = colors_all) <- assay
    } else if (!all(names(x = colors_all) %in% assay)) {
      names(x = colors_all) <- assay
    }
  }

  CheckRegionWindow(
    window = window,
    upstream = upstream,
    downstream = downstream
  )

  all.assay <- list()
  for (j in seq_along(along.with = object)) {
    upstream.max <- object[[j]]$parameters$upstream
    matlist <- object[[j]]$matrix
    cells.per.group <- object[[j]]$parameters$cells

    # define clipping
    cols.keep <- (upstream.max - upstream + 1):(upstream.max + downstream + 1)

    if (!is.null(x = idents)) {
      valid.idents <- intersect(x = idents, y = names(x = matlist))
      matlist <- matlist[valid.idents]
    }
    if (length(x = matlist) == 0) {
      stop("None of the requested idents found")
    }

    # clip up/downstream first, so regions are filtered and ordered by the
    # counts that are displayed
    matlist <- lapply(X = matlist, FUN = function(x) {
      x <- x[, cols.keep, drop = FALSE]
      colnames(x) <- seq_len(length.out = ncol(x = x))
      return(x)
    })

    if (j == 1) {
      rsums <- lapply(X = matlist, FUN = rowSums)
      rsums <- Reduce(f = `+`, x = rsums)
      rows.retain <- rsums >= min.counts
      if (!any(rows.retain)) {
        stop(
          "No regions have at least min.counts (", min.counts, ") counts ",
          "within the plotted window"
        )
      }
    }

    # remove low count
    matlist <- lapply(X = matlist, FUN = function(x) {
      x[rows.retain, , drop = FALSE]
    })

    if (order && j == 1) {
      rsums <- lapply(X = matlist, FUN = rowSums)
      rsums <- Reduce(f = `+`, x = rsums)
      order.use <- base::order(rsums)
    }

    df <- list()
    for (i in seq_along(along.with = matlist)) {
      grp.name <- names(x = matlist)[[i]]
      m <- matlist[[i]]

      if (order) {
        m <- m[order.use, , drop = FALSE]
      }

      if (normalize) {
        m <- m / cells.per.group[[grp.name]]
        guide.label <- "Fragment counts\nper cell"
      } else {
        guide.label <- "Fragment\ncount"
      }

      # sum positions into bins of width window, keeping the matrix sparse.
      # bin k covers columns (k - 1) * window + 1 to k * window, and any
      # trailing columns that do not fill a whole bin are dropped
      n.bins <- ncol(x = m) %/% window
      bin.matrix <- sparseMatrix(
        i = seq_len(length.out = n.bins * window),
        j = rep(x = seq_len(length.out = n.bins), each = window),
        x = 1,
        dims = c(ncol(x = m), n.bins)
      )
      smoothed <- as.matrix(x = t(x = m %*% bin.matrix))
      # create dataframe: one row per bin, one column per region
      smoothed <- as.data.frame(x = smoothed)
      colnames(smoothed) <- seq_len(length.out = ncol(x = smoothed))

      # values are clipped once across all groups after the loop, so that the
      # shared colour scale corresponds to a single threshold

      # add extra column as bin ID
      regions <- colnames(x = smoothed)
      smoothed$bin <- seq_len(length.out = nrow(x = smoothed))
      smoothed <- pivot_longer(
        data = smoothed,
        cols = all_of(regions)
      )
      smoothed$group <- grp.name
      df[[i]] <- smoothed
    }
    df <- do.call(what = rbind, args = df)

    # label each bin by its centre. Matrix column c is position
    # c - upstream - 1, and bin k sums columns (k - 1) * window + 1 to
    # k * window
    df$bin <- (df$bin - 1) * window - upstream + (window - 1) / 2
    df$name <- as.numeric(x = df$name)
    df$assay <- assay[[j]]

    all.assay[[j]] <- df
  }
  all.assay <- do.call(what = rbind, args = all.assay)

  if (!is.null(x = max.cutoff) && !is.na(x = max.cutoff)) {
    cutoff <- SetQuantile(cutoff = max.cutoff, data = all.assay$value)
    all.assay$value[all.assay$value > cutoff] <- cutoff
  }

  maxval <- max(all.assay$value)

  all.assay$group <- OrderRegionGroups(
    groups = all.assay$group,
    group.order = group.order
  )

  # create separate heatmap for each assay so that color scales are different
  plist <- list()
  for (i in seq_along(along.with = assay)) {
    data.use <- all.assay[all.assay$assay == assay[[i]], ]
    pp <- ggplot(
      data = data.use,
      mapping = aes(
        x = .data[["bin"]],
        y = .data[["name"]],
        fill = .data[["value"]]
      )
    ) +
      facet_wrap(
        facets = vars(.data[["group"]]),
        scales = "free_y",
        nrow = nrow
      ) +
      geom_raster() +
      theme_browser(legend = TRUE) +
      ylab("Region") +
      # only label the assay when comparing several, e.g. for NTT-seq
      ggtitle(if (length(x = assay) > 1) assay[[i]] else NULL) +
      scale_fill_gradient(
        low = "white",
        high = colors_all[[assay[[i]]]],
        limits = c(0, maxval)
      ) +
      guides(
        fill = guide_legend(
          title = ifelse(
            test = length(x = assay) > 1,
            yes = assay[[i]],
            no = guide.label
          ),
          keywidth = 1 / 2,
          keyheight = 1
        )
      ) +
      theme(
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        axis.title.x = element_blank()
      )
    plist[[i]] <- pp
  }
  p <- wrap_plots(plist, guides = "collect")
  return(p)
}

#' Region plot
#'
#' Plot fragment counts within a set of regions.
#'
#' @param object The output of [RegionMatrix()]: a list containing two elements:
#' - `matrix`: a named list of region by position matrices (sparse or dense),
#' one for each group of cells, with the name of each element corresponding to
#' the group identity.
#' - `parameters`: a list of function parameters "upstream", "downstream",
#' "cells" and, optionally, "assay".
#' Optionally, a list of such lists can be supplied for multi-assay plotting.
#' Each element is labelled by its name in the list, or, if the list is
#' unnamed, by the "assay" parameter stored by [RegionMatrix()].
#' @param window Smoothing window to apply (number of bases summed into each
#' bin). Defaults to `(upstream + downstream) / 500`, rounded and at least 1.
#' @param normalize Normalize by number of cells in each group
#' @param upstream Number of bases to include upstream of region. If NULL
#' (default), use all bases that were included in the `RegionMatrix` function
#' call (when several matrices are supplied, the smallest stored value). This
#' value cannot be larger than the value for `upstream` given in the original
#' `RegionMatrix` function call; an error is raised if it is.
#' @param downstream Number of bases to include downstream of region. See
#' documentation for `upstream`
#' @param idents Cell identities to include. Note that cells cannot be
#' regrouped, this will require re-running [RegionMatrix()] to generate a
#' new set of matrices
#' @param group.order Order of groups to be shown in the plot. This should be a
#' character vector. If NULL, the group order will not be changed.
#' @param nrow Number of rows to use when creating plot. If NULL, chosen
#' automatically by ggplot2
#'
#' @seealso RegionMatrix
#'
#' @return Returns a ggplot2 object
#'
#' @importFrom RcppRoll roll_sum
#' @importFrom ggplot2 ggplot aes facet_wrap guides theme theme_classic element_blank element_text ylab xlab geom_line .data vars
#'
#' @export
#' @concept visualization
#' @concept heatmap
RegionPlot <- function(
  object,
  idents = NULL,
  group.order = NULL,
  normalize = TRUE,
  upstream = NULL,
  downstream = NULL,
  window = max(1L, round(x = (upstream + downstream) / 500)),
  nrow = NULL
) {
  # for multiassay support
  object <- NameRegionMatrixList(object = object)
  assay <- names(x = object)

  # resolve the flanking regions before the window default is evaluated
  flanks <- ResolveRegionFlanks(
    object = object,
    upstream = upstream,
    downstream = downstream
  )
  upstream <- flanks$upstream
  downstream <- flanks$downstream

  CheckRegionWindow(
    window = window,
    upstream = upstream,
    downstream = downstream
  )

  all.assay <- list()
  for (j in seq_along(along.with = object)) {
    upstream.max <- object[[j]]$parameters$upstream
    matlist <- object[[j]]$matrix
    cells.per.group <- object[[j]]$parameters$cells

    # define clipping
    cols.keep <- (upstream.max - upstream + 1):(upstream.max + downstream + 1)

    if (!is.null(x = idents)) {
      valid.idents <- intersect(x = idents, y = names(x = matlist))
      matlist <- matlist[valid.idents]
    }
    if (length(x = matlist) == 0) {
      stop("None of the requested idents found")
    }

    df <- list()
    for (i in seq_along(along.with = matlist)) {
      grp.name <- names(x = matlist)[[i]]
      m <- matlist[[i]]

      # clip up/downstream
      m <- m[, cols.keep, drop = FALSE]
      colnames(m) <- seq_len(length.out = ncol(x = m))

      if (normalize) {
        m <- m / cells.per.group[[grp.name]]
        guide.label <- "Fragment counts\nper cell"
      } else {
        guide.label <- "Fragment\ncount"
      }

      totals <- colSums(x = m)
      smoothed <- roll_sum(x = totals, n = window, by = window)
      df[[i]] <- data.frame(
        "data" = smoothed,
        "group" = grp.name,
        "bin" = seq_along(along.with = smoothed)
      )
    }
    df <- do.call(what = rbind, args = df)

    # label each bin by its centre. Matrix column c is position
    # c - upstream - 1, and bin k sums columns (k - 1) * window + 1 to
    # k * window
    df$bin <- (df$bin - 1) * window - upstream + (window - 1) / 2

    df$assay <- assay[[j]]
    all.assay[[j]] <- df
  }
  all.assay <- do.call(what = rbind, args = all.assay)

  all.assay$group <- OrderRegionGroups(
    groups = all.assay$group,
    group.order = group.order
  )

  p <- ggplot(
    data = all.assay,
    aes(x = .data[["bin"]], y = .data[["data"]], color = .data[["assay"]])
  ) +
    facet_wrap(facets = vars(.data[["group"]]), nrow = nrow) +
    geom_line() +
    theme_classic() +
    theme(
      strip.background = element_blank(),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8)
    ) +
    ylab(label = guide.label) +
    xlab("Distance from center (bp)")
  # only show the assay legend when comparing several, e.g. for NTT-seq
  if (length(x = unique(x = all.assay$assay)) == 1) {
    p <- p + guides(color = "none")
  }

  return(p)
}

#' @importFrom ggplot2 ylab scale_fill_manual unit element_text theme
#' @importMethodsFrom GenomicRanges start end
#' @importFrom SeuratObject WhichCells Idents DefaultAssay Idents<-
#' @importFrom stats median
SingleCoveragePlot <- function(
  object,
  region,
  features = NULL,
  assay = NULL,
  split.assays = FALSE,
  assay.scale = "common",
  show.bulk = FALSE,
  expression.assay = NULL,
  expression.layer = "data",
  annotation = TRUE,
  peaks = TRUE,
  peaks.group.by = NULL,
  ranges = NULL,
  ranges.group.by = NULL,
  ranges.title = "Ranges",
  region.highlight = NULL,
  links = "linkpeaks",
  tile = FALSE,
  tile.size = 100,
  tile.cells = 100,
  bigwig = NULL,
  bigwig.type = "coverage",
  bigwig.scale = "common",
  group.by = NULL,
  split.by = NULL,
  window = 100,
  extend.upstream = 0,
  extend.downstream = 0,
  ymax = NULL,
  scale.factor = NULL,
  cells = NULL,
  idents = NULL,
  heights = NULL,
  max.downsample = 3000,
  downsample.rate = 0.1,
  gwas = NULL,
  gwas.ld.file = NULL,
  gwas.ld.lead.snp = NULL,
  gwas.credset.file = NULL,
  gwas.credset.threshold = 0.01,
  variants = NULL,
  avi = NULL,
  avi.features = c("Expression", "Accessibility", "Total"),
  avi.type = "stacked",
  avi.bins = 200,
  avi.api.key = NULL,
  avi.max.workers = 4,
  avi.verbose = FALSE
) {
  valid.assay.scale <- c("common", "separate")
  if (!(assay.scale %in% valid.assay.scale)) {
    stop(
      "Unknown assay.scale requested. Please choose from: ",
      paste(valid.assay.scale, collapse = ", ")
    )
  }
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = assay, what = "list")) {
    assay <- as.list(x = assay)
  }
  lapply(X = assay, FUN = function(x) {
    if (!inherits(x = object[[x]], what = "ChromatinAssay5")) {
      stop("Requested assay is not a ChromatinAssay5.")
    }
  })
  is.granges <- inherits(x = object[[assay[[1]]]], what = "GRangesAssay")
  if (length(colnames(object)) > length(colnames(object[[assay[[1]]]]))) {
    # the object contains cells that are not in the chromatin assay. Rebuild
    # it with only the chromatin assay cells, carrying the active identities
    # across (the rebuilt object would otherwise have default identities)
    active.idents <- Idents(object = object)
    object <- UpdateChromatinObject(
      object = object,
      chromatin.assay = assay,
      expression.assay = expression.assay,
      features = features
    )
    Idents(object = object) <- droplevels(
      x = active.idents[colnames(x = object)]
    )
  }
  # resolve cells after any rebuild, so that only cells present in the
  # chromatin assay are used
  cells <- cells %||% Cells(x = object)
  cells <- intersect(x = cells, y = colnames(x = object))
  if (length(x = cells) == 0) {
    stop("None of the requested cells are present in the chromatin assay")
  }
  if (!is.null(x = group.by)) {
    Idents(object = object) <- group.by
  }
  if (!is.null(x = idents)) {
    ident.cells <- WhichCells(object = object, idents = idents)
    cells <- intersect(x = cells, y = ident.cells)
  }
  region <- FindRegion(
    object = object,
    region = region,
    assay = assay[[1]],
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  if (!is.null(x = split.by)) {
    # combine split.by and group.by information
    grouping.var <- Idents(object = object)
    combined.var <- paste0(object[[split.by]][, 1], "_", grouping.var)
    object$grouping_tmp <- combined.var
    Idents(object = object) <- "grouping_tmp"
    group.by <- "grouping_tmp"
    if (!is.null(x = idents)) {
      # adjust idents parameter with new split.by information
      idents.keep <- combined.var[grouping.var %in% idents]
      idents <- unique(x = idents.keep)
    }
  }
  obj.groups <- GetGroups(
    object = object,
    group.by = group.by,
    idents = idents
  )

  # subset to used cells
  obj.groups <- obj.groups[cells]

  cm.list <- list()
  sf.list <- list()
  gsf.list <- list()
  for (i in seq_along(along.with = assay)) {
    cutmat <- CutMatrix(
      object = object,
      region = region,
      assay = assay[[i]],
      cells = cells
    )
    cutmat <- FillCutMatrix(cutmat = cutmat, cells = cells, region = region)
    colnames(cutmat) <- start(x = region):end(x = region)
    group.scale.factors <- GroupTotalCounts(
      object = object,
      assay = assay[[i]],
      groups = obj.groups
    )
    scale.factor.use <- scale.factor %||% median(x = group.scale.factors)
    cm.list[[i]] <- cutmat
    sf.list[[i]] <- scale.factor.use
    gsf.list[[i]] <- group.scale.factors
  }
  names(x = cm.list) <- unlist(x = assay)
  p <- CoverageTrack(
    cutmat = cm.list,
    region = region,
    group.scale.factors = gsf.list,
    scale.factor = sf.list,
    window = window,
    ymax = ymax,
    split.assays = split.assays,
    assay.scale = assay.scale,
    obj.groups = obj.groups,
    region.highlight = region.highlight,
    downsample.rate = downsample.rate,
    max.downsample = max.downsample
  )
  # create bigwig tracks
  if (!is.null(x = bigwig)) {
    if (!inherits(x = bigwig, what = "list")) {
      # accept a (named) character vector of file paths
      bigwig <- as.list(x = bigwig)
    }
    if (is.null(x = names(x = bigwig))) {
      names(x = bigwig) <- paste0("bigWig_", seq_along(along.with = bigwig))
    }
    if (length(x = bigwig.type) == 1) {
      bigwig.type <- rep(x = bigwig.type, length(x = bigwig))
    } else if (length(x = bigwig.type) != length(x = bigwig)) {
      stop("Must supply a bigWig track type for each bigWig file")
    }
    # bigWig types can be given as a list, so flatten them to a character
    # vector before counting the files of each type
    bigwig.type <- unlist(x = bigwig.type)
    unique.types <- unique(x = bigwig.type)
    bw.all <- list()
    for (i in seq_along(unique.types)) {
      bw.use <- which(x = bigwig.type == unique.types[[i]])
      # BigwigTrack returns NULL when it cannot read bigWig files (Windows,
      # or rtracklayer not installed). Assign with [ so that a NULL keeps its
      # slot and the heights stay aligned; CombineTracks drops it.
      # A numeric ymax is in coverage units, so only pass a quantile (qXX)
      bw.all[i] <- list(BigwigTrack(
        region = region,
        bigwig = bigwig[bw.use],
        type = unique.types[[i]],
        bigwig.scale = bigwig.scale,
        ymax = if (is.character(x = ymax)) ymax else NULL,
        max.downsample = max.downsample
      ))
    }
    # one height per unique type, in the same order as bw.all
    bigwig.tracks <- CombineTracks(
      plotlist = bw.all,
      heights = as.vector(x = table(bigwig.type)[unique.types])
    )
  } else {
    bigwig.tracks <- NULL
  }
  if (!is.null(x = features)) {
    ex.plot <- ExpressionPlot(
      object = object,
      features = features,
      assay = expression.assay,
      idents = idents,
      cells = cells,
      group.by = group.by,
      layer = expression.layer
    )
    widths <- c(10, length(x = features))
  } else {
    ex.plot <- NULL
    widths <- NULL
  }
  if (is.logical(x = annotation)) {
    if (annotation) {
      gene.plot <- AnnotationPlot(
        object = object[[assay[[1]]]],
        region = region,
        mode = "gene"
      )
    } else {
      gene.plot <- NULL
    }
  } else {
    gene.plot <- AnnotationPlot(
      object = object[[assay[[1]]]],
      region = region,
      mode = annotation
    )
  }
  if (!is.null(x = links)) {
    linkplot.list <- list()
    for (i in seq_along(along.with = links)) {
      # generate links plot for each key
      # LinkPlot returns NULL when there are no links to show
      linkplot.list[i] <- list(LinkPlot(
        object = object[[assay[[1]]]],
        region = region,
        key = links[[i]]
      ))
      if (length(x = links) > 1 && !is.null(x = linkplot.list[[i]])) {
        linkplot.list[[i]] <- linkplot.list[[i]] + ylab(links[[i]])
      }
    }
    linkplot.list <- Filter(f = Negate(f = is.null), x = linkplot.list)
    if (length(x = linkplot.list) > 0) {
      link.plot <- CombineTracks(
        plotlist = linkplot.list,
        heights = rep(1, length(x = linkplot.list))
      )
    } else {
      link.plot <- NULL
    }
  } else {
    link.plot <- NULL
  }
  if (peaks && is.granges) {
    peak.plot <- PeakPlot(
      object = object,
      assay = assay[[1]],
      region = region,
      group.by = peaks.group.by
    )
  } else {
    peak.plot <- NULL
  }
  if (!is.null(x = ranges)) {
    range.plot <- PeakPlot(
      object = object,
      assay = assay[[1]],
      region = region,
      peaks = ranges,
      group.by = ranges.group.by,
      color = "brown3"
    ) +
      ylab(ranges.title)
  } else {
    range.plot <- NULL
  }
  if (tile) {
    # reuse cut matrix
    # TODO implement for multi assay
    tile.df <- ComputeTile(
      cutmatrix = cm.list[[1]],
      groups = obj.groups,
      window = tile.size,
      n = tile.cells,
      order = "total"
    )
    tile.plot <- CreateTilePlot(
      df = tile.df,
      n = tile.cells,
      xlim = c(start(x = region), end(x = region))
    )
  } else {
    tile.plot <- NULL
  }
  if (show.bulk) {
    bulk.groups <- rep(x = "All cells", length(x = obj.groups))
    names(x = bulk.groups) <- names(x = obj.groups)
    bulk.scale.factors <- lapply(X = assay, FUN = function(x) {
      GroupTotalCounts(object = object, assay = x, groups = bulk.groups)
    })
    bulk.plot <- CoverageTrack(
      cutmat = cm.list,
      region = region,
      group.scale.factors = bulk.scale.factors,
      # sf.list holds the resolved (non-NULL) scale factor for each assay
      scale.factor = sf.list,
      assay.scale = assay.scale,
      window = window,
      ymax = ymax,
      obj.groups = bulk.groups,
      downsample.rate = downsample.rate,
      max.downsample = max.downsample
    ) +
      ylab("")
    if (length(x = cm.list) == 1) {
      # a single assay is filled by group, and the bulk has one group
      bulk.plot <- bulk.plot + scale_fill_manual(values = "grey")
    }
    # with several assays the bulk track is filled by assay, so keep the
    # default assay colours used by the main coverage track
  } else {
    bulk.plot <- NULL
  }

  if (!is.null(x = gwas)) {
    # Convert to list if needed (following bigwig pattern)
    if (!inherits(x = gwas, what = "list")) {
      gwas <- list(gwas)
      names(gwas) <- "GWAS"
    }

    # Handle associated parameters - convert to lists with one element per
    # GWAS dataset, recycling a single value
    per.gwas <- function(x, name) {
      if (is.list(x = x) && length(x = x) == 1) {
        x <- x[[1]]
      }
      if (length(x = x) <= 1) {
        return(rep(x = list(x), times = length(x = gwas)))
      }
      if (length(x = x) != length(x = gwas)) {
        stop(
          name, " must be a single value or have one value for each GWAS ",
          "dataset (", length(x = gwas), ")"
        )
      }
      return(as.list(x = x))
    }
    gwas.ld.file <- per.gwas(x = gwas.ld.file, name = "gwas.ld.file")
    gwas.ld.lead.snp <- per.gwas(
      x = gwas.ld.lead.snp,
      name = "gwas.ld.lead.snp"
    )
    gwas.credset.file <- per.gwas(
      x = gwas.credset.file,
      name = "gwas.credset.file"
    )

    # Create tracks
    gwas.all <- list()
    for (i in seq_along(along.with = gwas)) {
      gwas.all[[i]] <- GWASTrack(
        gwas = gwas[[i]],
        region = region,
        ld.file = gwas.ld.file[[i]],
        ld.lead.snp = gwas.ld.lead.snp[[i]],
        credset.file = gwas.credset.file[[i]],
        credset.threshold = gwas.credset.threshold,
        show.axis = FALSE
      )
      if (length(x = gwas) > 1) {
        gwas.all[[i]] <- gwas.all[[i]] + ylab(label = names(x = gwas)[[i]])
      }
    }

    # Combine tracks (following bigwig pattern)
    gwas.tracks <- CombineTracks(
      plotlist = gwas.all,
      heights = rep(10, length(x = gwas))
    )
  } else {
    gwas.tracks <- NULL
  }

  # variants
  if (!is.null(x = variants)) {
    variant.track <- VariantTrack(variants = variants, region = region)
  } else {
    variant.track <- NULL
  }

  # AlphaGenome Atlas AVI SHAP feature attributions
  if (!is.null(x = avi)) {
    avi.track <- AVITrack(
      avi = avi,
      region = region,
      features = avi.features,
      type = avi.type,
      bins = avi.bins,
      show.axis = FALSE,
      api.key = avi.api.key,
      max.workers = avi.max.workers,
      verbose = avi.verbose
    )
  } else {
    avi.track <- NULL
  }

  nident <- length(x = unique(x = obj.groups))
  if (split.assays) {
    nident <- nident * length(x = assay)
  }
  bulk.height <- (1 / nident) * 10
  bw.height <- 10
  gwas.height <- 3
  variants.height <- 1
  avi.height <- 3
  plot.list <- list(
    gwas.tracks,
    variant.track,
    avi.track,
    p,
    bulk.plot,
    bigwig.tracks,
    tile.plot,
    gene.plot,
    peak.plot,
    range.plot,
    link.plot
  )
  if (is.null(x = heights)) {
    # one entry per slot in plot.list; CombineTracks drops the entries for
    # tracks that were not requested along with the NULL plots
    heights <- c(
      gwas.height,
      variants.height,
      avi.height,
      10,
      bulk.height,
      bw.height,
      10, 3, 1, 1, 3
    )
  } else {
    # a user-supplied vector already refers to the displayed tracks, so drop
    # the unused slots before passing it on
    plot.list <- Filter(f = Negate(f = is.null), x = plot.list)
    if (length(x = heights) != length(x = plot.list)) {
      stop(
        "heights must contain one value for each displayed track (",
        length(x = plot.list), " tracks are shown), or be NULL"
      )
    }
  }
  # the expression plot is aligned with the coverage track, which follows the
  # optional GWAS, variant and AVI tracks
  coverage.index <- 1 + sum(!vapply(
    X = list(gwas.tracks, variant.track, avi.track),
    FUN = is.null,
    FUN.VALUE = logical(length = 1)
  ))
  p <- CombineTracks(
    plotlist = plot.list,
    expression.plot = ex.plot,
    heights = heights,
    widths = widths,
    expression.index = coverage.index
  ) & theme(
    legend.key.size = unit(x = 1 / 2, units = "lines"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8)
  )
  return(p)
}

# Coverage Track
#
#' @importFrom ggplot2 geom_area geom_hline facet_wrap xlab ylab aes ylim xlim theme scale_fill_manual geom_rect
#' @importFrom IRanges width subsetByOverlaps
#' @importFrom Seqinfo seqnames seqlevels
#' @importFrom Matrix colSums
#' @importFrom dplyr mutate group_by ungroup slice_sample
#' @importFrom RcppRoll roll_sum
#' @importFrom methods is
#' @importFrom scales hue_pal
#' @importFrom S4Vectors mcols
#' @importFrom withr with_seed
#' @importMethodsFrom GenomicRanges start end
CoverageTrack <- function(
  cutmat,
  region,
  group.scale.factors,
  scale.factor,
  assay.scale,
  obj.groups,
  ymax,
  downsample.rate,
  split.assays = FALSE,
  region.highlight = NULL,
  window = 100,
  max.downsample = 3000
) {
  window.size <- width(x = region)
  levels.use <- levels(x = obj.groups)
  chromosome <- as.character(x = seqnames(x = region))
  start.pos <- start(x = region)
  end.pos <- end(x = region)
  multicov <- length(x = cutmat) > 1
  # NULL or NA means no smoothing. Positions without a complete window are
  # dropped, so limit the window to half the region width
  smooth <- !is.null(x = window) && !is.na(x = window)
  if (smooth) {
    window <- max(1L, min(window, floor(x = window.size / 2)))
  }
  # keep at least two positions per group so that an area can be drawn
  sampling <- max(
    2L,
    as.integer(x = min(max.downsample, window.size * downsample.rate))
  )

  cov.df <- list()
  for (i in seq_along(along.with = cutmat)) {
    coverages <- ApplyMatrixByGroup(
      mat = cutmat[[i]],
      fun = colSums,
      groups = obj.groups,
      group.scale.factors = group.scale.factors[[i]],
      scale.factor = scale.factor[[i]],
      normalize = TRUE
    )
    if (smooth) {
      coverages <- group_by(.data = coverages, group)
      coverages <- mutate(.data = coverages, coverage = roll_sum(
        x = norm.value, n = window, fill = NA, align = "center"
      ))
      coverages <- ungroup(x = coverages)
    } else {
      coverages$coverage <- coverages$norm.value
    }

    coverages <- coverages[!is.na(x = coverages$coverage), ]
    coverages <- group_by(.data = coverages, group)
    coverages <- with_seed(
      seed = 1234,
      code = slice_sample(.data = coverages, n = sampling)
    )
    coverages$Assay <- names(x = cutmat)[[i]]
    if (multicov) {
      if (assay.scale == "separate") {
        # scale to fraction of max for each separately
        # an assay with no signal is left at zero rather than divided by zero
        assay.max <- max(coverages$coverage, na.rm = TRUE)
        if (is.finite(x = assay.max) && assay.max > 0) {
          coverages$coverage <- coverages$coverage / assay.max
        }
      }
    }
    cov.df[[i]] <- coverages
  }
  coverages <- do.call(what = rbind, args = cov.df)
  coverages$Assay <- factor(x = coverages$Assay, levels = names(x = cutmat))
  coverages$assay_group <- paste(coverages$group, coverages$Assay, sep = "_")

  # restore factor levels
  if (!is.null(x = levels.use)) {
    colors_all <- hue_pal()(length(x = levels.use))
    names(x = colors_all) <- levels.use
    coverages$group <- factor(x = coverages$group, levels = levels.use)
  }
  # round up rather than to the nearest value, so the top is never clipped
  covmax <- SignifCeiling(x = max(coverages$coverage, na.rm = TRUE), digits = 2)
  if (is.null(x = ymax)) {
    ymax <- covmax
  } else if (is.character(x = ymax)) {
    if (!startsWith(x = ymax, prefix = "q")) {
      stop("Unknown ymax requested. Must be NULL, a numeric value, or
           a quantile denoted by 'qXX' with XX the desired quantile value,
           e.g. q95 for 95th percentile")
    }
    percentile.use <- as.numeric(
      x = sub(pattern = "q", replacement = "", x = as.character(x = ymax))
    ) / 100
    ymax <- covmax * percentile.use
  }
  ymin <- 0

  # perform clipping
  coverages$coverage[coverages$coverage > ymax] <- ymax

  if (multicov) {
    p <- ggplot(
      data = coverages,
      mapping = aes(x = .data[["position"]], y = .data[["coverage"]], fill = .data[["Assay"]])
    )
  } else {
    p <- ggplot(
      data = coverages,
      mapping = aes(x = .data[["position"]], y = .data[["coverage"]], fill = .data[["group"]])
    )
  }
  # overlay rather than stack assays that share a panel
  p <- p +
    geom_area(
      stat = "identity",
      position = "identity",
      alpha = ifelse(test = !split.assays & multicov, yes = 0.5, no = 1)
    ) +
    geom_hline(yintercept = 0, linewidth = 0.1)
  if (split.assays) {
    p <- p +
      facet_wrap(facets = ~assay_group, strip.position = "left", ncol = 1)
  } else {
    p <- p + facet_wrap(facets = ~group, strip.position = "left", ncol = 1)
  }
  p <- p +
    xlab(label = paste0(chromosome, " position (bp)")) +
    ylab(label = paste0(
      "Normalized signal \n(range ",
      as.character(x = ymin), " - ",
      as.character(x = ymax), ")"
    )) +
    ylim(c(ymin, ymax)) +
    # span the whole region, as smoothing and downsampling drop end positions
    xlim(c(start.pos, end.pos)) +
    theme_browser(legend = multicov) +
    theme(panel.spacing.y = unit(x = 0, units = "line"))
  if (!is.null(x = levels.use) && !multicov) {
    p <- p + scale_fill_manual(values = colors_all)
  }
  if (!is.null(x = region.highlight)) {
    if (!inherits(x = region.highlight, what = "GRanges")) {
      warning("region.highlight must be a GRanges object")
    } else {
      # only draw highlights overlapping the region; others would be clamped
      # to an inverted rectangle that stretches the x-axis
      if (chromosome %in% seqlevels(x = region.highlight)) {
        region.highlight <- subsetByOverlaps(
          x = region.highlight,
          ranges = region,
          ignore.strand = TRUE
        )
      } else {
        region.highlight <- region.highlight[0]
      }
    }
    if (inherits(x = region.highlight, what = "GRanges") &&
          length(x = region.highlight) > 0) {
      md <- mcols(x = region.highlight)
      if ("color" %in% colnames(x = md)) {
        color.use <- md$color
      } else {
        color.use <- rep(x = "grey", length(x = region.highlight))
      }
      df <- data.frame(
        "start" = start(x = region.highlight),
        "end" = end(x = region.highlight),
        "color" = color.use
      )
      df$start <- ifelse(
        test = df$start < start.pos,
        yes = start.pos,
        no = df$start
      )
      df$end <- ifelse(
        test = df$end > end.pos,
        yes = end.pos,
        no = df$end
      )
      n.panels <- if (split.assays) {
        length(x = unique(x = coverages$assay_group))
      } else {
        length(x = unique(x = coverages$group))
      }
      p <- p +
        geom_rect(
          data = df,
          inherit.aes = FALSE,
          aes(
            xmin = .data[["start"]],
            xmax = .data[["end"]],
            ymin = 0,
            ymax = ymax
          ),
          fill = rep(x = df$color, n.panels),
          color = "transparent",
          alpha = 0.2
        )
    }
  }
  return(p)
}

#' Plot Tn5 insertion frequency over a region
#'
#' Plot frequency of Tn5 insertion events for different groups of cells within
#' given regions of the genome. Tracks are normalized using a per-group scaling
#' factor computed as the number of cells in the group multiplied by the mean
#' sequencing depth for that group of cells. This accounts for differences in
#' number of cells and potential differences in sequencing depth between groups.
#'
#' Additional information can be layered on the coverage plot by setting several
#' different options in the CoveragePlot function. This includes showing:
#' * gene annotations
#' * peak positions
#' * additional genomic ranges
#' * additional data stored in a bigWig file, which may be hosted remotely
#' * gene or protein expression data alongside coverage tracks
#' * peak-gene links
#' * the position of individual sequenced fragments as a heatmap
#' * data for multiple chromatin assays simultaneously
#' * a pseudobulk for all cells combined
#'
#' @param object A Seurat object
#' @param region A set of genomic coordinates to show. Can be a GRanges object,
#' a string encoding a genomic position, a gene name, or a vector of strings
#' describing the genomic coordinates or gene names to plot. If a gene name is
#' supplied, annotations must be present in the assay. If a GRanges object
#' containing more than one range is supplied, a separate plot is produced for
#' each range.
#' @param features A vector of features present in another assay to plot
#' alongside accessibility tracks (for example, gene names).
#' @param assay Name of the assay to plot. If a list of assays is provided,
#' data from each assay will be shown overlaid on each track. The first assay in
#' the list will define the assay used for gene annotations, links, and peaks
#' (if shown). The order of assays given defines the plotting order.
#' @param split.assays When plotting data from multiple assays, display each
#' assay as a separate track. If FALSE, data from different assays are overlaid
#' on a single track with transparancy applied.
#' @param assay.scale Scaling to apply to data from different assays. Can be:
#' * "common": plot all assays on a common scale (default)
#' * "separate": plot each assay on a separate scale ranging from zero to the
#'   maximum value for that assay within the plotted region
#' @param show.bulk Include coverage track for all cells combined (pseudo-bulk).
#' Note that this will plot the combined accessibility for all cells included in
#' the plot (rather than all cells in the object).
#' @param expression.assay Name of the assay containing expression data to plot
#' alongside accessibility tracks. Only needed if supplying `features`
#' argument.
#' @param expression.layer Name of layer to pull expression data from. Only
#' needed if supplying the `features` argument.
#' @param annotation Display gene annotations. Set to TRUE or FALSE to control
#' whether genes models are displayed, or choose "transcript" to display all
#' transcript isoforms, or "gene" to display gene models only (same as setting
#' TRUE).
#' @param peaks Display peaks
#' @param peaks.group.by Grouping variable to color peaks by. Must be a variable
#' present in the feature metadata. If NULL, do not color peaks by any variable.
#' @param ranges Additional genomic ranges to plot
#' @param ranges.group.by Grouping variable to color ranges by. Must be a
#' variable present in the metadata stored in the `ranges` genomic ranges.
#' If NULL, do not color by any variable.
#' @param ranges.title Y-axis title for ranges track. Only relevant if
#' `ranges` parameter is set.
#' @param region.highlight Region to highlight on the plot. Should be a GRanges
#' object containing the coordinates to highlight. By default, regions will be
#' highlighted in grey. To change the color of the highlighting, include a
#' metadata column in the GRanges object named "color" containing the color to
#' use for each region.
#' @param links Character vector containing the keys of link information present
#' in the assay to display. Default is "linkpeaks" which is the default key for
#' peak-gene links stored using the [LinkPeaks()] function. If `NULL` or
#' `FALSE`, links will not be displayed. `TRUE` is the same as "linkpeaks".
#' @param tile Display per-cell fragment information in sliding windows. If
#' plotting multi-assay data, only the first assay is shown in the tile plot.
#' @param tile.size Size of the sliding window for per-cell fragment tile plot
#' @param tile.cells Number of cells to display fragment information for in tile
#' plot.
#' @param bigwig A named list or named character vector of bigWig file paths to
#' plot data from. Files can be remotely hosted. The name of each element
#' determines the y-axis label given to the track.
#' @param bigwig.type Type of track to use for bigWig files ("line", "heatmap",
#' or "coverage"). Should either be a single value, or a list of values giving
#' the type for each individual track in the provided list of bigwig files.
#' @param bigwig.scale Same as `assay.scale` parameter, except for bigWig
#' files when plotted with `bigwig.type="coverage"`
#' @param cells Which cells to plot. Default all cells
#' @param idents Which identities to include in the plot. Default is all
#' identities.
#' @param window Smoothing window size. Use `NA` or `NULL` for no smoothing.
#' The window is limited to half the width of the region.
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#' @param ymax Maximum value for Y axis. Can be one of:
#'  - `NULL`: set to the highest value among all the tracks (default)
#'  - qXX: clip the maximum value to the XX quantile (for example, q95 will
#' set the maximum value to 95% of the maximum value in the data). This can
#' help remove the effect of extreme values that may otherwise distort the
#' scale.
#'  - numeric: manually define a Y-axis limit
#'
#' A `qXX` value is also applied to each bigWig track, relative to that
#' track's own data. A numeric value applies to the coverage track only.
#' @param scale.factor Scaling factor for track height. If NULL (default),
#' use the median group scaling factor determined by the total number of counts
#' (`nCount_` metadata column for the assay) in each group, using only the
#' cells included in the plot.
#' @param group.by Name of one or more metadata columns to group (color) the
#' cells by. Default is the current cell identities
#' @param split.by A metadata variable to split the tracks by. For example,
#' grouping by "celltype" and splitting by "batch" will create separate tracks
#' for each combination of celltype and batch.
#' @param heights Relative heights for each displayed track, given in plotting
#' order (top to bottom): GWAS, variants, AVI SHAP, accessibility, pseudobulk,
#' bigWig, tile, gene annotations, peaks, ranges, links. Only the tracks actually shown
#' are counted, so the vector must have one value per displayed track. If
#' `NULL` (default), heights are chosen automatically.
#' @param max.downsample Maximum amount of downsampling to apply. Corresponds to
#' the minimum number of positions to be kept when downsampling. The
#' downsampling rate is adaptive to the window size, but this parameter will set
#' the minimum possible number of positions to include so that plots do not
#' become too sparse when the window size is small.
#' @param downsample.rate Fraction of positions to retain when downsampling.
#' Retaining more positions can give a higher-resolution plot but can make the
#' number of points large, resulting in larger file sizes when saving the plot
#' and a longer period of time needed to draw the plot.
#' @param gwas GWAS summary statistics to display on the plot. Can be the path
#' to a GWAS-SSF file on-disk or a dataframe in the GWAS-SSF format.
#' @param gwas.ld.file Path to LD data file for coloring GWAS points by \eqn{r^2}.
#' Optional.
#' @param gwas.ld.lead.snp Lead variant to highlight in the GWAS track, as a
#' variant ID or base-pair position. See [GWASTrack()].
#' @param gwas.credset.file Path to fine-mapping credible sets file. Optional.
#' @param gwas.credset.threshold Posterior probability threshold for credible
#' sets (default: 0.01)
#' @param variants Dataframe containing variants to display
#' (see [VariantTrack()])
#' @param avi AlphaGenome Atlas AVI SHAP feature attributions to display on
#' the plot. Either a dataframe with one row per variant (see [AVITrack()]
#' and [LoadAVIFromAtlas()]) or `TRUE` to query the AlphaGenome Atlas API for
#' the plotted region. `NULL` or `FALSE` disables the track. The AlphaGenome
#' Atlas covers hg38 only: if the genome of the gene annotations stored in
#' the assay (`genome(Annotation(object))`, or the genome of the assay ranges
#' if the assay has no gene annotations) is set to a different build, the
#' track is skipped with a warning.
#' @param avi.features AVI SHAP features to plot, given as feature column
#' names and/or modality group labels (see [AVITrack()]), or "Total"
#' for the total AVI score. Groups without any feature in the data are skipped.
#' Set to `NULL` to plot all features.
#' @param avi.type Plot type for the AVI SHAP track. One of "stacked" or
#' "heatmap" (see [AVITrack()]).
#' @param avi.bins Number of bins (bars) across the region for the AVI SHAP
#' track.
#' @param avi.api.key AlphaGenome API key, used when `avi = TRUE`. If
#' NULL, the `ALPHA_GENOME_API_KEY` environment variable is used.
#' @param avi.max.workers Number of concurrent Atlas API requests.
#' @param avi.verbose Show Atlas query progress and fallback messages.
#' @param expression.slot Deprecated; use `expression.layer`.
#' @param ... Additional arguments passed to [patchwork::wrap_plots()]
#'
#' @importFrom patchwork wrap_plots
#' @importFrom SeuratObject DefaultAssay
#' @importFrom Seqinfo genome
#' @importFrom lifecycle is_present deprecated deprecate_warn
#' @export
#' @concept visualization
#' @return Returns a [patchwork::patchwork()] object
#' @examples
#' \donttest{
#' fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
#' fragments <- CreateFragmentObject(
#'   path = fpath,
#'   cells = colnames(atac_small),
#'   validate.fragments = FALSE
#' )
#' Fragments(atac_small) <- fragments
#'
#' # Basic coverage plot
#' CoveragePlot(object = atac_small, region = c("chr1:713500-714500"))
#'
#' # Show additional ranges
#' ranges.show <- GenomicRanges::GRanges("chr1:713750-714000")
#' CoveragePlot(
#'   object = atac_small,
#'   region = c("chr1:713500-714500"),
#'   ranges = ranges.show
#' )
#'
#' # Highlight region
#' CoveragePlot(
#'   object = atac_small,
#'   region = c("chr1:713500-714500"),
#'   region.highlight = ranges.show
#' )
#'
#' # Change highlight color
#' ranges.show$color <- "orange"
#' CoveragePlot(
#'   object = atac_small,
#'   region = c("chr1:713500-714500"),
#'   region.highlight = ranges.show
#' )
#'
#' # Show expression data
#' CoveragePlot(
#'   object = atac_small,
#'   region = c("chr1:713500-714500"),
#'   features = "GYG2"
#' )
#' }
CoveragePlot <- function(
  object,
  region,
  features = NULL,
  assay = NULL,
  split.assays = FALSE,
  assay.scale = "common",
  show.bulk = FALSE,
  expression.assay = "RNA",
  expression.layer = "data",
  annotation = TRUE,
  peaks = TRUE,
  peaks.group.by = NULL,
  ranges = NULL,
  ranges.group.by = NULL,
  ranges.title = "Ranges",
  region.highlight = NULL,
  links = "linkpeaks",
  tile = FALSE,
  tile.size = 100,
  tile.cells = 100,
  bigwig = NULL,
  bigwig.type = "coverage",
  bigwig.scale = "common",
  heights = NULL,
  group.by = NULL,
  split.by = NULL,
  window = 100,
  extend.upstream = 0,
  extend.downstream = 0,
  scale.factor = NULL,
  ymax = NULL,
  cells = NULL,
  idents = NULL,
  max.downsample = 3000,
  downsample.rate = 0.1,
  gwas = NULL,
  gwas.ld.file = NULL,
  gwas.ld.lead.snp = NULL,
  gwas.credset.file = NULL,
  gwas.credset.threshold = 0.01,
  variants = NULL,
  avi = NULL,
  avi.features = c("Expression", "Accessibility", "Total"),
  avi.type = "stacked",
  avi.bins = 200,
  avi.api.key = NULL,
  avi.max.workers = 4,
  avi.verbose = FALSE,
  expression.slot = deprecated(),
  ...
) {
  if (is_present(arg = expression.slot)) {
    deprecate_warn(
      when = "2.0.0",
      what = "CoveragePlot(expression.slot)",
      with = "CoveragePlot(expression.layer)"
    )
    expression.layer <- expression.slot
  }
  if (inherits(x = region, what = "GRanges") && length(x = region) > 1) {
    region <- as.list(x = split(x = region, f = seq_along(region)))
  } else if (length(x = region) == 1) {
    region <- list(region)
  }
  links <- CheckLinks(links = links)
  if (isFALSE(x = avi)) {
    avi <- NULL
  }
  if (!is.null(x = avi)) {
    # the AlphaGenome Atlas covers hg38 only
    avi.assay <- (assay %||% DefaultAssay(object = object))[[1]]
    # use the genome of the annotations, falling back to the assay ranges
    avi.annot <- Annotation(object = object[[avi.assay]])
    if (!is.null(x = avi.annot)) {
      build <- genome(x = avi.annot)
    } else if (inherits(x = object[[avi.assay]], what = "GRangesAssay")) {
      build <- genome(x = object[[avi.assay]])
    } else {
      build <- NULL
    }
    build <- unique(x = as.character(x = build))
    build <- build[!is.na(x = build)]
    is.hg38 <- grepl(pattern = "^(hg38|grch38)", x = tolower(x = build))
    if (length(x = build) > 0 && !any(is.hg38)) {
      warning(
        "The AlphaGenome Atlas provides scores for hg38 only, but the genome ",
        "of the '", avi.assay, "' assay is ",
        paste(build, collapse = ", "), ". The AVI SHAP track will not be shown.",
        immediate. = TRUE, call. = FALSE
      )
      avi <- NULL
    }
  }
  plot.list <- lapply(
    X = seq_along(region),
    FUN = function(x) {
      SingleCoveragePlot(
        object = object,
        region = region[[x]],
        features = features,
        expression.assay = expression.assay,
        expression.layer = expression.layer,
        show.bulk = show.bulk,
        annotation = annotation,
        peaks = peaks,
        peaks.group.by = peaks.group.by,
        ranges = ranges,
        ranges.group.by = ranges.group.by,
        ranges.title = ranges.title,
        region.highlight = region.highlight,
        assay = assay,
        split.assays = split.assays,
        assay.scale = assay.scale,
        links = links,
        tile = tile,
        tile.size = tile.size,
        tile.cells = tile.cells,
        bigwig = bigwig,
        bigwig.type = bigwig.type,
        bigwig.scale = bigwig.scale,
        group.by = group.by,
        split.by = split.by,
        window = window,
        ymax = ymax,
        scale.factor = scale.factor,
        extend.upstream = extend.upstream,
        extend.downstream = extend.downstream,
        cells = cells,
        idents = idents,
        heights = heights,
        max.downsample = max.downsample,
        downsample.rate = downsample.rate,
        gwas = gwas,
        gwas.ld.file = gwas.ld.file,
        gwas.ld.lead.snp = gwas.ld.lead.snp,
        gwas.credset.file = gwas.credset.file,
        gwas.credset.threshold = gwas.credset.threshold,
        variants = variants,
        avi = avi,
        avi.features = avi.features,
        avi.type = avi.type,
        avi.bins = avi.bins,
        avi.api.key = avi.api.key,
        avi.max.workers = avi.max.workers,
        avi.verbose = avi.verbose
      )
    }
  )
  return(wrap_plots(plot.list, ...))
}

#' Plot DNA sequence motif
#'
#' Plot position weight matrix or position frequency matrix for different DNA
#' sequence motifs.
#'
#' @param object A Seurat object
#' @param motifs A list of motif IDs or motif names to plot
#' @param assay Name of the assay to use
#' @param use.names Use motif names stored in the motif object
#' @param ... Additional parameters passed to [ggseqlogo::ggseqlogo()]
#'
#' @importFrom SeuratObject DefaultAssay
#' @export
#' @concept visualization
#' @concept motifs
#' @return Returns a [ggplot2::ggplot()] object
#' @examples
#' \donttest{
#' motif.obj <- Motifs(atac_small)
#' MotifPlot(atac_small, motifs = head(colnames(motif.obj)))
#' }
MotifPlot <- function(
  object,
  motifs,
  assay = NULL,
  use.names = TRUE,
  ...
) {
  if (!inherits(x = motifs, what = "character")) {
    stop("Please provide motif names, not a ", class(x = motifs), " vector")
  }
  if (!requireNamespace(package = "ggseqlogo", quietly = TRUE)) {
    stop("Please install ggseqlogo: install.packages('ggseqlogo')")
  }
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "GRangesAssay")) {
    stop("The requested assay is not a GRangesAssay.")
  }
  data.use <- GetMotifData(object = object, assay = assay, slot = "pwm")
  if (length(x = data.use) == 0) {
    stop("Position weight matrix list for the requested assay is empty")
  }
  requested.motifs <- motifs
  missing.motifs <- !(motifs %in% names(x = data.use))
  for (i in seq_along(along.with = motifs)) {
    if (missing.motifs[i]) {
      # try looking up ID
      motifs[i] <- ConvertMotifID(
        object = object, assay = assay, name = motifs[i]
      )
    }
  }
  # motifs not found by name or ID are NA after conversion
  not.found <- is.na(x = motifs) | !(motifs %in% names(x = data.use))
  if (any(not.found)) {
    if (all(not.found)) {
      stop(
        "None of the requested motifs were found in the ", assay,
        " assay: ", paste(requested.motifs, collapse = ", "),
        call. = FALSE
      )
    }
    warning(
      "The following requested motifs were not found in the ", assay,
      " assay and will be skipped: ",
      paste(requested.motifs[not.found], collapse = ", "),
      call. = FALSE
    )
    motifs <- motifs[!not.found]
  }
  data.use <- data.use[motifs]
  if (use.names) {
    names(x = data.use) <- GetMotifData(
      object = object, assay = assay, slot = "motif.names"
    )[motifs]
  }
  p <- ggseqlogo::ggseqlogo(data = data.use, ...)
  return(p)
}

#' Plot fragment length histogram
#'
#' Plot the frequency that fragments of different lengths are present for
#' different groups of cells.
#'
#' @param object A Seurat object
#' @param assay Which assay to use. Default is the active assay.
#' @param region Genomic range to use. Default is fist two megabases of
#' chromosome 1. Can be a GRanges object, a string, or a vector
#' of strings.
#' @param cells Which cells to plot. Default all cells
#' @param group.by Name of one or more metadata columns to group (color) the
#' cells by. Default is the current cell identities
#' @param log.scale Display Y-axis on log scale. Default is FALSE.
#' @param max.length Maximum fragment length to display. Fragments longer than
#' this are not shown. If `NULL`, show all fragment lengths present.
#' @param ... Arguments passed to other functions
#'
#' @importFrom ggplot2 ggplot geom_histogram theme_classic aes facet_wrap scale_y_log10 theme element_blank coord_cartesian
#' @importFrom IRanges IRanges overlapsAny
#' @importFrom GenomicRanges GRanges
#' @importFrom SeuratObject DefaultAssay
#'
#' @export
#' @concept visualization
#' @concept qc
#' @return Returns a [ggplot2::ggplot()] object
#' @examples
#' \donttest{
#' fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
#' Fragments(atac_small) <- CreateFragmentObject(
#'   path = fpath,
#'   cells = colnames(atac_small),
#'   validate.fragments = FALSE
#' )
#' FragmentHistogram(object = atac_small, region = "chr1:10245-780007")
#' }
FragmentHistogram <- function(
  object,
  assay = NULL,
  region = "chr1:1-2000000",
  group.by = NULL,
  cells = NULL,
  log.scale = FALSE,
  max.length = 800,
  ...
) {
  cells <- cells %||% colnames(x = object)
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("The requested assay is not a ChromatinAssay5.")
  }
  reads <- MultiGetReadsInRegion(
    object = object,
    assay = assay,
    region = region,
    cells = cells,
    verbose = FALSE,
    ...
  )
  # GetReadsInRegion widens the query by one base to the left, so drop
  # fragments that end just before the region
  if (nrow(x = reads) > 0) {
    if (!inherits(x = region, what = "GRanges")) {
      region <- GRanges(region)
    }
    frag.ranges <- GRanges(
      seqnames = reads$chr,
      ranges = IRanges(start = reads$start + 1, end = reads$end)
    )
    reads <- reads[overlapsAny(query = frag.ranges, subject = region), ]
  }
  # add group information
  if (is.null(x = group.by)) {
    groups <- Idents(object = object)
  } else {
    md <- object[[]]
    groups <- object[[group.by]]
    groups <- groups[, 1]
    names(x = groups) <- rownames(x = md)
  }
  reads$group <- groups[reads$cell]
  if (!is.null(x = max.length)) {
    n.dropped <- sum(reads$length > max.length)
    if (n.dropped > 0) {
      message(
        n.dropped, " fragments longer than max.length (", max.length,
        " bp) are not shown"
      )
      reads <- reads[reads$length <= max.length, ]
    }
  }
  if (nrow(x = reads) == 0) {
    warning(
      "No fragments found in the requested region",
      call. = FALSE, immediate. = TRUE
    )
    p <- ggplot(data = reads, mapping = aes(x = .data[["length"]]))
  } else if (length(x = unique(x = reads$group)) == 1) {
    p <- ggplot(data = reads, mapping = aes(x = .data[["length"]])) +
      geom_histogram(bins = 200)
  } else {
    p <- ggplot(
      data = reads,
      mapping = aes(x = .data[["length"]], fill = .data[["group"]])
    ) +
      geom_histogram(bins = 200) +
      facet_wrap(~group, scales = "free_y")
  }
  if (!is.null(x = max.length)) {
    # coord_cartesian rather than xlim, which drops the edge bins
    p <- p + coord_cartesian(xlim = c(0, max.length))
  }
  p <- p +
    theme_classic() +
    theme(
      legend.position = "none",
      strip.background = element_blank()
    ) +
    xlab("Fragment length (bp)") +
    ylab("Count")
  if (log.scale) {
    p <- p + scale_y_log10()
  }
  return(p)
}

#' Combine genome region plots
#'
#' This can be used to combine coverage plots, peak region plots, gene
#' annotation plots, and linked element plots. The different tracks are stacked
#' on top of each other and the x-axis combined.
#'
#' @param plotlist A list of plots to combine. Must be from the same genomic
#' region.
#' @param expression.plot Plot containing gene expression information. If
#' supplied, this will be placed to the left of the coverage tracks and aligned
#' with each track
#' @param heights Relative heights for each plot. If NULL, the first plot will
#' be 8x the height of the other tracks.
#' @param expression.index Position in `plotlist` (after removing `NULL`
#' entries) of the plot that the expression plot is aligned with. Default: the
#' first plot.
#' @param widths Relative widths for each plot. Only required if adding a gene
#' expression panel. If NULL, main plots will be 8x the width of the gene
#' expression panel
#' @return Returns a patchworked ggplot2 object. `NULL` entries in
#' `plotlist` are dropped; if no plots remain, `NULL` is returned.
#' @export
#' @importFrom ggplot2 theme element_blank
#' @importFrom patchwork wrap_plots guide_area
#' @concept visualization
#' @examples
#' \donttest{
#' p1 <- PeakPlot(atac_small, region = "chr1:29554-39554")
#' p2 <- AnnotationPlot(atac_small, region = "chr1:29554-39554")
#' CombineTracks(plotlist = list(p1, p2), heights = c(1, 1))
#' }
CombineTracks <- function(
  plotlist,
  expression.plot = NULL,
  heights = NULL,
  widths = NULL,
  expression.index = 1
) {
  # remove any that are NULL
  nullplots <- vapply(
    X = plotlist,
    FUN = is.null,
    FUN.VALUE = logical(length = 1)
  )
  plotlist <- plotlist[!nullplots]
  heights <- heights[!nullplots]

  if (length(x = plotlist) == 0) {
    # nothing to combine, for example when every track could not be created
    return(NULL)
  }
  if (length(x = plotlist) == 1 && is.null(x = expression.plot)) {
    return(plotlist[[1]])
  }

  # remove x-axis from all but last plot
  for (i in seq_len(length.out = length(x = plotlist) - 1)) {
    plotlist[[i]] <- plotlist[[i]] + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.line.x.bottom = element_blank(),
      axis.ticks.x.bottom = element_blank()
    )
  }

  # combine plots
  if (is.null(x = heights)) {
    # set height of first element to 10x more than other elements
    n.plots <- length(x = plotlist)
    heights <- c(8, rep(1, n.plots - 1))
  } else {
    if (length(x = heights) != length(x = plotlist)) {
      stop("Relative height must be supplied for each plot")
    }
  }
  if (!is.null(x = expression.plot)) {
    widths <- widths %||% c(8, 1)
    # two-column grid: the expression plot sits beside the track at
    # expression.index; tracks above and below are stacked in nested
    # patchworks with an empty cell (or the legend) beside them
    n <- length(x = plotlist)
    i <- max(1, min(expression.index, n))
    cells <- list()
    row.heights <- c()
    if (i > 1) {
      above <- seq_len(length.out = i - 1)
      cells <- c(cells, list(
        wrap_plots(plotlist[above], ncol = 1, heights = heights[above]),
        plot_spacer()
      ))
      row.heights <- c(row.heights, sum(heights[above]))
    }
    cells <- c(cells, list(plotlist[[i]], expression.plot))
    row.heights <- c(row.heights, heights[[i]])
    if (i < n) {
      below <- (i + 1):n
      cells <- c(cells, list(
        wrap_plots(plotlist[below], ncol = 1, heights = heights[below]),
        guide_area()
      ))
      row.heights <- c(row.heights, sum(heights[below]))
    } else {
      cells <- c(cells, list(plot_spacer(), guide_area()))
      row.heights <- c(row.heights, 0.01)
    }
    p <- wrap_plots(
      cells, ncol = 2, heights = row.heights, widths = widths,
      guides = "collect"
    )
  } else {
    p <- wrap_plots(plotlist, ncol = 1, heights = heights)
  }
  return(p)
}

#' Plot peaks in a genomic region
#'
#' Display the genomic ranges in a [GRangesAssay-class] object that fall
#' in a given genomic region
#'
#' @param object A [SeuratObject::Seurat()] object
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param region A genomic region to plot
#' @param peaks A GRanges object containing peak coordinates. If NULL, use
#' coordinates stored in the Seurat object.
#' @param group.by Name of variable in feature metadata (if using ranges in the
#' Seurat object) or genomic ranges metadata (if using supplied ranges) to color
#' ranges by. If NULL, do not color by any metadata variable.
#' @param color Color to use. If `group.by` is not NULL, this can be a
#' custom color scale (see examples).
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#'
#' @return Returns a [ggplot2::ggplot()] object
#' @export
#' @concept visualization
#' @importFrom SeuratObject DefaultAssay
#' @importFrom S4Vectors mcols<-
#' @importFrom GenomicRanges start end
#' @importFrom IRanges subsetByOverlaps
#' @importFrom Seqinfo seqnames seqlevels
#' @importFrom ggplot2 ggplot aes geom_segment theme_classic theme xlab ylab element_blank
#' @examples
#' \donttest{
#' # plot peaks in assay
#' PeakPlot(atac_small, region = "chr1:710000-715000")
#'
#' # manually set color
#' PeakPlot(atac_small, region = "chr1:710000-715000", color = "red")
#'
#' # color by a variable in the feature metadata
#' PeakPlot(atac_small, region = "chr1:710000-715000", group.by = "GC.percent")
#' }
PeakPlot <- function(
  object,
  region,
  assay = NULL,
  peaks = NULL,
  group.by = NULL,
  color = "dimgrey",
  extend.upstream = 0,
  extend.downstream = 0
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("The requested assay is not a ChromatinAssay5.")
  }

  if (is.null(x = peaks)) {
    if (!inherits(x = object[[assay]], what = "GRangesAssay")) {
      stop("The requested assay is not a GRangesAssay.")
    } else {
      peaks <- granges(x = object[[assay]])
      md <- object[[assay]][[]]
      mcols(x = peaks) <- md
    }
  }
  region <- FindRegion(
    object = object,
    region = region,
    assay = assay[[1]],
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  # subset to covered range. A region on a sequence with no peaks has no
  # sequence levels in common with the peaks, which subsetByOverlaps would
  # warn about, so return an empty set directly
  if (any(as.character(x = seqnames(x = region)) %in% seqlevels(x = peaks))) {
    peak.intersect <- subsetByOverlaps(x = peaks, ranges = region)
  } else {
    peak.intersect <- peaks[0]
  }
  peak.df <- as.data.frame(x = peak.intersect)
  start.pos <- start(x = region)
  end.pos <- end(x = region)
  chromosome <- seqnames(x = region)

  if (nrow(x = peak.df) > 0) {
    if (!is.null(x = group.by)) {
      if (!(group.by %in% colnames(x = peak.df))) {
        warning("Requested grouping variable not found")
        group.by <- NULL
      }
    }
    peak.df$start[peak.df$start < start.pos] <- start.pos
    peak.df$end[peak.df$end > end.pos] <- end.pos
    if (!is.null(x = group.by)) {
      peak.plot <- ggplot(
        data = peak.df,
        aes(color = .data[[group.by]])
      )
    } else {
      peak.plot <- ggplot(data = peak.df)
    }
    if (!is.null(x = group.by)) {
      peak.plot <- peak.plot +
        geom_segment(aes(x = .data[["start"]], y = 0, xend = .data[["end"]], yend = 0),
          linewidth = 2,
          data = peak.df
        )
    } else {
      peak.plot <- peak.plot +
        geom_segment(aes(x = .data[["start"]], y = 0, xend = .data[["end"]], yend = 0),
          linewidth = 2,
          color = color,
          data = peak.df
        )
    }
  } else {
    # no peaks present in region, make empty panel
    peak.plot <- ggplot(data = peak.df)
  }
  peak.plot <- peak.plot + theme_classic() +
    ylab(label = "Peaks") +
    theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    ) +
    xlab(label = paste0(chromosome, " position (bp)")) +
    xlim(c(start.pos, end.pos))
  return(peak.plot)
}

#' Plot linked genomic elements
#'
#' Display links between pairs of genomic elements within a given region of the
#' genome.
#'
#' @param object A [SeuratObject::Seurat()] object
#' @param region A genomic region to plot
#' @param key Key to use when extracting link information from the Seurat object
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param min.cutoff Minimum absolute score for link to be plotted.
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#' @param scale.linewidth Scale thickness of the line according to link score.
#'
#'
#' @return Returns a [ggplot2::ggplot()] object
#' @export
#' @importFrom IRanges subsetByOverlaps
#' @importFrom GenomicRanges start end
#' @importFrom Seqinfo seqnames
#' @importFrom ggplot2 ggplot geom_hline theme_classic xlim ylab theme element_blank scale_color_gradient2 aes labs
#' @concept visualization
#' @concept links
LinkPlot <- function(
  object,
  region,
  key,
  assay = NULL,
  min.cutoff = 0,
  extend.upstream = 0,
  extend.downstream = 0,
  scale.linewidth = FALSE
) {
  region <- FindRegion(
    object = object,
    region = region,
    assay = assay,
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  chromosome <- seqnames(x = region)

  # extract link information
  links <- Links(object = object, assay = assay)
  links <- links[[key]]

  # if links not set, return NULL
  if (length(x = links) == 0) {
    return(NULL)
  }

  # subset to those in region
  links.keep <- subsetByOverlaps(x = links, ranges = region)

  # filter out links below threshold
  link.df <- as.data.frame(x = links.keep)
  link.df <- link.df[abs(x = link.df$score) > min.cutoff, ]

  # inter-chromosomal links cannot be drawn as an arc
  link.df <- link.df[
    as.character(x = link.df$seqnames1) == as.character(x = link.df$seqnames2),
  ]

  # convert to single start and end position
  # take start of gene and midpoint of peak
  link.df$peak_midpoint <- (link.df$start1 + link.df$end1) / 2
  link.df$genestart <- ifelse(
    test = link.df$strand2 == "-",
    yes = link.df$end2,
    no = link.df$start2
  )
  link.df$start <- ifelse(
    test = link.df$peak_midpoint < link.df$genestart,
    yes = link.df$peak_midpoint,
    no = link.df$genestart
  )
  link.df$end <- ifelse(
    test = link.df$peak_midpoint < link.df$genestart,
    yes = link.df$genestart,
    no = link.df$peak_midpoint
  )

  # remove links outside region
  link.df <- link.df[
    link.df$start >= start(x = region) & link.df$end <= end(x = region),
  ]

  # plot
  if (nrow(x = link.df) > 0) {
    if (!requireNamespace(package = "ggforce", quietly = TRUE)) {
      warning(
        "Please install ggforce to enable LinkPlot plotting: ",
        "install.packages('ggforce')"
      )
      p <- ggplot(data = link.df)
    } else {
      # convert to format for geom_bezier
      link.df$group <- seq_len(length.out = nrow(x = link.df))
      df <- data.frame(
        x = c(
          link.df$start,
          (link.df$start + link.df$end) / 2,
          link.df$end
        ),
        y = c(
          rep(x = 0, nrow(x = link.df)),
          rep(x = -1, nrow(x = link.df)),
          rep(x = 0, nrow(x = link.df))
        ),
        group = rep(x = link.df$group, 3),
        score = rep(link.df$score, 3)
      )
      min.color <- min(0, min(df$score))
      if (scale.linewidth) {
        p <- ggplot(data = df) +
          ggforce::geom_bezier(
            mapping = aes(
              x = .data[["x"]],
              y = .data[["y"]],
              group = .data[["group"]],
              color = .data[["score"]],
              linewidth = abs(x = .data[["score"]])
            )
          ) +
          labs(linewidth = "|score|")
      } else {
        p <- ggplot(data = df) +
          ggforce::geom_bezier(
            mapping = aes(
              x = .data[["x"]],
              y = .data[["y"]],
              group = .data[["group"]],
              color = .data[["score"]]
            )
          )
      }
      p <- p +
        geom_hline(yintercept = 0, color = "grey") +
        scale_color_gradient2(
          low = "red", mid = "grey", high = "blue",
          limits = c(min.color, max(df$score)),
          n.breaks = 3
        )
    }
  } else {
    p <- ggplot(data = link.df)
  }
  p <- p +
    theme_classic() +
    theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    ) +
    ylab("Links") +
    xlab(label = paste0(chromosome, " position (bp)")) +
    xlim(c(start(x = region), end(x = region)))
  return(p)
}

#' Plot gene annotations
#'
#' Display gene annotations in a given region of the genome.
#'
#' @param object A [SeuratObject::Seurat()] object
#' @param region A genomic region to plot
#' @param assay Name of assay to use. If NULL, use the default assay.
#' @param mode Display mode. Choose either "gene" or "transcript" to determine
#' whether genes or transcripts are plotted.
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#'
#' @return Returns a [ggplot2::ggplot()] object
#' @export
#' @importFrom IRanges subsetByOverlaps
#' @importFrom GenomicRanges start end
#' @importFrom Seqinfo seqnames
#' @importFrom ggplot2 theme_classic ylim xlim ylab xlab geom_segment geom_text aes scale_color_manual
#' @importFrom grid arrow
#' @importFrom S4Vectors split
#' @importFrom fastmatch fmatch
#' @concept visualization
#' @examples
#' \donttest{
#' AnnotationPlot(object = atac_small, region = c("chr1:29554-39554"))
#' }
AnnotationPlot <- function(
  object,
  region,
  assay = NULL,
  mode = "gene",
  extend.upstream = 0,
  extend.downstream = 0
) {
  if (mode == "gene") {
    collapse_transcript <- TRUE
    label <- "gene_name"
  } else if (mode == "transcript") {
    collapse_transcript <- FALSE
    label <- "tx_id"
  } else {
    stop("Unknown mode requested, choose either 'gene' or 'transcript'")
  }
  annotation <- Annotation(object = object, assay = assay)
  if (is.null(x = annotation)) {
    return(NULL)
  }
  region <- FindRegion(
    object = object,
    region = region,
    assay = assay,
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  start.pos <- start(x = region)
  end.pos <- end(x = region)
  chromosome <- seqnames(x = region)

  # get the genes that overlap region, then subset to include only those
  # genes. This avoids truncating the gene if it runs outside the region
  annotation <- annotation[
    as.character(x = seqnames(x = annotation)) == as.character(x = chromosome)
  ]
  annotation$plot_key <- AnnotationKey(
    annotation = annotation, collapse_transcript = collapse_transcript
  )
  annotation.subset <- subsetByOverlaps(x = annotation, ranges = region)
  keys.keep <- unique(x = annotation.subset$plot_key)
  # genes are drawn from their exons, so a gene without exons is not drawn
  annotation.subset <- annotation[
    fmatch(x = annotation$plot_key, table = keys.keep, nomatch = 0L) > 0L &
      annotation$type == "exon"
  ]

  if (length(x = annotation.subset) == 0) {
    # make empty plot
    p <- ggplot(data = data.frame())
    y_limit <- c(0, 1)
  } else {
    annotation_df_list <- reformat_annotations(
      annotation = annotation.subset,
      start.pos = start.pos,
      end.pos = end.pos
    )
    p <- ggplot() +
      # exons
      geom_segment(
        data = annotation_df_list$exons,
        mapping = aes(
          x = .data[["start"]],
          y = annotation_df_list$exons$dodge,
          xend = .data[["end"]],
          yend = annotation_df_list$exons$dodge,
          color = .data[["strand"]]
        ),
        show.legend = FALSE,
        linewidth = 3
      ) +
      # gene body
      geom_segment(
        data = annotation_df_list$labels,
        mapping = aes(
          x = .data[["start"]],
          y = .data[["dodge"]],
          xend = .data[["end"]],
          yend = .data[["dodge"]],
          color = .data[["strand"]]
        ),
        show.legend = FALSE,
        linewidth = 1 / 2
      )
    if (nrow(x = annotation_df_list$plus) > 0) {
      # forward strand arrows
      p <- p + geom_segment(
        data = annotation_df_list$plus,
        mapping = aes(
          x = .data[["start"]],
          y = annotation_df_list$plus$dodge,
          xend = .data[["end"]],
          yend = annotation_df_list$plus$dodge,
          color = .data[["strand"]]
        ),
        arrow = arrow(
          ends = "last",
          type = "open",
          angle = 45,
          length = unit(x = 0.04, units = "inches")
        ),
        show.legend = FALSE,
        linewidth = 1 / 2
      )
    }
    if (nrow(x = annotation_df_list$minus) > 0) {
      # reverse strand arrows
      p <- p + geom_segment(
        data = annotation_df_list$minus,
        mapping = aes(
          x = .data[["start"]],
          y = annotation_df_list$minus$dodge,
          xend = .data[["end"]],
          yend = annotation_df_list$minus$dodge,
          color = .data[["strand"]]
        ),
        arrow = arrow(
          ends = "first",
          type = "open",
          angle = 45,
          length = unit(x = 0.04, units = "inches")
        ),
        show.legend = FALSE,
        linewidth = 1 / 2
      )
    }
    # label genes
    n_stack <- max(annotation_df_list$labels$dodge)
    annotation_df_list$labels$dodge <- annotation_df_list$labels$dodge + 0.2
    p <- p + geom_text(
      data = annotation_df_list$labels,
      mapping = aes(x = .data[["position"]], y = .data[["dodge"]], label = .data[[label]]),
      size = 2.5
    )
    y_limit <- c(0.9, n_stack + 0.4)
    # name the values so that a strand keeps the same colour whether or not
    # the other strands are present in the region
    p <- p + scale_color_manual(
      values = c("+" = "darkblue", "-" = "darkgreen", "*" = "grey40")
    )
  }
  p <- p +
    theme_classic() +
    ylab("Genes") +
    xlab(label = paste0(chromosome, " position (bp)")) +
    xlim(start.pos, end.pos) +
    ylim(y_limit) +
    theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  return(p)
}

#' Plot gene expression
#'
#' Display gene expression values for different groups of cells and different
#' genes. Genes will be arranged on the x-axis and different groups stacked on
#' the y-axis, with expression value distribution for each group shown as a
#' violin plot. This is designed to work alongside a genomic coverage track,
#' and the plot will be able to be aligned with coverage tracks for the same
#' groups of cells.
#'
#' @param object A Seurat object
#' @param features A list of features to plot
#' @param assay Name of the assay storing expression information
#' @param layer Name of layer to pull expression data from
#' @param group.by A grouping variable to group cells by. If NULL, use the
#' current cell identities
#' @param idents A list of identities to include in the plot. If NULL, include
#' all identities
#' @param cells Vector of cells to include in the plot. If NULL, include all
#' cells. Groups with no cells in the expression assay are shown as zero.
#' @param slot Which slot to pull expression data from
#'
#' @importFrom SeuratObject DefaultAssay as.sparse
#' @importFrom ggplot2 ggplot geom_violin facet_wrap aes theme_classic element_blank scale_x_continuous scale_fill_manual theme ggtitle element_text
#' @importFrom scales hue_pal
#' @importFrom patchwork wrap_plots
#' @importFrom fastmatch fmatch
#' @importFrom lifecycle deprecated deprecate_soft
#'
#' @export
#' @concept visualization
#' @examples
#' \donttest{
#' ExpressionPlot(atac_small, features = "ASMTL", assay = "RNA")
#' }
ExpressionPlot <- function(
  object,
  features,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  cells = NULL,
  layer = "data",
  slot = deprecated()
) {
  if (is_present(arg = slot)) {
    deprecate_soft(
      when = "2.0.0",
      what = "ExpressionPlot(slot = )",
      with = "ExpressionPlot(layer = )"
    )
    layer <- slot %||% layer
  }
  assay <- assay %||% DefaultAssay(object = object)
  obj.groups <- GetGroups(
    object = object,
    group.by = group.by,
    idents = NULL
  )
  cells <- cells %||% names(x = obj.groups)
  cells <- intersect(x = cells, y = names(x = obj.groups))
  if (!is.null(x = idents)) {
    cells <- cells[
      fmatch(x = obj.groups[cells], table = idents, nomatch = 0L) > 0
    ]
  }
  if (length(x = cells) == 0) {
    stop("No cells to plot")
  }
  # every group with plotted cells gets a violin, so the plot lines up with a
  # coverage track for the same cells
  groups.plot <- unique(x = as.character(x = obj.groups[cells]))
  expr.cells <- intersect(x = cells, y = colnames(x = object[[assay]]))
  # combines split layers (e.g. data.1 and data.2 after merge())
  data.plot <- GetLayerData(
    object = object[[assay]],
    layer = layer,
    features = features,
    cells = expr.cells
  )
  common.features <- intersect(features, rownames(x = data.plot))
  if (length(x = common.features) == 0) {
    stop("None of the requested features were found in the assay")
  } else if (length(x = common.features) != length(x = features)) {
    warning(
      "Some features not found: ",
      setdiff(x = features, y = rownames(x = data.plot))
    )
    features <- common.features
  }
  data.plot <- data.plot[features, , drop = FALSE]
  # if levels set, define colors based on all groups
  levels.use <- levels(x = obj.groups)
  if (!is.null(x = levels.use)) {
    colors_all <- hue_pal()(length(x = levels.use))
    names(x = colors_all) <- levels.use
  }
  obj.groups <- obj.groups[expr.cells]
  # construct data frame
  if (inherits(x = data.plot, what = "IterableMatrix")) {
    data.plot <- as.sparse(x = data.plot)
  }
  if (length(x = expr.cells) == 0) {
    df <- data.frame(
      gene = character(),
      expression = numeric(),
      group = obj.groups
    )
  } else if (length(x = features) == 1) {
    df <- data.frame(
      gene = features,
      expression = as.vector(x = data.plot),
      group = obj.groups
    )
  } else {
    df <- lapply(X = features, FUN = function(i) {
      data.frame(
        gene = i,
        expression = data.plot[i, ],
        group = obj.groups
      )
    })
    df <- do.call(what = rbind, args = df)
  }
  missing.levels <- setdiff(
    x = groups.plot,
    y = unique(x = as.character(x = df$group))
  )
  if (length(x = missing.levels) > 0) {
    # fill missing idents with zero
    for (i in features) {
      df.1 <- data.frame(
        gene = i,
        expression = 0,
        group = missing.levels
      )
      df <- rbind(df, df.1)
    }
  }
  p.list <- list()
  lower.limit <- ifelse(test = layer == "scale.data", yes = NA, no = 0)
  for (i in seq_along(along.with = features)) {
    df.use <- df[df$gene == features[[i]], ]
    p <- ggplot(data = df.use, aes(
      x = .data[["expression"]], y = .data[["gene"]], fill = .data[["group"]]
    )) +
      geom_violin(linewidth = 1 / 4) +
      facet_wrap(~group, ncol = 1, strip.position = "right") +
      theme_classic() +
      scale_x_continuous(position = "bottom", limits = c(lower.limit, NA)) +
      # name the gene above the column of violins rather than on the y axis
      ggtitle(label = features[[i]]) +
      theme(
        plot.title = element_text(size = 8, hjust = 0.5),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_blank(),
        strip.background = element_blank(),
        strip.text.y = element_blank(),
        legend.position = "none"
      )
    if (!is.null(x = levels.use)) {
      p <- p + scale_fill_manual(values = colors_all)
    }
    p.list[[i]] <- p
  }
  p <- wrap_plots(p.list, ncol = length(x = p.list))
  return(p)
}

#' Plot strand concordance vs. VMR
#'
#' Plot the Pearson correlation between allele frequencies on each strand
#' versus the log10 mean-variance ratio for the allele.
#'
#' @param variants A dataframe containing variant information. This should be
#' computed using [IdentifyVariants()]
#' @param min.cells Minimum number of high-confidence cells detected with the
#' variant for the variant to be displayed.
#' @param concordance.threshold Strand concordance threshold
#' @param vmr.threshold Mean-variance ratio threshold
#'
#' @concept mito
#' @concept visualization
#' @importFrom scales comma
#' @export
#' @importFrom ggplot2 ggplot aes geom_point labs scale_y_log10 geom_vline geom_hline theme_classic scale_color_manual theme
VariantPlot <- function(
  variants,
  min.cells = 2,
  concordance.threshold = 0.65,
  vmr.threshold = 0.01
) {
  high.conf <- variants[variants$n_cells_conf_detected >= min.cells, ]
  high.conf$pos <- high.conf$vmr > vmr.threshold &
    high.conf$strand_correlation > concordance.threshold
  p <- ggplot(
    data = high.conf,
    mapping = aes(x = .data[["strand_correlation"]], y = .data[["vmr"]], color = .data[["pos"]])
  ) +
    geom_point() +
    labs(x = "Strand concordance", y = "Variance-mean ratio") +
    geom_vline(
      xintercept = concordance.threshold, color = "black", linetype = 2
    ) +
    geom_hline(
      yintercept = vmr.threshold, color = "black", linetype = 2
    ) +
    scale_color_manual(values = c("black", "firebrick")) +
    scale_y_log10(labels = comma) +
    theme_classic() +
    theme(legend.position = "none")
  return(p)
}

#' Plot variant positions
#'
#' Plot variant positions within a genomic region.
#'
#' @param variants Data frame with columns: position (numeric), rsid
#' (character), color (character). Each row defines one SNP marker to display.
#' @param region Genomic region ([GenomicRanges::GRanges] or a string like
#' "chr10:112900000-113100000" that can be converted to `GRanges`)
#'
#' @return Returns a ggplot2 object
#' @export
#' @concept visualization
#' @importFrom ggplot2 geom_segment geom_text ylim margin labs aes scale_color_identity
#' @examples
#' # Define SNPs to mark
#' variants <- data.frame(
#'   position = c(112951996, 112952395),
#'   rsid = c("rs10885396", "rs7094871"),
#'   color = c("steelblue", "darkred")
#' )
#'
#' # Create stacked plot
#' VariantTrack(
#'   variants = variants,
#'   region = "chr10:112990000-113010000"
#' )
VariantTrack <- function(
  variants,
  region
) {
  if (!inherits(x = region, what = "GRanges")) {
    region <- GRanges(region)
  }

  chromosome <- as.character(x = seqnames(x = region))
  start.pos <- start(x = region)
  end.pos <- end(x = region)

  snp_plot <- ggplot(data = variants) +
    geom_segment(
      aes(
        x = .data[["position"]],
        xend = .data[["position"]],
        y = 0,
        yend = 1,
        color = .data[["color"]]
      ),
      linewidth = 1,
    ) +
    geom_text(
      aes(x = .data[["position"]], y = 1.2, label = .data[["rsid"]]),
      size = 3.5, fontface = "italic"
    ) +
    scale_color_identity() +
    theme_browser() +
    xlim(start.pos, end.pos) +
    ylim(0, 1.5) +
    labs(
      x = paste0(chromosome, " position (bp)"),
      y = "Variants"
    ) +
    theme(plot.margin = margin(t = 5, r = 5, b = 0, l = 5))

  return(snp_plot)
}

#' Plot AlphaGenome Atlas AVI SHAP feature attributions
#'
#' Plot AlphaGenome Variant Impact (AVI) SHAP feature attributions from the
#' AlphaGenome Atlas across a genomic region. For each variant, the AlphaGenome
#' Atlas decomposes the raw AVI score into 18 additive SHAP contributions, one
#' per input feature (chromatin accessibility, TF binding, histone marks,
#' expression, splicing, protein impact, conservation, etc.). This function
#' summarizes those attributions along the genome and draws them as a track
#' that can be combined with other Signac genome browser tracks (see
#' [CoveragePlot()]).
#'
#' The 18 AVI input features (named as in the AlphaGenome Atlas publication
#' and API) are grouped by modality for display:
#'
#' * **Accessibility**: `MAX_ABS_ATAC`, `MAX_ABS_DNASE`
#' * **TF binding**: `MAX_ABS_CHIP_TF`
#' * **Histone**: `MAX_ABS_CHIP_HISTONE`
#' * **Expression**: `MAX_ABS_CAGE`, `MAX_ABS_PROCAP`, `MAX_ABS_RNA_SEQ`
#' * **Polyadenylation**: `MAX_ABS_POLYADENYLATION`
#' * **Splicing**: `MERGED_SPLICING`
#' * **Contact maps**: `MAX_ABS_CONTACT_MAPS`
#' * **Protein**: `ALPHAMISSENSE`, `PROTEIN_TERMINATION`, `START_LOST`,
#'   `STOP_LOST`
#' * **Conservation**: `PHASTCONS_470_WAY`, `CACTUS_241_WAY`
#' * **Indel**: `IS_INSERTION`, `IS_DELETION`
#'
#' By default the Expression and Accessibility groups are shown. Other
#' features can be selected by column name or by group label, for example
#' `features = c("Accessibility", "Splicing")`, and `features = NULL`
#' shows all features. Only these 18 columns are treated as feature
#' attributions; other numeric columns, such as `AVI_SCORE`, are ignored
#' unless requested explicitly by name. The total impact score
#' (the raw AVI score, which equals the sum of all feature attributions) can
#' be requested with `features = "Total"`. In the "stacked" plot type the
#' total is drawn as points over the stacked feature contributions (as on the
#' AlphaGenome Atlas website) rather than being stacked itself. Note that the raw AVI score is on the model logit
#' scale; the PHRED-scaled AVI score shown on the AlphaGenome Atlas website can
#' be retrieved separately with `scorer = "AVI_SCORE"` in
#' [LoadAVIFromAtlas()].
#'
#' The Atlas contains three SNVs at each genomic position (one per alternate
#' allele). Following the AlphaGenome Atlas publication, the variant with the
#' largest absolute total AVI score is kept at each position. The region is
#' then divided into `bins` equal-width bins and each bin shows the value of
#' largest magnitude among its positions, so that sharp SHAP peaks are
#' preserved while large regions remain fast to plot. Positions without a
#' variant contribute a value of zero.
#'
#' @param avi AVI SHAP feature attributions. Either a `data.frame` with one
#' row per variant containing chromosome, position, ref and alt columns along
#' with one numeric column per feature (for example as returned by
#' [LoadAVIFromAtlas()]), or `TRUE` to query the AlphaGenome Atlas API for the
#' region (see [LoadAVIFromAtlas()]; requires the **reticulate** package, the
#' `alphagenome` Python package, and an API key). If no variants fall in the
#' region an empty track is drawn.
#' @param region Genomic region ([GenomicRanges::GRanges] or a string that can
#' be converted to `GRanges` like "chr11:5225000-5230000")
#' @param features Features to plot, given as feature column names and/or
#' modality group labels (see Details), or "Total" for the total
#' AVI score. Groups without any feature in the data are skipped. Set to `NULL`
#' to plot all features. Features are stacked and listed in the legend in the
#' order given.
#' @param group.features Combine features into modality groups (see Details)
#' before plotting. If `FALSE`, each feature is
#' shown separately.
#' @param type Plot type. One of "stacked" (stacked bars showing the signed
#' contribution of each feature group) or "heatmap" (one row per feature
#' group, colored by SHAP value).
#' @param bins Number of bars (bins) to display across the region. Each bin
#' is `width(region) / bins` bp wide.
#' @param ymax Maximum absolute y-axis value for the "stacked" plot type. If
#' `NULL`, determined from the data.
#' @param colors Named vector of colors for feature groups (or features,
#' if `group.features = FALSE`). Groups without an entry use the default
#' palette.
#' @param y_label Y-axis label. If `NULL`, "AVI SHAP" is used, or "AVI score
#' (raw)" when only the total AVI score is plotted.
#' @param show.axis Show x-axis (default: TRUE)
#' @param api.key AlphaGenome API key, used when `avi = TRUE`. If
#' `NULL`, the `ALPHA_GENOME_API_KEY` environment variable is used.
#' @param max.workers Number of concurrent requests to the Atlas API when
#' `avi = TRUE` (see [LoadAVIFromAtlas()]).
#' @param max.retries Maximum number of retries per throttled Atlas API
#' request when `avi = TRUE` (see [LoadAVIFromAtlas()]).
#' @param verbose Show Atlas query progress messages when `avi = TRUE`.
#'
#' @return Returns a [ggplot2::ggplot()] object
#'
#' @references Cheng et al. (2026). AlphaGenome Atlas: in silico mutagenesis of
#' the entire human genome improves prioritization and interpretation of
#' non-coding variants
#' <https://deepmind.google.com/science/alphagenome/atlas>
#'
#' @importFrom ggplot2 ggplot aes geom_col geom_point geom_hline geom_tile scale_fill_manual scale_fill_gradient2 scale_shape_manual guides guide_legend coord_cartesian xlab ylab theme element_blank
#' @importFrom GenomicRanges GRanges start end width
#' @importFrom Seqinfo seqnames
#' @importFrom scales hue_pal
#' @importFrom stats setNames
#' @export
#' @concept visualization
#' @concept alphagenome
#' @examples
#' # simulated AVI SHAP feature attributions for three positions
#' avi <- data.frame(
#'   chromosome = "chr1",
#'   position = rep(c(713600, 713800, 714200), each = 3),
#'   ref = "A",
#'   alt = rep(c("C", "G", "T"), times = 3),
#'   MAX_ABS_ATAC = runif(9, 0, 1),
#'   MERGED_SPLICING = runif(9, 0, 2),
#'   CACTUS_241_WAY = runif(9, -0.5, 0.5)
#' )
#' # expression and accessibility features (default)
#' AVITrack(avi = avi, region = "chr1:713500-714500")
#' # all features, one row per modality group
#' AVITrack(avi = avi, region = "chr1:713500-714500", features = NULL,
#'          type = "heatmap")
#' # feature contributions with the total AVI score overlaid
#' AVITrack(avi = avi, region = "chr1:713500-714500",
#'          features = c("Accessibility", "Splicing", "Total"))
#'
#' \dontrun{
#' # query the AlphaGenome Atlas API (requires ALPHA_GENOME_API_KEY)
#' AVITrack(avi = TRUE, region = "chr11:5225000-5230000")
#' }
AVITrack <- function(
  avi,
  region,
  features = c("Expression", "Accessibility", "Total"),
  group.features = TRUE,
  type = "stacked",
  bins = 200,
  ymax = NULL,
  colors = NULL,
  y_label = NULL,
  show.axis = TRUE,
  api.key = NULL,
  max.workers = 4,
  max.retries = 5,
  verbose = FALSE
) {
  possible.types <- c("stacked", "heatmap")
  if (!(type %in% possible.types)) {
    stop(
      "Invalid type requested. Choose ",
      paste(possible.types, collapse = ", ")
    )
  }
  if (!inherits(x = region, what = "GRanges")) {
    region <- GRanges(region)
  }
  if (length(x = region) != 1) {
    stop("region must describe a single genomic range")
  }
  if (isTRUE(x = avi)) {
    avi <- LoadAVIFromAtlas(
      region = region, api.key = api.key, max.workers = max.workers,
      max.retries = max.retries, verbose = verbose
    )
  } else if (inherits(x = avi, what = "data.frame")) {
    avi <- as.data.frame(x = avi)
    avi <- CheckAVIColumns(avi = avi)
    # ignore the "chr" prefix, so that "1" matches a region on "chr1"
    keep <- NormalizeChromosome(x = avi[["chromosome"]]) ==
      NormalizeChromosome(x = as.character(x = seqnames(x = region))) &
      avi[["position"]] >= start(x = region) &
      avi[["position"]] <= end(x = region)
    avi <- avi[keep, , drop = FALSE]
  } else {
    stop("avi must be a data.frame or TRUE to query the Atlas API")
  }
  if (nrow(x = avi) == 0) {
    message("No AVI data found in region; drawing an empty track")
  }
  # the SHAP attributions sum to the raw AVI score
  all.features <- AVIFeatureColumns(avi = avi, allow.empty = TRUE)
  if (length(x = all.features) > 0) {
    avi[["Total"]] <- rowSums(
      x = as.matrix(x = avi[, all.features, drop = FALSE]), na.rm = TRUE
    )
  }
  features <- ResolveAVIFeatures(avi = avi, features = features)
  collapsed <- CollapseAVIAlleles(avi = avi, features = features)
  # combine contributions of features in the same group
  if (group.features) {
    feature.groups <- AVIFeatureGroups(features = features)
    tracks <- unique(x = unname(obj = feature.groups))
    for (track in tracks) {
      members <- features[feature.groups == track]
      collapsed[[track]] <- rowSums(
        x = as.matrix(x = collapsed[, members, drop = FALSE]), na.rm = TRUE
      )
    }
  } else {
    tracks <- features
  }
  # groups are ordered as the features were requested (or as the columns
  # appear in the data when features = NULL)
  group.levels <- unique(x = tracks)
  # the attributions are labelled "AVI SHAP" as in the Atlas publication; on
  # its own the total is the raw AVI score
  only.total <- identical(x = group.levels, y = "Total")
  value.label <- if (only.total) "AVI score (raw)" else "AVI SHAP"
  y_label <- y_label %||% value.label

  # bin, keeping the value of largest magnitude in each bin
  long <- BinAVI(
    values = collapsed,
    region = region,
    tracks = tracks,
    bins = bins,
    rank.by = if (type == "stacked") "Total" else NULL
  )
  bin.size <- attr(x = long, which = "bin.size")
  long[["group"]] <- factor(x = long[["group"]], levels = group.levels)
  feature.table <- AVIFeatureTable()
  defaults <- c(
    setNames(object = feature.table[["color"]], nm = feature.table[["group"]]),
    "Total" = "#000000"
  )
  colors <- c(colors, defaults)
  colors <- colors[!duplicated(x = names(x = colors))]
  missing.groups <- setdiff(x = group.levels, y = names(x = colors))
  if (length(x = missing.groups) > 0) {
    colors <- c(
      colors,
      setNames(
        object = hue_pal()(length(x = missing.groups)),
        nm = missing.groups
      )
    )
  }
  colors <- colors[group.levels]

  chromosome <- as.character(x = seqnames(x = region))
  xlim <- c(start(x = region), end(x = region))
  if (type == "stacked") {
    ylim <- NULL
    if (!is.null(x = ymax)) {
      ylim <- c(min(0, -ymax), ymax)
    }
    # the total is drawn over the stacked components rather than stacked
    has.total <- "Total" %in% group.levels && length(x = group.levels) > 1
    components <- long
    if (has.total) {
      components <- long[long[["group"]] != "Total", , drop = FALSE]
      total <- long[long[["group"]] == "Total", , drop = FALSE]
    }
    p <- ggplot(
      data = components,
      mapping = aes(
        x = .data[["position"]], y = .data[["value"]], fill = .data[["group"]]
      )
    ) +
      geom_col(position = "stack", width = bin.size) +
      geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
      scale_fill_manual(values = colors, name = "Feature") +
      coord_cartesian(xlim = xlim, ylim = ylim) +
      theme_browser(axis.text.y = TRUE)
    if (has.total) {
      p <- p +
        geom_point(
          data = total,
          mapping = aes(
            x = .data[["position"]], y = .data[["value"]], shape = "Total"
          ),
          inherit.aes = FALSE,
          color = colors[["Total"]],
          size = 0.4
        ) +
        scale_shape_manual(values = c("Total" = 18), name = NULL) +
        guides(shape = guide_legend(override.aes = list(size = 2)))
    }
  } else {
    long[["group"]] <- factor(
      x = long[["group"]], levels = rev(x = group.levels)
    )
    p <- ggplot(
      data = long,
      mapping = aes(
        x = .data[["position"]], y = .data[["group"]], fill = .data[["value"]]
      )
    ) +
      geom_tile(width = bin.size) +
      scale_fill_gradient2(
        low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
        name = value.label
      ) +
      coord_cartesian(xlim = xlim) +
      theme_browser(axis.text.y = TRUE)
  }
  p <- p +
    xlab(label = paste0(chromosome, " position (bp)")) +
    ylab(label = y_label)
  if (!show.axis) {
    p <- p + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank()
    )
  }
  return(p)
}

#' Plot integration sites per cell
#'
#' Plots the presence/absence of Tn5 integration sites for each cell
#' within a genomic region.
#'
#' @param object A Seurat object
#' @param region A set of genomic coordinates to show. Can be a GRanges object,
#' a string encoding a genomic position, a gene name, or a vector of strings
#' describing the genomic coordinates or gene names to plot. If a gene name is
#' supplied, annotations must be present in the assay.
#' @param assay Name of assay to use
#' @param group.by Name of grouping variable to group cells by. If NULL, use the
#' current cell identities
#' @param idents List of cell identities to include in the plot. If NULL, use
#' all identities.
#' @param tile.size Size of the sliding window for per-cell fragment tile plot
#' @param tile.cells Number of cells to display fragment information for in tile
#' plot.
#' @param extend.upstream Number of bases to extend the region upstream.
#' @param extend.downstream Number of bases to extend the region downstream.
#' @param order.by Option for determining how cells are chosen from each group.
#' Options are "total" or "random". "total" will select the top cells based on
#' total number of fragments in the region, "random" will select randomly.
#' @param cells Which cells to plot. Default all cells
#'
#' @return Returns a [ggplot2::ggplot()] object
#' @importFrom SeuratObject DefaultAssay
#' @importFrom ggplot2 xlab
#' @importFrom Seqinfo seqnames
#'
#' @export
#' @concept visualization
#' @examples
#' \donttest{
#' fpath <- system.file("extdata", "fragments.tsv.gz", package = "Signac")
#' fragments <- CreateFragmentObject(
#'   path = fpath,
#'   cells = colnames(atac_small),
#'   validate.fragments = FALSE
#' )
#' Fragments(atac_small) <- fragments
#' TilePlot(object = atac_small, region = c("chr1:713500-714500"))
#' }
TilePlot <- function(
  object,
  region,
  tile.size = 100,
  tile.cells = 100,
  extend.upstream = 0,
  extend.downstream = 0,
  assay = NULL,
  cells = NULL,
  group.by = NULL,
  order.by = "total",
  idents = NULL
) {
  assay <- assay %||% DefaultAssay(object = object)
  if (!inherits(x = object[[assay]], what = "ChromatinAssay5")) {
    stop("Requested assay is not a ChromatinAssay5.")
  }
  region <- FindRegion(
    object = object,
    region = region,
    assay = assay,
    extend.upstream = extend.upstream,
    extend.downstream = extend.downstream
  )
  obj.groups <- GetGroups(
    object = object,
    group.by = group.by,
    idents = idents
  )
  # only compute integration sites for cells that can be shown
  cells <- cells %||% colnames(x = object[[assay]])
  cells <- intersect(x = cells, y = names(x = obj.groups))
  cells <- intersect(x = cells, y = colnames(x = object[[assay]]))
  if (length(x = cells) == 0) {
    stop("None of the requested cells are present in the chromatin assay")
  }
  cutmat <- CutMatrix(
    object = object,
    region = region,
    assay = assay,
    cells = cells
  )
  cutmat <- FillCutMatrix(
    cutmat = cutmat,
    cells = cells,
    region = region
  )
  colnames(cutmat) <- start(x = region):end(x = region)
  tile.df <- ComputeTile(
    cutmatrix = cutmat,
    groups = obj.groups,
    window = tile.size,
    n = tile.cells,
    order = order.by
  )
  tile.plot <- CreateTilePlot(
    df = tile.df,
    n = tile.cells,
    xlim = c(start(x = region), end(x = region))
  )
  tile.plot <- tile.plot +
    xlab(label = paste0(seqnames(x = region), " position (bp)"))
  return(tile.plot)
}

# Replace a missing cut matrix with an all-zero matrix
#
# CutMatrix returns NULL when no fragment file contains the chromosome of the
# region, so plots then show zero coverage rather than failing.
#
# @param cutmat Output of CutMatrix
# @param cells Cells in the rows of the cut matrix
# @param region A GRanges object containing a single region
# @return The cut matrix, or an all-zero sparse matrix if `cutmat` is NULL
#' @importFrom Matrix sparseMatrix
#' @importFrom IRanges width
FillCutMatrix <- function(cutmat, cells, region) {
  if (!is.null(x = cutmat)) {
    return(cutmat)
  }
  cutmat <- sparseMatrix(
    i = integer(length = 0L),
    j = integer(length = 0L),
    x = numeric(length = 0L),
    dims = c(length(x = cells), width(x = region)[[1]]),
    dimnames = list(cells, NULL)
  )
  return(cutmat)
}

# Create tile plot for a region, given a pre-computed cutmatrix
# this is designed for use inside the main CoveragePlot function,
# avoids re-computing the cut matrix
#
# @param cutmatrix A sparse matrix of Tn5 integration sites per cell
# @param groups A grouping vector describing the group that each cell belong to
# @param order Option for determining how cells are chosen from each group.
# Options are "total" or "random". "total" will select the top cells based on
# total number of fragments in the region, "random" will select randomly.
# @param n Number of cells to choose from each group
# @param window Size of sliding window. Integration events are summed within
# each window.
#
# @return Returns a ggplot2 object
#
#' @importFrom Matrix rowSums sparseMatrix
#' @importFrom utils head
ComputeTile <- function(
  cutmatrix,
  groups,
  window = 200,
  n = 100,
  order = "total"
) {
  order <- match.arg(arg = order, choices = c("total", "random"))
  # for each group, choose n cells
  totals <- rowSums(x = cutmatrix)
  # cells without a group are not shown
  groups <- groups[
    names(x = groups) %in% rownames(x = cutmatrix) & !is.na(x = groups)
  ]
  unique.groups <- unique(x = groups)
  cells.use <- vector(mode = "character")
  cell.idx <- vector(mode = "numeric")
  for (i in seq_along(along.with = unique.groups)) {
    group.cells <- names(x = groups)[groups == unique.groups[[i]]]
    if (order == "total") {
      tot.use <- totals[group.cells]
      cell.keep <- names(x = head(x = sort(x = tot.use, decreasing = TRUE), n))
    } else {
      cell.keep <- sample(
        x = group.cells, size = min(n, length(x = group.cells))
      )
    }
    cell.idx <- c(cell.idx, seq_along(along.with = cell.keep))
    cells.use <- c(cells.use, cell.keep)
  }
  names(x = cell.idx) <- cells.use
  cutmatrix <- cutmatrix[cells.use, , drop = FALSE]

  # sum integration sites in consecutive windows, dropping a trailing partial
  # window so that all tiles have the same width
  n.pos <- ncol(x = cutmatrix)
  window <- min(window, n.pos)
  n.bins <- n.pos %/% window
  pos.use <- seq_len(length.out = n.bins * window)
  bin.matrix <- sparseMatrix(
    i = pos.use,
    j = (pos.use - 1) %/% window + 1,
    x = 1,
    dims = c(n.pos, n.bins)
  )
  smoothed <- as.matrix(x = cutmatrix %*% bin.matrix)

  smoothed <- data.frame(
    bin = rep(x = seq_len(length.out = n.bins), each = length(x = cells.use)),
    name = rep(x = cells.use, times = n.bins),
    value = as.vector(x = smoothed)
  )
  smoothed$group <- groups[smoothed$name]
  smoothed$idx <- cell.idx[smoothed$name]
  # label each bin by its centre. Columns are genomic positions and bin k sums
  # columns (k - 1) * window + 1 to k * window
  smoothed$bin <- (smoothed$bin - 1) * window +
    as.numeric(x = colnames(x = cutmatrix)[[1]]) + (window - 1) / 2
  return(smoothed)
}

# Create a tile plot from the output of ComputeTile
#
# @param df Output of ComputeTile
# @param n Number of cells shown for each group
# @param xlim Genomic start and end of the plotted region
#' @importFrom ggplot2 ggplot aes geom_raster ylab scale_fill_gradient scale_y_reverse guides guide_legend geom_hline coord_cartesian
CreateTilePlot <- function(df, n, xlim) {
  # create plot
  p <- ggplot(
    data = df,
    aes(x = .data[["bin"]], y = .data[["idx"]], fill = .data[["value"]])
  ) +
    facet_wrap(
      facets = ~group,
      scales = "free_y",
      ncol = 1,
      strip.position = "left"
    ) +
    geom_raster() +
    theme_browser() +
    geom_hline(yintercept = c(0, n), linewidth = 0.1) +
    ylab(paste0("Fragments (", n, " cells)")) +
    scale_fill_gradient(low = "white", high = "darkred") +
    scale_y_reverse() +
    guides(fill = guide_legend(
      title = "Fragment\ncount",
      keywidth = 1 / 2, keyheight = 1
    )) +
    theme(
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8)
    )
  p <- p + coord_cartesian(xlim = xlim)
  return(p)
}

#' Genome browser theme
#'
#' Theme applied to panels in the [CoveragePlot()] function.
#'
#' @param ... Additional arguments
#' @param legend Display plot legend
#' @param axis.text.y Display y-axis text
#'
#' @importFrom ggplot2 theme theme_classic element_blank element_text
#' @export
#' @concept visualization
#' @examples
#' \donttest{
#' PeakPlot(atac_small, region = "chr1:710000-715000") + theme_browser()
#' }
theme_browser <- function(..., legend = TRUE, axis.text.y = FALSE) {
  browser.theme <- theme_classic() +
    theme(
      strip.background = element_blank(),
      strip.text.y.left = element_text(angle = 0)
    )
  if (!axis.text.y) {
    browser.theme <- browser.theme +
      theme(
        axis.text.y = element_blank()
      )
  }
  if (!legend) {
    browser.theme <- browser.theme +
      theme(
        legend.position = "none"
      )
  }
  return(browser.theme)
}

####################
### Not exported ###
####################

split_body <- function(df, width = 1000) {
  wd <- df$end - df$start
  if (wd < 1) {
    # no room for a one-base arrow in a body clipped to one base
    return(NULL)
  }
  nbreak <- wd / width
  if (nbreak > 1) {
    steps <- 0:(nbreak)
    starts <- (width * steps) + df$start
    starts <- starts[starts <= df$end]
  } else {
    starts <- df$end
  }
  # keep each one-base arrow within the (clipped) gene body, as an arrow past
  # the x-axis limit would be dropped
  starts <- unique(x = pmax(pmin(starts, df$end - 1), df$start))
  breaks <- data.frame(
    seqnames = df$seqnames[[1]],
    start = starts,
    end = starts + 1,
    strand = df$strand[[1]],
    tx_id = df$tx_id[[1]],
    gene_name = df$gene_name[[1]],
    gene_biotype = df$gene_biotype[[1]],
    plot_key = df$plot_key[[1]],
    type = "arrow"
  )
  return(breaks)
}

reformat_annotations <- function(
  annotation,
  start.pos,
  end.pos
) {
  total.width <- end.pos - start.pos
  tick.freq <- total.width / 8
  exons <- as.data.frame(x = annotation, row.names = NULL)
  # keep only the exons within the plotted region, clipping those that cross
  # its boundaries. The genes are selected by overlap with the region but all
  # their exons are returned, and exons outside the x-axis limits would
  # otherwise be dropped by ggplot2 with a warning
  exons <- exons[exons$end >= start.pos & exons$start <= end.pos, , drop = FALSE]
  exons$start <- pmax(exons$start, start.pos)
  exons$end <- pmin(exons$end, end.pos)
  annotation <- split(x = annotation, f = annotation$plot_key)
  annotation <- lapply(X = annotation, FUN = as.data.frame, row.names = NULL)

  # add gene total start / end
  gene_bodies <- list()
  for (i in seq_along(annotation)) {
    df <- data.frame(
      seqnames = annotation[[i]]$seqnames[[1]],
      start = min(annotation[[i]]$start),
      end = max(annotation[[i]]$end),
      strand = annotation[[i]]$strand[[1]],
      tx_id = annotation[[i]]$tx_id[[1]],
      gene_name = annotation[[i]]$gene_name[[1]],
      gene_biotype = annotation[[i]]$gene_biotype[[1]],
      plot_key = annotation[[i]]$plot_key[[1]],
      type = "body"
    )
    # trim any that extend beyond region
    df$start <- ifelse(
      test = df$start < start.pos,
      yes = start.pos,
      no = df$start
    )
    df$end <- ifelse(
      test = df$end > end.pos,
      yes = end.pos,
      no = df$end
    )
    breaks <- split_body(df = df, width = tick.freq)
    df <- rbind(df, breaks)
    gene_bodies[[i]] <- df
  }
  gene_bodies <- do.call(what = rbind, args = gene_bodies)

  # record if genes overlap
  overlap_idx <- record_overlapping(
    annotation = gene_bodies,
    min.gapwidth = 1000
  )
  gene_bodies$dodge <- overlap_idx[gene_bodies$plot_key]
  exons$dodge <- overlap_idx[exons$plot_key]

  label_df <- gene_bodies[gene_bodies$type == "body", ]
  label_df$width <- label_df$end - label_df$start
  label_df$position <- label_df$start + (label_df$width / 2)

  # genes without strand information get no direction arrows
  onplus <- gene_bodies[gene_bodies$strand == "+", ]
  onminus <- gene_bodies[gene_bodies$strand == "-", ]

  return(
    list(
      "labels" = label_df,
      "exons" = exons,
      "plus" = onplus,
      "minus" = onminus
    )
  )
}

#' @importFrom GenomicRanges makeGRangesFromDataFrame reduce
record_overlapping <- function(
  annotation,
  min.gapwidth = 1000
) {
  # convert back to granges
  annotation$strand <- "*"
  gr <- makeGRangesFromDataFrame(
    df = annotation[annotation$type == "body", ], keep.extra.columns = TRUE
  )
  # work out which ranges overlap
  collapsed <- reduce(
    x = gr, with.revmap = TRUE, min.gapwidth = min.gapwidth
  )$revmap
  idx <- seq_along(gr)
  for (i in seq_along(collapsed)) {
    mrg <- collapsed[[i]]
    for (j in seq_along(mrg)) {
      idx[[mrg[[j]]]] <- j
    }
  }
  names(x = idx) <- gr$plot_key
  return(idx)
}

# Round a positive number up to a number of significant digits
SignifCeiling <- function(x, digits = 2) {
  if (!is.finite(x = x) || x <= 0) {
    return(x)
  }
  magnitude <- 10^(floor(x = log10(x = x)) - digits + 1)
  # signif() guards against floating point error in the division
  return(ceiling(x = signif(x = x / magnitude, digits = 10)) * magnitude)
}

# Key used to group annotation ranges into the genes or transcripts drawn by
# AnnotationPlot. Genes use gene_id where available, because several loci can
# share a gene name, falling back to the gene name
AnnotationKey <- function(annotation, collapse_transcript = TRUE) {
  if (!collapse_transcript) {
    return(as.character(x = annotation$tx_id))
  }
  key <- as.character(x = annotation$gene_name)
  if (!is.null(x = annotation$gene_id)) {
    gene.id <- as.character(x = annotation$gene_id)
    key <- ifelse(test = is.na(x = gene.id), yes = key, no = gene.id)
  }
  return(key)
}

# Resolve the upstream and downstream flanks used by RegionHeatmap/RegionPlot
#
# @param object A named list of RegionMatrix outputs (see
# NameRegionMatrixList)
# @param upstream Requested upstream flank, or NULL to use the flank stored by
# RegionMatrix
# @param downstream Requested downstream flank, or NULL to use the flank
# stored by RegionMatrix
# @return A list with elements "upstream" and "downstream"
ResolveRegionFlanks <- function(object, upstream = NULL, downstream = NULL) {
  upstream.max <- vapply(
    X = object,
    FUN = function(x) as.numeric(x = x$parameters$upstream),
    FUN.VALUE = numeric(length = 1)
  )
  downstream.max <- vapply(
    X = object,
    FUN = function(x) as.numeric(x = x$parameters$downstream),
    FUN.VALUE = numeric(length = 1)
  )
  # when comparing several assays, default to the flanks that every matrix
  # covers
  upstream <- upstream %||% min(upstream.max)
  downstream <- downstream %||% min(downstream.max)
  for (flank in c("upstream", "downstream")) {
    value <- if (flank == "upstream") upstream else downstream
    stored <- if (flank == "upstream") upstream.max else downstream.max
    if (length(x = value) != 1 || !is.numeric(x = value) ||
          is.na(x = value) || value < 0) {
      stop(flank, " must be a single non-negative number or NULL")
    }
    if (any(value > stored)) {
      stop(
        "Requested ", flank, " (", value, " bp) is larger than the ", flank,
        " region stored by RegionMatrix (", min(stored), " bp). Set ", flank,
        " to NULL or a value no larger than ", min(stored),
        ", or re-run RegionMatrix with a larger ", flank, " value"
      )
    }
  }
  return(list(upstream = upstream, downstream = downstream))
}


# Check the links argument of CoveragePlot and MultiCoveragePlot
#
# @param links NULL, a logical value, or a character vector of link keys.
# FALSE gives NULL and TRUE gives the default key "linkpeaks".
CheckLinks <- function(links) {
  if (isFALSE(x = links)) {
    return(NULL)
  }
  if (isTRUE(x = links)) {
    return("linkpeaks")
  }
  if (!is.null(x = links) && !is.character(x = links)) {
    stop(
      "links must be NULL, TRUE, FALSE or a character vector of link keys",
      call. = FALSE
    )
  }
  return(links)
}

# Check the smoothing window for RegionHeatmap and RegionPlot
#
# @param window Number of bases summed into each bin
# @param upstream Number of bases plotted upstream of the region centre
# @param downstream Number of bases plotted downstream of the region centre
CheckRegionWindow <- function(window, upstream, downstream) {
  n.bases <- upstream + downstream + 1
  if (length(x = window) != 1 || !is.numeric(x = window) ||
        is.na(x = window) || window < 1 || window > n.bases) {
    stop(
      "window must be a single number between 1 and the number of bases ",
      "plotted (upstream + downstream + 1 = ", n.bases, ")"
    )
  }
  invisible(x = NULL)
}

# Order the groups shown by RegionHeatmap and RegionPlot
#
# @param groups Character vector of group names, one per data point
# @param group.order Order of groups to show. If NULL, groups are unchanged.
# Groups are only reordered when group.order names every group exactly once
# @return The groups, as a factor if they were reordered
OrderRegionGroups <- function(groups, group.order = NULL) {
  if (is.null(x = group.order)) {
    return(groups)
  }
  group.order <- as.character(x = group.order)
  unique.groups <- unique(x = as.character(x = groups))
  if (anyDuplicated(x = group.order) ||
        !setequal(x = group.order, y = unique.groups)) {
    warning(
      "group.order must contain each group exactly once (",
      paste(unique.groups, collapse = ", "),
      "). Groups will not be reordered",
      call. = FALSE
    )
    return(groups)
  }
  return(factor(x = groups, levels = group.order))
}

# Label a RegionMatrix result, or a list of them, by assay
#
# A single RegionMatrix() result is wrapped in a list. Unnamed elements are
# named by the assay stored in their parameters, falling back to "default"
# when no assay was recorded (for example, when RegionMatrix() was called on an
# assay rather than a Seurat object).
#
# @param object The output of RegionMatrix(), or a list of such outputs
# @return A named list of RegionMatrix() outputs
NameRegionMatrixList <- function(object) {
  if ("parameters" %in% names(x = object)) {
    object <- list(object)
  }
  list.names <- names(x = object) %||% rep("", length(x = object))
  stored <- vapply(
    X = object,
    FUN = function(x) x$parameters$assay %||% "default",
    FUN.VALUE = character(1)
  )
  unnamed <- is.na(x = list.names) | list.names == ""
  list.names[unnamed] <- stored[unnamed]
  names(x = object) <- make.unique(names = list.names)
  return(object)
}
