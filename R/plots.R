#' Plot differentiation statistics against M with their upper bounds
#'
#' Plots per-locus values of \eqn{F_{ST}}, \eqn{G'_{ST}} and \eqn{D} against
#' \eqn{M}, the mean frequency of the most frequent allele, together with the
#' upper bound of each statistic for `K` populations. Dashed red lines and a
#' red point mark the means over loci. Optionally, confidence intervals of the
#' means are drawn, either as shaded bands or as crossed error bars.
#'
#' @param M Numeric vector of \eqn{M} values, one per locus.
#' @param FST Numeric vector of \eqn{F_{ST}} values, one per locus.
#' @param GpST Optional numeric vector of \eqn{G'_{ST}} values.
#' @param D Optional numeric vector of Jost's \eqn{D} values.
#' @param K Number of populations.
#' @param normalize Logical; if `TRUE`, plot each statistic divided by its
#'   upper bound at the locus's \eqn{M} (normalised statistics, between 0 and 1)
#'   instead of the raw values. The bound curve is then the top edge of the plot.
#' @param show_colorbar Logical; if `TRUE`, show the colour bar for the
#'   relative point density (only used when `density_colors = TRUE`).
#' @param density_colors Logical; if `TRUE` (default), colour points by
#'   relative point density, otherwise draw all points in `point_color`.
#' @param relative_density Logical; if `TRUE` (default), colour points by
#'   density relative to the maximum (0-1, with a viridis scale). If `FALSE`,
#'   colour by the raw density and set no colour scale, so that a common scale
#'   can be added to several plots.
#' @param density_limits Optional limits of the density colour scale, e.g. `c(0, 1)`; `NULL` (default) uses the data range.
#' @param mean_point_size Size of the red point marking the mean.
#' @param mean_label Logical; if `TRUE`, add a red label with the mean value
#'   (e.g. \eqn{\bar{F}_{ST} = 0.34}) next to the mean point. Default: `TRUE`
#'   for normalised plots, `FALSE` otherwise.
#' @param point_color Colour of the points when `density_colors = FALSE`.
#' @param ci Optional data frame with columns `statistic`, `value_lower` and
#'   `value_upper`, e.g. the `mean` element of [boot_stat()]. If `NULL`
#'   (default), no intervals are drawn.
#' @param mean_style How to mark the mean: `"crosshair"` (default; dashed red
#'   lines through the mean, across the whole plot) or `"bound"` (solid red
#'   segment from 0 to the upper bound at the mean of \eqn{M}).
#' @param mean_linetype Line type of the red segment when `mean_style = "bound"`,
#'   e.g. `"solid"` (default), `"dashed"` or `"dotted"`.
#' @param mean_linewidth Width of the segment marking the mean of M (default 0.6),
#'   drawn up to the boundary. Ignored when `mean_style = "crosshair"`.
#'   Default is 0.6.
#' @param ci_style How to draw the intervals: `"bands"` (shaded bands across
#'   the plot) or `"cross"` (crossed error bars centred on the intervals).
#' @param ci_color Colour of the error bars when `ci_style = "cross"`.
#' @param ci_linewidth Line width of the error bars when `ci_style = "cross"`.
#' @param ci_cap Width of the caps at the ends of the error bars when
#'   `ci_style = "cross"`, in axis units (axes range from 0 to 1, so `0.05`
#'   gives caps 5\% of the axis wide). For the horizontal bar (interval of
#'   \eqn{M}), it sets the cap height. Use `0` for bars without caps.
#' @param ci_alpha Transparency of the confidence bands when `ci_style = "bands"`,
#'   between 0 (invisible) and 1 (opaque).
#' @param ci_names Named character vector giving, for `M`, `FST`, `GpST` and
#'   `D`, the label used for that quantity in the `statistic` column of `ci`.
#'   `NULL` (default) uses the labels of [boot_stat()] and [boot_ccf()]:
#'   `"M"`, `"FST"`, `"G'ST"`, `"D"`, or with `normalize = TRUE`
#'   `"M"`, `"FST_norm"`, `"G'ST_norm"`, `"D_norm"`.
#' @return A list of three ggplot objects (\eqn{F_{ST}}, \eqn{G'_{ST}}, \eqn{D});
#'   an element is `NULL` if the corresponding statistic was not supplied.
#' @import ggplot2
#' @export
ggbounds <- function(M, FST, GpST = NULL, D = NULL, K = 2, normalize = FALSE, show_colorbar = FALSE,
                         density_colors = TRUE, relative_density = TRUE, density_limits = NULL,
                         point_color = "grey30", ci = NULL, mean_style = c("crosshair", "bound"),
                         mean_linetype = "solid", mean_linewidth = 0.6, mean_point_size = 2,
                         mean_label = normalize,
                         ci_style = c("bands", "cross"),
                         ci_color = "black", ci_linewidth = 1.5, ci_cap = 0.05, ci_alpha = 0.15,
                         ci_names = NULL) {
  ci_style <- match.arg(ci_style)
  mean_style <- match.arg(mean_style)
  if (is.null(ci_names))
    ci_names <- if (normalize) c(M = "M", FST = "FST_norm", GpST = "G'ST_norm", D = "D_norm")
                else           c(M = "M", FST = "FST",      GpST = "G'ST",      D = "D")

  M_grid <- seq(0.001, 0.999, 0.001)
  mean_M <- mean(M, na.rm = TRUE)

  # ---- helpers ----------------------------------------------------

  # one row of ci for a given quantity ("M", "FST", "GpST" or "D")
  ci_row <- function(stat) {
    r <- ci[ci$statistic == ci_names[[stat]], ]
    if (nrow(r) != 1) warning("Expected one row in 'ci' for '", ci_names[[stat]], "'; check ci_names.")
    r
  }

  # per-locus points: coloured by density, or in a single colour
  point_layers <- function() {
    if (!density_colors) return(list(geom_point(size = 1.6, col = point_color)))
    colour_aes <- if (relative_density) aes(color = after_stat(density / max(density)))
                  else aes(color = after_stat(density))
    list(ggpointdensity::geom_pointdensity(colour_aes, size = 1.4),
         labs(color = if (relative_density) "relative\ndensity" else "density"),
         scale_color_viridis_c(limits = density_limits, oob = scales::squish))
  }

  # lines marking the mean: dashed crosshair, or solid segment from 0 to the bound at mean M
  mean_lines <- function(mean_y, bound_fun) {
    if (mean_style == "crosshair") {
      list(annotate("segment", x = mean_M, xend = mean_M, y = 0, yend = 1,
                    col = "red", linewidth = 0.4, linetype = "dashed"),
           annotate("segment", x = 0, xend = 1, y = mean_y, yend = mean_y,
                    col = "red", linewidth = 0.4, linetype = "dashed"))
    } else {
      list(annotate("segment", x = mean_M, xend = mean_M, y = 0,
                    yend = if (normalize) 1 else bound_fun(K, mean_M),
                    col = "red", linewidth = mean_linewidth, linetype = mean_linetype))
    }
  }

  # red label with the mean value, above the mean point (below it if the mean is high)
  mean_text <- function(mean_y, stat) {
    if (!mean_label) return(NULL)
    sym <- list(FST  = quote(bar(italic(F))[ST]),
                GpST = quote(bar(italic(G*"'"))[ST]),
                D    = quote(bar(italic(D))))[[stat]]
    annotate("label", x = mean_M, y = mean_y + if (mean_y < 0.65) 0.16 else -0.16,
             label = deparse(bquote(.(sym) == .(format(mean_y, digits = 2)))),
             parse = TRUE, col = "red", size = 3.5)
  }

  # CI as shaded bands (drawn first, behind everything)
  ci_bands <- function(stat) {
    if (is.null(ci) || ci_style != "bands") return(NULL)
    m <- ci_row("M"); s <- ci_row(stat)
    list(annotate("rect", xmin = m$value_lower, xmax = m$value_upper, ymin = 0, ymax = 1,
                  fill = "red", alpha = ci_alpha),
         annotate("rect", xmin = 0, xmax = 1, ymin = s$value_lower, ymax = s$value_upper,
                  fill = "red", alpha = ci_alpha))
  }

  # CI as crossed error bars, centred on the middle of the intervals (drawn on top)
  ci_cross <- function(stat) {
    if (is.null(ci) || ci_style != "cross") return(NULL)
    m <- ci_row("M"); s <- ci_row(stat)
    mid_x <- (m$value_lower + m$value_upper) / 2
    mid_y <- (s$value_lower + s$value_upper) / 2
    bars <- list(geom_errorbar(data = data.frame(x = mid_x, ymin = s$value_lower, ymax = s$value_upper),
                               aes(x = x, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
                               width = ci_cap, linewidth = ci_linewidth, col = ci_color))
    if (m$value_upper > m$value_lower)                      # horizontal bar only if M has an interval
      bars <- c(bars, list(geom_errorbar(data = data.frame(y = mid_y, xmin = m$value_lower, xmax = m$value_upper),
                                         aes(y = y, xmin = xmin, xmax = xmax), inherit.aes = FALSE,
                                         width = ci_cap, linewidth = ci_linewidth, col = ci_color,
                                         orientation = "y")))
    bars
  }

  # one plot: statistic y against M, with its bound function and axis label
  make_plot <- function(y, stat, bound_fun, y_label) {
    if (normalize) y <- y / bound_fun(K, M)   # each locus relative to its bound at its own M
    mean_y <- if (is.null(ci)) mean(y, na.rm = TRUE) else ci_row(stat)$value
    p <- ggplot(data.frame(M = M, y = y), aes(x = M, y = y)) +
      point_layers() +
      (if (!normalize) geom_line(data = data.frame(M = M_grid, y = bound_fun(K, M_grid)),
                                 aes(x = M, y = y), inherit.aes = FALSE)) +   # normalised: bound is y = 1
      ci_bands(stat) +
      mean_lines(mean_y, bound_fun) +
      ci_cross(stat) +
      annotate("point", x = mean_M, y = mean_y, col = "red", size = mean_point_size) +
      mean_text(mean_y, stat) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      xlab(expression(bolditalic(M))) +
      ylab(y_label) +
      theme_bw()
    if (!show_colorbar) p <- p + guides(color = "none")
    p
  }

  # ---- plots ------------------------------------------------------
  lab <- function(raw, norm) if (normalize) norm else raw
  plotFST  <- make_plot(FST, "FST", Fup,
                        lab(expression(bolditalic(F[ST])), expression(bolditalic(F[ST]^norm))))
  plotGpST <- if (!is.null(GpST)) make_plot(GpST, "GpST", Gpup,
                        lab(expression(bolditalic(G*minute[ST])), expression(bolditalic(G*minute[ST]^norm)))) else NULL
  plotD    <- if (!is.null(D))    make_plot(D, "D", Dup,
                        lab(expression(bolditalic(D)), expression(bolditalic(D^norm)))) else NULL

  list(plotFST, plotGpST, plotD)
}


#' Plots differentiation statistics along with the maximal and minimal values of the statistic
#'
#' @param freqs a matrix of allele frequency
#'
#' @return A ggplot object
#' @importFrom magrittr "%>%"
#' @export
#'
#' @examples
#' popa = matrix(c(0.3,0.3,0.3,0.1,rep(0,4*5),
#'   rep(0,4),0.3,0.3,0.3,0.1,rep(0,4*4),
#'   rep(0,4*2),0.3,0.3,0.3,0.1,rep(0,4*3),
#'   rep(0,4*3),0.3,0.3,0.3,0.1,rep(0,4*2),
#'   rep(0,4*4),0.3,0.3,0.3,0.1,rep(0,4),
#'   rep(0,4*5),0.3,0.3,0.3,0.1),ncol=24,byrow = TRUE)
#' ggfreqtable(popa)
#'
#' @importFrom rlang .data
ggfreqtable = function(freqs){
  freqs.tmp = freqs
  if(is.null(colnames(freqs)) ) colnames(freqs.tmp) = paste0(1:ncol(freqs.tmp))
  if(is.null(rownames(freqs)) ) rownames(freqs.tmp) = paste0(1:nrow(freqs.tmp))

  freqs.long = dplyr::bind_cols("Subpopulation"=rownames(freqs.tmp),dplyr::as_tibble(freqs.tmp)) %>%
    tidyr::pivot_longer(-"Subpopulation",names_to = "Allele",values_to = "Frequency")

  freqs.long$Allele = factor(freqs.long$Allele,levels=unique(freqs.long$Allele))
  freqs.long$Subpopulation = factor(freqs.long$Subpopulation,levels=rev(unique(freqs.long$Subpopulation)) )

  freqs.long$Frequency = as.numeric(format(freqs.long$Frequency,digits=2))

ggres = ggplot2::ggplot(freqs.long,ggplot2::aes(x=Allele,y=Subpopulation,fill=Frequency)) + ggplot2::geom_tile(color="black",linewidth=0.25) +
  ggplot2::geom_text(ggplot2::aes(label=Frequency))+
  ggplot2::theme_bw() +
  ggplot2::scale_fill_gradientn(limits=c(0,1),colors=c("white","darkorange","darkmagenta"))+
  ggplot2::theme(
    #bold font for legend text
    legend.text=ggplot2::element_text(face="bold"),
    #set thickness of axis ticks
    axis.ticks=ggplot2::element_line(linewidth=0.4),
    #remove plot background
    plot.background=ggplot2::element_blank(),
    #remove plot border
    panel.border=ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 90,vjust = 0.5,hjust=1)
  )

 return(ggres)
}
