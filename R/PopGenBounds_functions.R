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

ggres = ggplot2::ggplot(freqs.long,ggplot2::aes(x=Allele,y=Subpopulation,fill=Frequency)) + ggplot2::geom_tile(color="black",size=0.25) +
  ggplot2::geom_text(ggplot2::aes(label=Frequency))+
  ggplot2::theme_bw() +
  ggplot2::scale_fill_gradientn(limits=c(0,1),colors=c("white","darkorange","darkmagenta"))+
  ggplot2::theme(
    #bold font for legend text
    legend.text=ggplot2::element_text(face="bold"),
    #set thickness of axis ticks
    axis.ticks=ggplot2::element_line(size=0.4),
    #remove plot background
    plot.background=ggplot2::element_blank(),
    #remove plot border
    panel.border=ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 90,vjust = 0.5,hjust=1)
  )

 return(ggres)
}
