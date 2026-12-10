#' Plots differentiation statistics along with the maximal and minimal values of the statistic
#'
#' @param FST Numerical vector of FST values for each locus
#' @param GpST Numerical vector of G prime ST values for each locus
#' @param D Numerical vector of D values for each locus
#' @param M Numerical vector of frequency of the most frequent allele for each locus
#' @param K Number of subpopulations
#'
#' @return A ggplot object
#' @export
#'
#' @examples
#' library(dplyr)
#' freqs_locus1 <- matrix(c(1,0.5,0,0.5),nrow=2)
#' freqs_locus2 <- matrix(c(1,0.8,0,0.2),nrow=2)
#' freqs_locus3 <- matrix(c(1,0.2,0,0.8),nrow=2)
#' data  <- rbind(Diff(freqs_locus1),Diff(freqs_locus2),Diff(freqs_locus2))
#' ggbounds(M=data %>% filter(statistic=="M") %>% pull(value),
#'          FST=data %>% filter(statistic=="FST") %>% pull(value))
ggbounds = function(M,FST,GpST=NULL,D=NULL,K=2){
  nudge = (mean(M,na.rm=T)<0.5)*0.16-(mean(M,na.rm=T)>=0.5)*0.25
  MFtmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                        FST= Fup(K,seq(0.001,1-0.001,0.001)) )
  MGptmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                        GpST= Gpup(K,seq(0.001,1-0.001,0.001)) )
  MDtmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                        D= Dup(K,seq(0.001,1-0.001,0.001)) )
  plotFST <- ggplot2::ggplot(dplyr::tibble(M=M,FST=FST),ggplot2::aes(x=M,y=FST)) + ggpointdensity::geom_pointdensity() +
    ggplot2::geom_line(data=MFtmp,ggplot2::aes(x=M,y=FST)) + ggplot2::xlab(expression(italic(M))) +
    ggplot2::geom_point(data=dplyr::tibble(M=mean(M,na.rm=T),FST=mean(FST,na.rm=T)),col="red",
               pch=16,size=3,stroke=2) +
    ggplot2::geom_segment(data=dplyr::tibble(M=mean(M,na.rm=T),FST=mean(FST,na.rm=T)),
                          ggplot2::aes(x=M,xend=M,y=0,yend=Fup(K,M)), col="red",size=1 ) +
    ggplot2::geom_label(data=dplyr::tibble(M=mean(M,na.rm=T),FST=mean(FST,na.rm=T)),
                        ggplot2::aes(x=M,y=FST,
                   label= paste0("mean norm FST=", format(FST,digits=2)," (",
                                 format(mean(FST,na.rm=T)/Fup(K,mean(M,na.rm=T))*100,digits=2),"% of range)" )),
               nudge_x = nudge,nudge_y=0.07,col="red") +
    ggplot2::ylab(expression(italic(F[ST]))) +
    ggplot2::coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand = F) +
    ggplot2::theme_bw()

  if(!is.null(GpST)){
    plotGpST <- ggplot2::ggplot(dplyr::tibble(M=M,GpST=GpST),ggplot2::aes(x=M,y=GpST)) + ggpointdensity::geom_pointdensity() +
      ggplot2::geom_line(data=MGptmp,ggplot2::aes(x=M,y=GpST)) + ggplot2::xlab(expression(italic(M))) +
    ggplot2::geom_point(data=dplyr::tibble(M=mean(M, na.rm=T),GpST=mean(GpST,na.rm=T)),col="red",
                        pch=16,size=3,stroke=2) +
    ggplot2::geom_segment(data=dplyr::tibble(M=mean(M,na.rm=T),GpST=mean(GpST,na.rm=T)),
                          ggplot2::aes(x=M,xend=M,y=0,yend=Gpup(K,M)), col="red",size=1 ) +
    ggplot2::geom_label(data=dplyr::tibble(M=mean(M,na.rm=T),GpST=mean(GpST,na.rm=T)),
                        ggplot2::aes(x=M,y=GpST,
                                     label= paste0("mean GpST=", format(GpST,digits=2)," (",
                                                   format(mean(GpST,na.rm=T)/Gpup(K,mean(M,na.rm=T))*100,digits=2),"% of range)" )),
                        nudge_x = nudge,nudge_y=0.07,col="red") +
    ggplot2::ylab(expression(italic(G[ST]))) +
    ggplot2::coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand = F) +
    ggplot2::theme_bw()
  }else{plotGpST = NULL}

  if(!is.null(D)){
  plotD <- ggplot2::ggplot(dplyr::tibble(M=M,D=D),ggplot2::aes(x=M,y=D)) + ggpointdensity::geom_pointdensity() +
    ggplot2::geom_line(data=MDtmp,ggplot2::aes(x=M,y=D)) + ggplot2::xlab(expression(italic(M))) +
    ggplot2::geom_point(data=dplyr::tibble(M=mean(M,na.rm=T),D=mean(D,na.rm=T)),col="red",
                        pch=16,size=3,stroke=2) +
    ggplot2::geom_segment(data=dplyr::tibble(M=mean(M,na.rm=T),D=mean(D,na.rm=T)),
                          ggplot2::aes(x=M,xend=M,y=0,yend=Dup(K,M)), col="red",size=1 ) +
    ggplot2::geom_label(data=dplyr::tibble(M=mean(M,na.rm=T),D=mean(D,na.rm=T)),
                        ggplot2::aes(x=M,y=D,
                                     label= paste0("mean D=", format(D,digits=2)," (",
                                                   format(mean(D,na.rm=T)/Dup(K,mean(M,na.rm=T))*100,digits=2),"% of range)" )),
                        nudge_x = nudge,nudge_y=0.07,col="red") +
    ggplot2::ylab(expression(italic(D))) +
    ggplot2::coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand = F) +
    ggplot2::theme_bw()
  }else{plotD=NULL}

  if(length(M)>2) plot <- plot + ggplot2::scale_color_viridis_b()
  return(list(plotFST,plotGpST,plotD) )
}

#' Plots differentiation statistics normalized by their maximal values at corresponding M
#'
#' @inheritParams ggbounds_raw
#' @returns A list of ggplot objects
#' @export
#'
#' @examples
#' library(dplyr)
#' freqs_locus1 <- matrix(c(1,0.5,0,0.5),nrow=2)
#' freqs_locus2 <- matrix(c(1,0.8,0,0.2),nrow=2)
#' freqs_locus3 <- matrix(c(1,0.2,0,0.8),nrow=2)
#' data  <- rbind(Diff(freqs_locus1),Diff(freqs_locus2),Diff(freqs_locus2))
#' ggbounds_norm(M=data %>% filter(statistic=="M") %>% pull(value),
#'               FST=data %>% filter(statistic=="FST") %>% pull(value))
ggbounds_norm = function(M,FST,GpST=NULL,D=NULL,K=2, mean_point_size = 2, mean_linewidth = 0.8, show_colorbar=FALSE){
  MFtmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                        FST= Fup(K,seq(0.001,1-0.001,0.001)) )
  MGptmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                         GpST= Gpup(K,seq(0.001,1-0.001,0.001)) )
  MDtmp = dplyr::tibble(M= seq(0.001,1-0.001,0.001),
                        D= Dup(K,seq(0.001,1-0.001,0.001)) )
  # compute normalised FST
  FST_norm <- FST / sapply(M, function(m) Fup(K, m))
  MF_ST_tib <- dplyr::tibble(M=M,FST_n=FST_norm)

  mean_M <- mean(M, na.rm = TRUE)
  mean_FST_n <- mean(FST_norm, na.rm=T)

  nudge = (mean_FST_n<0.65)*0.16-(mean_FST_n>=0.65)*0.16


  plotFST_norm <-
     ggplot(MF_ST_tib,  aes(x = M, y = FST_n, color = after_stat(density / max(density)))) +
     ggpointdensity::geom_pointdensity(size = .8) +
     labs(color = "relative\ndensity") +
     scale_color_viridis_c() +
     geom_segment(data = dplyr::tibble(M = mean_M, FST = mean_FST_n),
                  aes(x = M, xend = M, y = 0, yend = 1),
                  inherit.aes = FALSE,
                  col = "red", linewidth = mean_linewidth, linetype = "dashed") +
     geom_point(data=dplyr::tibble(M=mean_M,FST_n=mean_FST_n),
                aes(x = M, y = FST_n),
                inherit.aes = FALSE,
                col="red", pch=16,size=mean_point_size,stroke=2) +
     geom_label(data=dplyr::tibble(M=mean_M, FST_n=mean_FST_n),
                aes(x=M,y=FST_n,
                label = deparse(bquote(bar(italic(F))[ST] == .(format(mean_FST_n, digits = 2))))
                ),
                parse=TRUE,
                inherit.aes = FALSE,
                nudge_x = 0,
                nudge_y = nudge,
                col="red",
                size=3.5) +
     coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = F) +
     xlab(expression(bolditalic(M))) +
     ylab(expression(bolditalic(F[ST]^norm))) +
     theme_bw()

  if(!is.null(GpST)){
    GST_norm <- GpST / sapply(M, function(m) Gpup(K, m))
    MG_ST_tib <- dplyr::tibble(M=M,GST_n=GST_norm)
    mean_GST_n <- mean(GST_norm, na.rm=T)

    plotGpST_norm <-
       ggplot(MG_ST_tib,  aes(x = M, y = GST_n, color = after_stat(density / max(density)))) +
       ggpointdensity::geom_pointdensity(size = .8) +
       labs(color = "relative\ndensity") +
       scale_color_viridis_c() +
       geom_segment(data = dplyr::tibble(M = mean_M, GST_n = mean_GST_n),
                    aes(x = M, xend = M, y = 0, yend = 1),
                    inherit.aes = FALSE,
                    col = "red", linewidth = mean_linewidth, linetype = "dashed") +
       geom_point(data=dplyr::tibble(M=mean_M,GST_n=mean_GST_n),
                  aes(x = M, y = GST_n),
                  inherit.aes = FALSE,
                  col="red", pch=16,size=mean_point_size,stroke=2) +
       geom_label(data=dplyr::tibble(M=mean_M,GST_n=mean_GST_n),
                  aes(x=M,y=GST_n,
                      label = deparse(bquote(bar(italic(G*"'"))[ST] == .(format(mean_GST_n, digits = 2)))),
                  ),
                  parse = TRUE,
                  inherit.aes = FALSE,
                  nudge_x = 0,
                  nudge_y = nudge,
                  col="red",
                  size=3.5) +
       coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = F) +
       xlab(expression(bolditalic(M))) +
       ylab(expression(bolditalic(G*minute[ST]^norm))) +
       theme_bw()
  }
  else{
    plotGpST_norm = NULL
  }

  if(!is.null(D)){
    D_norm <- D / sapply(M, function(m) Dup(K, m))
    MD_tib <- dplyr::tibble(M=M,D_n=D_norm)
    mean_D_n <- mean(D_norm, na.rm=T)

    plotD_norm <-
       ggplot(MD_tib,  aes(x = M, y = D_n, color = after_stat(density / max(density)))) +
       ggpointdensity::geom_pointdensity(size = .8) +
       labs(color = "relative\ndensity") +
       scale_color_viridis_c() +
       geom_segment(data = dplyr::tibble(M = mean_M, D_n = mean_D_n),
                    aes(x = M, xend = M, y = 0, yend = 1),
                    inherit.aes = FALSE,
                    col = "red", linewidth = mean_linewidth, linetype = "dashed") +
       geom_point(data=dplyr::tibble(M=mean_M,D_n=mean_D_n),
                  aes(x = M, y = D_n),  # add this line
                  inherit.aes = FALSE,
                  col="red", pch=16,size=mean_point_size,stroke=2) +
       geom_label(data=dplyr::tibble(M=mean_M,D_n=mean_D_n),
                  aes(x=M,y=D_n,
                      label = deparse(bquote(bar(italic(D)) == .(format(mean_D_n, digits = 2)))),
                  ),
                  parse = TRUE,
                  inherit.aes = FALSE,
                  nudge_x = 0,
                  nudge_y = nudge,
                  col="red",
                  size=3.5) +
       coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = F) +
       xlab(expression(bolditalic(M))) +
       ylab(expression(bolditalic(D^norm))) +
       theme_bw()
  }
  else{
    plotD_norm=NULL
  }

  if(!show_colorbar){
    plotFST_norm <- plotFST_norm + guides(color = "none")
    plotGpST_norm <- plotGpST_norm + guides(color = "none")
    plotD_norm <- plotD_norm + guides(color = "none")
  }

  #if(length(M)>2) plot <- plot +  scale_color_viridis_b()
  return(list(plotFST_norm,plotGpST_norm,plotD_norm) )
}


#' Plot differentiation statistics values and their bounds (first column)
#' and the normalized values of statistics (second column)
#'
#'@inheritParams ggbounds_raw
#'
#' @returns A list of ggplot objects
#' @export
#'
#' @examples
#' library(dplyr)
#' freqs_locus1 <- matrix(c(1,0.5,0,0.5),nrow=2)
#' freqs_locus2 <- matrix(c(1,0.8,0,0.2),nrow=2)
#' freqs_locus3 <- matrix(c(1,0.2,0,0.8),nrow=2)
#' data  <- rbind(Diff(freqs_locus1),Diff(freqs_locus2),Diff(freqs_locus2))
#' ggbounds_new(M=data %>% filter(statistic=="M") %>% pull(value),
#'              FST=data %>% filter(statistic=="FST") %>% pull(value))
ggbounds_new <- function(M,FST,GpST=NULL,D=NULL,K=2){
  gg1 <- ggbounds_raw(M, FST, GpST, D, K)
  gg2 <- ggbounds_norm(M, FST, GpST, D, K)
  return(list(gg1, gg2))
}
