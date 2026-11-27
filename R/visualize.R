#' Dot plot of pathway scores by group
#'
#' Median score of each pathway in each group of cells, adapted from
#' scMetabolism.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()].
#' @param pathway Character vector with the pathways to plot.
#' @param phenotype Name of the metadata column that defines the groups.
#' @param norm `"y"` rescales each pathway to 0-1 across groups, `"x"` each
#'   group across pathways, `"na"` plots the medians as they are, and `"both"`
#'   maps the per-group rescaling to colour and the per-pathway rescaling to
#'   dot size.
#' @param method Scoring method whose scores are plotted; the last one that
#'   was run if `NULL`.
#' @return A ggplot object.
#' @export DotPlot.metabolism
DotPlot.metabolism <- function(obj, pathway, phenotype, norm = "y", method = NULL){
  input.norm <- norm
  input.pathway <- pathway
  input.parameter <- phenotype
  metadata <- .cell_metadata(obj)
  metabolism.matrix <- metabolism_scores(obj, method)

  metadata[,input.parameter] <- as.character(metadata[,input.parameter])
  metabolism.matrix_sub <- t(metabolism.matrix[input.pathway, , drop = FALSE])

  if(norm !=  "both"){
      # arrange large table
      gg_table <- c()
      for (i in 1:length(input.pathway)){
        gg_table <- rbind(gg_table, cbind(metadata[,input.parameter], input.pathway[i], metabolism.matrix_sub[,i]))
      }
      gg_table <- data.frame(gg_table)

      # get median value
      gg_table_median <- c()
      input.group.x <- unique(as.character(gg_table[,1]))
      input.group.y <- unique(as.character(gg_table[,2]))

      for (x in 1:length(input.group.x)){
        for (y in 1:length(input.group.y)){
          gg_table_sub <- subset(gg_table, gg_table[,1] == input.group.x[x] & gg_table[,2] == input.group.y[y])
          gg_table_median <- rbind(gg_table_median, cbind(input.group.x[x], input.group.y[y], median(as.numeric(as.character(gg_table_sub[,3])))))

        }
      }
      gg_table_median <- data.frame(gg_table_median)
      gg_table_median[,3] <- as.numeric(as.character(gg_table_median[,3]))

      # normalize
      gg_table_median_norm <- c()
      input.group.x<-unique(as.character(gg_table[,1]))
      input.group.y<-unique(as.character(gg_table[,2]))


      range01 <- function(x){(x-min(x))/(max(x)-min(x))}

      if(input.norm == "y")
        for (y in 1:length(input.group.y)){
          gg_table_median_sub<-subset(gg_table_median, gg_table_median[,2] == input.group.y[y])
          norm_value<- range01(as.numeric(as.character(gg_table_median_sub[,3])))
          gg_table_median_sub[,3]<-norm_value
          gg_table_median_norm<-rbind(gg_table_median_norm, gg_table_median_sub)
        }

      if(input.norm == "x")
        for (x in 1:length(input.group.x)){
          gg_table_median_sub<-subset(gg_table_median, gg_table_median[,1] == input.group.x[x])
          norm_value<- range01(as.numeric(as.character(gg_table_median_sub[,3])))
          gg_table_median_sub[,3]<-norm_value
          gg_table_median_norm<-rbind(gg_table_median_norm, gg_table_median_sub)
        }

      if(input.norm == "na") gg_table_median_norm <- gg_table_median


      gg_table_median_norm <- data.frame(gg_table_median_norm)
      gg_table_median_norm[,3] <- as.numeric(as.character(gg_table_median_norm[,3]))
      gg_table_median_norm$X2 <- factor(gg_table_median_norm$X2,levels = rev(unique(gg_table_median_norm$X2)))


      pal <- wesanderson::wes_palette("Zissou1", 100, type = "continuous")

      ggplot(data = gg_table_median_norm, aes(x = gg_table_median_norm[,1], y = gg_table_median_norm[,2], color = gg_table_median_norm[,3])) +
        geom_point(data = gg_table_median_norm, aes(size = gg_table_median_norm[,3])) + #geom_line() +
        #theme_bw()+theme(aspect.ratio = 0.5, axis.text.x = element_text(angle = 45, hjust = 1)) +
        ylab("Metabolic Pathway")+ xlab(input.parameter)+
        theme_bw()+theme(axis.text.x = element_text(angle = 45, hjust = 1), #aspect.ratio = 1,
                         panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        scale_color_gradientn(colours = pal) +
        labs(color = "Value", size = "Value") +
        #facet_wrap(~tissueunique, ncol = 1) +
        #theme_bw()+theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        NULL
  # JLR: New whole alternative function depending on whether input.norm is the new mode "both" or not... 
  } else {
      input.pathway <- pathway
      input.parameter <- phenotype

      metadata <- .cell_metadata(obj)

      # Create a data frame for plotting
      gg_table <- expand.grid(Phenotype = unique(metadata[,input.parameter]), 
                              Pathway = input.pathway)
      gg_table$Value <- NA

      # Compute median values for each combination of phenotype and pathway
      for (i in seq_len(nrow(gg_table))){
        subset_data <- metabolism.matrix_sub[metadata[,input.parameter] == gg_table$Phenotype[i], 
                                             gg_table$Pathway[i]]
        gg_table$Value[i] <- median(subset_data, na.rm = TRUE)
      }

      # Normalize across pathways (for color)
      gg_table$norm_x <- ave(gg_table$Value, gg_table$Phenotype, 
                             FUN = function(x) (x - min(x, na.rm = TRUE)) / 
                                                  (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))

      # Normalize across phenotypes (for size)
      gg_table$norm_y <- ave(gg_table$Value, gg_table$Pathway, 
                             FUN = function(x) (x - min(x, na.rm = TRUE)) / 
                                                  (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))

      # Use wesanderson color palette
      pal <- wesanderson::wes_palette("Zissou1", 100, type = "continuous")

      gg_table$Pathway <- factor(gg_table$Pathway,levels = rev(unique(gg_table$Pathway)))

      # Create dot plot
      ggplot(data = gg_table, aes(x = .data$Phenotype, y = .data$Pathway, color = .data$norm_x, size = .data$norm_y)) +
        geom_point() +
        scale_color_gradientn(colours = pal, name = "norm_x") +
        scale_size_continuous(range = c(3, 8), name = "norm_y") +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        ylab("Metabolic Pathway") + xlab(input.parameter) +
        labs(color = "norm_x", size = "norm_y") +
        NULL
  }
}

#' Box plot of pathway scores by group
#'
#' Adapted from scMetabolism.
#'
#' @param obj Seurat object returned by [sc.compute.activity.score()].
#' @param pathway Character vector with the pathways to plot.
#' @param phenotype Name of the metadata column that defines the groups.
#' @param ncol Number of columns of the panel layout.
#' @param method Scoring method whose scores are plotted; the last one that
#'   was run if `NULL`.
#' @return A ggplot object.
#' @export BoxPlot.metabolism
BoxPlot.metabolism <- function(obj, pathway, phenotype, ncol = 1, method = NULL){
  input.pathway <- pathway
  input.parameter <- phenotype
  countexp.Seurat <- obj
  metadata <- .cell_metadata(countexp.Seurat)
  metabolism.matrix <- metabolism_scores(obj, method)

  metadata[,input.parameter] <- as.character(metadata[,input.parameter])
  metabolism.matrix_sub <- t(metabolism.matrix[input.pathway, , drop = FALSE])

  gg_table <- c()
  for (i in 1:length(input.pathway)){
    gg_table <- rbind(gg_table, cbind(metadata[,input.parameter], input.pathway[i], metabolism.matrix_sub[,i]))
  }
  gg_table <- data.frame(gg_table)
  gg_table[,3] <- as.numeric(as.character(gg_table[,3]))
  gg_table$X2 <- factor(gg_table$X2,levels = unique(gg_table$X2))

  pal <- wesanderson::wes_palette("Zissou1", 100, type = "continuous")
  ggplot(data = gg_table, aes(x = gg_table[,1], y = gg_table[,3], fill = gg_table[,1])) +
    geom_boxplot(outlier.shape = NA)+
    ylab("Metabolic Pathway")+
    xlab(input.parameter)+
    theme_bw()+theme(axis.text.x = element_text(angle = 45, hjust = 1), #aspect.ratio = 1,
                     panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
    #scale_color_gradientn(colours = pal) +
    facet_wrap(~gg_table[,2], ncol = ncol, scales = "free") +
    labs(fill = input.parameter) +
    #theme_bw()+theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    NULL
}
