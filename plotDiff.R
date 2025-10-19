# input <- "/ifs1/User/yangbinVM/01.Project/songxiuling/21.MicroPipelineRenew/liuyijie/merge.species.filter.txt"
# group_data <- "/ifs1/User/yangbinVM/01.Project/songxiuling/22.zhongri.liuyijie/03.group/03.Clinical_improvement_within_28d/Clinical_improvement_within_28d.condition.txt"
# diff_file <- "/ifs1/User/yangbinVM/01.Project/songxiuling/21.MicroPipelineRenew/liuyijie/new/05.LEfSe/Improved-28d_vs_Control.result.txt"


args <- commandArgs(trailingOnly=TRUE)
library(stringi)
library(stringr)library(ggsci)
library(ggplot2)
library(pheatmap)
library(psych)
library(reshape2)

input <- "merge.species.csv"
group_data <- "DNAnewgroup.txt"
diff_file <- "lefse"

otu <- read.csv(input, row.names = 1, header=T, stringsAsFactors = FALSE, check.names = FALSE)
info <- read.table(group_data,header = F,stringsAsFactors = F,sep = "\t",quote = "")
info$V1 <- as.character(info$V1)

rownames(info)<- info$V1

if(grepl("All",diff_file)){
  group <- unique(info$V2)
}else{
  
  group <- unlist(strsplit(gsub(".result.txt","",diff_file),"_vs_"))
  
}

opts<- list()
opts$group <- unique(info$V2)
opts$colors <- pal_npg("nrc")(length(opts$group))
names(opts$colors)<- opts$group

otu <- otu[,info$V1]
otu_relab <- apply(otu,2,function(x)x/sum(x))
otu_relab[is.nan(otu_relab)]<- 0



res<- read.table(diff_file,header = F,stringsAsFactors = F,sep = "\t",quote = "",fill=T)
rownames(res) <- rownames(otu)
res <- na.omit(res)
dim(res)
head(res)
colnames(res) <- c("Names","Log_value","group","scores","P_value")
res$Names <- rownames(res)
res <- res[order(res$scores,decreasing = T),]

if(nrow(res)>0){
  name <- gsub(".result.txt",".Lefse.diff.result.xls",diff_file)
  write.table(res,name,sep="\t",quote = F,row.names = F,col.names = T)
}

# matrix1 <- 
if(grepl("All",diff_file)){
  if(nrow(res)>30){
    matrix <- c()
    for(i in 1:length(group)){
      m1 <- res[res$group==group[i],][1:min(nrow(res[res$group==group[i],]),10),]
      matrix <- rbind(matrix,m1)
      matrix <- na.omit(matrix)
      
    }
    matrix <- as.data.frame(matrix)
  }else{
    matrix <- res
    matrix <- matrix[order(matrix$group,decreasing = T),]
    
    # matrix$scores[which(matrix$group==group[2])]<- (-matrix$scores[which(matrix$group==group[2])])
  }
}else{
  if(nrow(res)>30){
    m1 <- res[res$group==group[1],][1:min(nrow(res[res$group==group[1],]),15),]
    m2 <- res[res$group==group[2],][1:min(nrow(res[res$group==group[2],]),15),]
    m2$scores <- -m2$scores
    m2 <- m2[order(m2$scores,decreasing = T),]
    matrix <- rbind(m1,m2)
    matrix <- na.omit(matrix)
    
  }else{
    matrix <- res
    matrix$scores[which(matrix$group==group[2])]<- (-matrix$scores[which(matrix$group==group[2])])
    matrix <- matrix[order(matrix$scores,decreasing = T),]
  }
  
}



if(nrow(matrix)==1){
  boxmatrix <- otu_relab[intersect(rownames(otu_relab),matrix$Names),info$V1[which(info$V2%in%group)]]
  # boxmatrix <-cbind(boxmatrix,info[names(boxmatrix),"V2"])
  boxmatrix <- as.data.frame(t(boxmatrix))
  rownames(boxmatrix)<- matrix$Names
  scMatrix <- cbind(matrix,boxmatrix)
  dim(scMatrix)
  head(scMatrix)
  
  # name <- gsub(".result.txt",".Lefse.diff.relabTable.xls",diff_file)
  # write.table(scMatrix,name,sep="\t",quote = F,row.names = F,col.names = T)
  
}else{
  boxmatrix <- otu_relab[matrix$Names,info$V1[which(info$V2%in%group)]]
  # boxmatrix <-cbind(boxmatrix,info[names(boxmatrix),"V2"])
  boxmatrix <- as.data.frame(boxmatrix)
  # rownames(boxmatrix)<- res$Names
  scMatrix <- cbind(matrix,boxmatrix)
  dim(scMatrix)
  head(scMatrix)
  
  # name <- gsub(".result.txt",".Lefse.diff.relabTable.xls",diff_file)
  # write.table(scMatrix,name,sep="\t",quote = F,row.names = F,col.names = T)
}


resBarplot <- function(matrix){
  matrix$group <- factor(matrix$group,levels=group)
    mycolor <- opts$colors[group]
    matrix$Names <- factor(matrix$Names,levels = rev(matrix$Names))
    # plt <- ggplot(matrix, aes(reorder(Names, scores), scores,fill=group)) +
    plt <- ggplot(matrix, aes(Names, scores,fill=group)) +
      
      ylab("LDA SCORE (log 10)") +
      xlab("")+
      theme(
        # legend.position="none",
        plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
        axis.text.x = element_text(size = 14,colour="black"),
        axis.text.y = element_text(size = 14,colour="black"),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        #axis.ticks = element_blank(),
        plot.title = element_text(hjust = 1, vjust=1),
        #panel.background = element_rect(fill="white",color = "black"),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        
        axis.line = element_line(colour = "black"),
        panel.border = element_rect(colour = "black", fill=NA)
      )+
      geom_bar(stat = "identity",width=0.7) +
      scale_fill_manual(values = mycolor) +
      # scale_fill_npg()+
      coord_flip()
    
    if(nrow(matrix)<=5){
      height=5
      height=nrow(matrix)*0.5+2
      weight=8

    }
    else if((nrow(matrix)<5)&&(nrow(matrix)<=10)){
      height=nrow(matrix)*0.8
      weight=10
    }
    else if((nrow(matrix)<10)&&(nrow(matrix)<=20)){
      height=nrow(matrix)*0.6
      weight=12
    }
    else{
      # height=14
      height=nrow(matrix)*0.5
      weight=13
      
    }
    if(grepl("All",diff_file)){
      filename <- paste0("All.barplot.png")
      ggsave(filename,plt,width = weight,height = height,limitsize = FALSE)
      filename <- paste0("All.barplot.pdf")
      ggsave(filename,plt,width = weight,height = height,limitsize = FALSE)
    }
    filename <- paste0(group[1],"_vs_",group[2],".barplot.png")
    ggsave(filename,plt,width = weight,height = height,limitsize = FALSE)
    filename <- paste0(group[1],"_vs_",group[2],".barplot.pdf")
    ggsave(filename,plt,width = weight,height = height,limitsize = FALSE)
    
  }

resBoxplot <- function(boxmatrix){
  boxmatrix <- scMatrix

  if(!grepl("All",diff_file)){
    boxmatrix <- boxmatrix[order(boxmatrix$scores,decreasing = T),]
    
  }
  boxmatrix$Log_value<-NULL
  boxmatrix$scores<-NULL
  boxmatrix$P_value<-NULL
  boxmatrix$group <- NULL
  # boxmatrix <- as.data.frame(t(boxmatrix))
  boxmatrix <- melt(boxmatrix)
  head(boxmatrix)
  
  boxmatrix$group <- info[as.character(boxmatrix$variable),"V2"]  
  mycolor <- opts$colors[group]
  boxmatrix$Names <- factor(boxmatrix$Names,levels =unique(boxmatrix$Names))
  boxmatrix$group <- factor(boxmatrix$group,levels = group)
  head(boxmatrix)
  # boxmatrix$value <- log10(boxmatrix$value)
  p1<- ggplot(boxmatrix,aes(x=Names,y=value,fill=group))+
    
    # geom_smooth(method = "lm")+
    geom_boxplot(alpha=0.8)+
    # geom_jitter(shape=21,size=2,
    #             position = position_jitterdodge(0.15))+  # geom_point(position = "dodge2",size=3,shape=21)+
    # stat_compare_means(label="p.signif",method="t.test",paired=F,label.x=1.5)+
    # scale_fill_manual(values = c("Sepsis"="#f15b6c","Control"="#90d7ec"))+
    scale_fill_manual(values=mycolor)+
    
    labs(x="",y="Relative abundance",fill="")+
    theme(
      # legend.position="none",
      plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
      axis.text.x = element_text(size = 10,colour="black", angle = 45,hjust = 1, vjust=1),
      axis.text.y = element_text(size = 12,colour="black"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 12),
      #axis.ticks = element_blank(),
      plot.title = element_text(hjust = 1, vjust=1),
      #panel.background = element_rect(fill="white",color = "black"),
      panel.background = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      axis.line = element_line(colour = "black"),
      panel.border = element_rect(colour = "black", fill=NA)
    )+
    # facet_wrap( ~ group,nrow=2,scales = "free")+
    NULL

  if(nrow(matrix)<10){
    width=nrow(matrix)*0.6+5
    height = 5
  }
  else if(nrow(matrix)>30){
    height = 6
    width=nrow(matrix)*0.3+5
  }
  else {
    height = 8
    width=nrow(matrix)*0.4+5
  }
  if(grepl("All",diff_file)){
    filename <- paste0("All.boxplot.png")
    ggsave(filename,p1,width = width*length(group)/2.5,height = height,limitsize = FALSE)
    filename <- paste0("All.boxplot.pdf")
    ggsave(filename,p1,width = width*length(group)/2.5,height = height,limitsize = FALSE)
  }
  
  filename <- paste0(group[1],"_vs_",group[2],".boxplot.png")
  ggsave(filename,p1,width = width,height = height)
  filename <- paste0(group[1],"_vs_",group[2],".boxplot.pdf")
  ggsave(filename,p1,width = width,height = height)
  
  
  if(nrow(matrix)<=4){
    ncol=2
    width=8
    height =7
  }
  else{
    ncol=4
    height = 4*ceiling(nrow(matrix)/4)
    width=16
  }
  # else {
  #   ncol=4
  #   height = 8
  #   width=nrow(res)*0.4+5
  # }
  p1<- ggplot(boxmatrix,aes(x=group,y=value,fill=group))+
    
    # geom_smooth(method = "lm")+
    geom_boxplot(alpha=0.8)+
    # geom_jitter(shape=21,size=2,
    #             position = position_jitterdodge(0.15))+  # geom_point(position = "dodge2",size=3,shape=21)+
    # stat_compare_means(label="p.signif",method="t.test",paired=F,label.x=1.5)+
    # scale_fill_manual(values = c("Sepsis"="#f15b6c","Control"="#90d7ec"))+
    scale_fill_manual(values=mycolor)+
    
    labs(x="",y="Relative abundance",fill="")+
    theme(
      # legend.position="none",
      plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
      axis.text.x = element_text(size = 14,colour="black", angle = 45,hjust = 1, vjust=1),
      axis.text.y = element_text(size = 14,colour="black"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      #axis.ticks = element_blank(),
      plot.title = element_text(hjust = 1, vjust=1),
      #panel.background = element_rect(fill="white",color = "black"),
      panel.background = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      axis.line = element_line(colour = "black"),
      panel.border = element_rect(colour = "black", fill=NA)
    )+
    facet_wrap( ~ Names,ncol=ncol,scales = "free")+
    NULL
  

  if(grepl("All",diff_file)){
    filename <- paste0("All.boxplot.split.png")
    ggsave(filename,p1,width = width*length(group)/2.5,height = height,limitsize = FALSE)
    filename <- paste0("All.boxplot.split.pdf")
    ggsave(filename,p1,width = width*length(group)/2.5,height = height,limitsize = FALSE)
  }
  
  filename <- paste0(group[1],"_vs_",group[2],".boxplot.split.png")
  ggsave(filename,p1,width = width,height = height)
  filename <- paste0(group[1],"_vs_",group[2],".boxplot.split.pdf")
  ggsave(filename,p1,width = width,height = height)
  
  
  
  
  
  boxmatrix$value <- log10(boxmatrix$value+0.000001)
  # is.nan(boxmatrix$value)
  p1<- ggplot(boxmatrix,aes(x=Names,y=value,fill=group))+
    geom_violin(position = position_dodge(width = 0.6),width=0.5,scale="width")+
    geom_boxplot(position = position_dodge(width = 0.6),width=.1,outlier.size = 0,show.legend = F)+
    # geom_violin(scale="width",width=0.5,alpha=0.6)+
    # 
    # geom_boxplot(width=.1,position=position_dodge(0.5),outlier.colour=NA)+
    # geom_jitter(size=1,position = position_jitterdodge(0.4))+
    
    # geom_boxplot(alpha=0.8,width=0.5)+
    # geom_violin(position = "dodge")+
    # geom_jitter(shape=21,size=1,
                # position = position_jitterdodge(0.15))+  # geom_point(position = "dodge2",size=3,shape=21)+
    # stat_compare_means(label="p.signif",method="t.test",paired=F,label.x=1.5)+
    # scale_fill_manual(values = c("Sepsis"="#f15b6c","Control"="#90d7ec"))+
    scale_fill_manual(values=mycolor)+
    scale_y_continuous(limits=c(-6,0),breaks =seq(-6, 0,1),labels=c("0.0001%","0.001%","0.01%","0.1%","1%","10%","100%"))+
    labs(x="",y="Relative abundance",fill="")+
    theme(
      # legend.position="none",
      plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
      axis.text.x = element_text(size = 14,colour="black", angle = 45,hjust = 1, vjust=1),
      axis.text.y = element_text(size = 14,colour="black"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      #axis.ticks = element_blank(),
      plot.title = element_text(hjust = 1, vjust=1),
      #panel.background = element_rect(fill="white",color = "black"),
      panel.background = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      axis.line = element_line(colour = "black"),
      panel.border = element_rect(colour = "black", fill=NA)
    )+
    # facet_wrap( ~ group,nrow=2,scales = "free")+
    NULL
  if(nrow(matrix)<10){
    width=nrow(matrix)*0.6+7
    height = 5
  }
  else if(nrow(matrix)>30){
    height = 6
    width=15
  }
  else {
    height = 8
    width=nrow(matrix)*0.4+5
  }
  if(grepl("All",diff_file)){
    filename <- paste0("All.logChange_violinplot.png")
    ggsave(filename,p1,width = width*length(group)/2,height = height,limitsize = FALSE)
    filename <- paste0("All.logChange_violinplot.pdf")
    ggsave(filename,p1,width = width*length(group)/2,height = height,limitsize = FALSE)
  }
  
  filename <- paste0(group[1],"_vs_",group[2],".logChange_violinplot.png")
  ggsave(filename,p1,width = width,height = height)
  filename <- paste0(group[1],"_vs_",group[2],".logChange_violinplot.pdf")
  ggsave(filename,p1,width = width,height = height)
  
}

resCorHeatmap <- function(boxmatrix){
  sample_annotation <-  boxmatrix[,c(1,3)]
  rownames(sample_annotation) <- sample_annotation$Names
  sample_annotation$Names <-NULL
  boxmatrix <- boxmatrix[,6:ncol(boxmatrix)]
  cor <- corr.test(t(boxmatrix),y=NULL,method = "spearman",adjust = "fdr")
  corR <- cor$r
  corR <- data.frame(Species=rownames(corR),corR)
  corP <- cor$p
  corP <- data.frame(Species=rownames(corP),corP)
  
  if(grepl("All",diff_file)){
    filename <- paste0("All",".diff.correlation.r.xls")
    write.table(corR,filename,sep = "\t",quote = F,row.names = F,col.names = T)
    
    filename <- paste0("All",".diff.correlation.p.xls")
    write.table(corP,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  }
  filename <- paste0(group[1],"_vs_",group[2],".diff.correlation.r.xls")
  write.table(corR,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  

  filename <- paste0(group[1],"_vs_",group[2],".diff.correlation.p.xls")
  write.table(corP,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  

  # sample_annotation$Names <-NULL
  # sample_annotation$scores <-NULL
  # sample_annotation$Log_value <-NULL
  # sample_annotation$P_value <-NULL
  
  mycolor <- opts$colors[group]
  
  ann_colors=list(group=mycolor,
                  V2=mycolor)
  p <- pheatmap(as.data.frame(cor$r),
                # fontsize_number=35,
                # fontsize = 20,
                annotation_row = sample_annotation,
                annotation_col = sample_annotation,
                # cellwidth = 8,
                # cellheight = 6.5,
                cluster_rows = T,
                cluster_cols = T,
                annotation_colors=ann_colors,
                clustering_method = "ward.D2",
                fontsize_number=ifelse(nrow(cor$r)<10,17,10),
                # fontsize_row = 6.5, fontsize_col =6,
                # angle_col=45,
                # fontsize = 8,
                display_numbers = matrix(ifelse(cor$p <= 0.01, "**",
                                                ifelse(cor$p <= 0.05 ,"*"," ")), nrow(cor$p)),
  )
  # ggsave(paste0(name, "_top30.pdf"), p, width = 12, height = 8)
  if(grepl("All",diff_file)){
    filename <- paste0("All.cor.heatmap.png")
    ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
    filename <- paste0("All.cor.heatmap.pdf")
    ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
  }
  
  filename <- paste0(group[1],"_vs_",group[2],".cor.heatmap.png")
  
  ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
  
  filename <- paste0(group[1],"_vs_",group[2],".cor.heatmap.pdf")
  
  ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
  
  
}

resSampleCorHeatmap <- function(boxmatrix){
  sample_annotation_row <-  boxmatrix[,c(1,3)]
  rownames(sample_annotation_row) <- sample_annotation_row$Names
  sample_annotation_row$Names <-NULL
  boxmatrix <- boxmatrix[,6:ncol(boxmatrix)]
  boxscale <- apply(boxmatrix,1,scale)
  boxscale[boxscale>2] <- 2
  boxscale[boxscale< -2] <- -2
  head(boxscale)
  rownames(boxscale)  <- colnames(boxmatrix)
  # cor <- corr.test(boxmatrix,y=NULL,method = "spearman",adjust = "fdr")
  # corR <- cor$r
  # corR <- data.frame(Species=rownames(corR),corR)
  # corP <- cor$p
  # corP <- data.frame(Species=rownames(corP),corP)
  # 
  # if(grepl("All",diff_file)){
  #   filename <- paste0("All",".diff.sample.correlation.r.xls")
  #   write.table(corR,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  #   
  #   filename <- paste0("All",".diff.sample.correlation.p.xls")
  #   write.table(corP,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  # }
  # filename <- paste0(group[1],"_vs_",group[2],".sample.diff.correlation.r.xls")
  # write.table(corR,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  # 
  # 
  # filename <- paste0(group[1],"_vs_",group[2],".sample.diff.correlation.p.xls")
  # write.table(corP,filename,sep = "\t",quote = F,row.names = F,col.names = T)
  
  
  # sample_annotation$Names <-NULL
  # sample_annotation$scores <-NULL
  # sample_annotation$Log_value <-NULL
  # sample_annotation$P_value <-NULL
  
  mycolor <- opts$colors[group]
  
  ann_colors=list(group=mycolor,
                  V2=mycolor)
  sample_annotation  <- info
  sample_annotation$V1 <- NULL
  colnames(sample_annotation) <- "group"
  p <- pheatmap(as.data.frame(t(boxscale)),
                # fontsize_number=35,
                # fontsize = 20,
                annotation_row = sample_annotation_row,
                annotation_col = sample_annotation,
                # cellwidth = 8,
                # cellheight = 6.5,
                cluster_rows = F,
                cluster_cols = T,
                annotation_colors=ann_colors,
                clustering_method = "ward.D2",
                # fontsize_number=ifelse(nrow(cor$r)<100,6,4),
                # show_rownames = F,
                show_colnames = F,
                # # fontsize_row = 6.5, fontsize_col =6,
                # # angle_col=45,
                # # fontsize = 8,
                # display_numbers = matrix(ifelse(cor$p <= 0.01, "**",
                #                                 ifelse(cor$p <= 0.05 ,"*"," ")), nrow(cor$p)),
  )
  # ggsave(paste0(name, "_top30.pdf"), p, width = 12, height = 8)
  if(grepl("All",diff_file)){
    filename <- paste0("All.sample.cor.heatmap.png")
    ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
    filename <- paste0("All.sample.cor.heatmap.pdf")
    ggsave(filename, p, width = 8, height = 7,limitsize = FALSE)
  }
  
  filename <- paste0(group[1],"_vs_",group[2],".sample.cor.heatmap.png")
  
  ggsave(filename, p, width = 10, height = 7,limitsize = FALSE)
  
  filename <- paste0(group[1],"_vs_",group[2],".sample.cor.heatmap.pdf")
  
  ggsave(filename, p, width = 10, height = 7,limitsize = FALSE)
  
  
}


if(nrow(matrix)>=1){
  resBarplot(matrix)
  resBoxplot(scMatrix)
  if(nrow(matrix)>=3){
    # resHeatmap(res,otu_relab,x)
    # allResTable(res,otu_relab,x)
    resCorHeatmap(scMatrix)
    resSampleCorHeatmap(scMatrix)
  }
}







