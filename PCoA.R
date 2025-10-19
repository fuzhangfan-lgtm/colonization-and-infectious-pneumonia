library(vegan)
library(ape)
library(ggplot2)
library(grid)
library(ggsci)
library(ggpubr)
library(reshape2)

input <- "DNA_train_validation.csv"
group_data <- "DNA_microbiome_group.txt"
otu2 <- read.csv(input, row.names=1,header=T, stringsAsFactors = FALSE, check.names = FALSE)
otu2 <- apply(otu2,2,function(x)x/sum(x))
info2 <- read.delim(group_data,header = T,stringsAsFactors = F,sep = "\t",quote = "")
info2$Name<- as.character(info2$Name)
opts2<- list()
opts2$group <- unique(info2$Group)
opts2$colors <- pal_npg("nrc")(length(opts2$group))
names(opts2$colors)<- opts2$group


data1 <- as.data.frame(t(otu2))
data2 <- data1[info2$Name,]
# data("iris")
# data <- iris[,1:4]
groups <- info2
# colnames(groups) <- c("V1","V2")

data <- vegdist(data2)
otu.adonis=adonis2(data~Group,data = groups,distance = "bray")


pcoa<- pcoa(data, correction = "none", rn = NULL)
PC1 = pcoa$vectors[,1]
PC2 = pcoa$vectors[,2]


plotdata2 <- data.frame(rownames(pcoa$vectors),PC1,PC2,groups$Group)
plotdata2 <- data.frame(PC1,PC2,groups$Group)
colnames(plotdata2) <-c("PC1","PC2","Group")
pc1 <-floor(pcoa$values$Relative_eig[1]*100)
pc2 <-floor(pcoa$values$Relative_eig[2]*100)
plotdata2$Group <- factor(plotdata2$Group,levels = unique(info2$Group))

p2 <- ggplot(plotdata2, aes(PC1, PC2,fill=Group)) +
  geom_point(size=5,pch = 21)+
  # scale_fill_manual(values=cbbPalette,name = "Group")+
  # geom_text(aes(x = layer_scales(p)$x$range$range[2][2]*0.9,
  #               y = layer_scales(p)$y$range$range[1][2]*0.9,
  #               label = paste("PERMANOVA:\ndf = ",otu.adonis$aov.tab$Df[1],
  #                                             "\nR2 = ",round(otu.adonis$aov.tab$R2[1],4),
  #                                             "\np-value = ",otu.adonis$aov.tab$`Pr(>F)`[1],sep = "")),size=4,alpha=0.3)+
  stat_ellipse(aes(color=Group),geom = "polygon",level = 0.95,alpha = 0.15,size=0.7)+
  xlab(paste("PCoA1 ( ",pc1,"%"," )",sep=""))+ 
  ylab(paste("PCoA2 ( ",pc2,"%"," )",sep=""))+
  # xlim(ggplot_build(p1)$layout$panel_scales_y[[1]]$range$range) +
  # ylim(ggplot_build(p3)$layout$panel_scales_y[[1]]$range$range) +
  # theme(text=element_text(size=10))+
  geom_vline(aes(xintercept = 0),linetype="dotted")+
  geom_hline(aes(yintercept = 0),linetype="dotted")+
  # scale_fill_manual(values=c("CKD"='#c63c26',"Others"='#145b7d'))+
#  scale_fill_npg()+
# scale_color_npg()+
    scale_fill_manual(values = opts2$colors)+
  scale_color_manual(values = opts2$colors)+

  labs(fill="",color="")+
  theme(
    # legend.position="bottom",
    # plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
    axis.text.x = element_text(size = 12,colour="black", angle = 0),
    axis.text.y = element_text(size = 12,colour="black"),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    #axis.ticks = element_blank(),
    plot.title = element_text(),
    panel.background = element_rect(fill="white",color = "black"),
    # panel.background = element_blank(),
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill=NA)
  )+
  NULL

p2 <- ggplot(plotdata2, aes(PC1, PC2,fill=Group)) +
  geom_point(aes(color=groups$Group),size=3) +  
  stat_ellipse(aes(fill =groups$Group), geom = 'polygon', level = 0.95, alpha = 0.1, show.legend = FALSE) + 
  scale_color_manual(values =color[1:length(unique(groups$Group))]) +
  scale_fill_manual(values = color[1:length(unique(groups$Group))]) +
  theme(panel.grid.major = element_line(color = 'gray', size = 0.2), panel.background = element_rect(color = 'black', fill = 'transparent'), 
        plot.title = element_text(hjust = 0.5), legend.title = element_blank()) +  
  labs(x = "MDS1",y="MDS2",fill="",color="") +
  geom_vline(xintercept = 0, color = 'gray', size = 0.5) +
  geom_hline(yintercept = 0, color = 'gray', size = 0.5)

p2
ggsave(paste0("PCoA.pdf"),p2,width = 8,height = 6)
ggsave(paste0("PCoA.png"),p2,width = 8,height = 6)


x_range <- layer_scales(p2)$x$range$range
y_range <- layer_scales(p2)$y$range$range
p3 <- p2+geom_text(aes(x = x_range[2] - 0.1 * (diff(x_range)),
                     y = y_range[2] - 0.1 * (diff(y_range)),
                     label = paste("PERMANOVA:",
                                   "\nR2 = ",round(otu.adonis$aov.tab$R2[1],4),
                                   "\np-value = ",otu.adonis$aov.tab$`Pr(>F)`[1],sep = "")),size=4,alpha=0.3)
p3
ggsave(paste0("PCoA.pdf"),p3,width = 8,height = 6)
ggsave(paste0("PCoA.png"),p3,width = 8,height = 6)
