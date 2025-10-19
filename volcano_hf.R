library(ggrepel)
library(ggplot2)
library(ggpubr)
library(dplyr)


input = "merge.species.csv"
output = "CZ_IM"
parm_cutoff = as.numeric(args[3])
parm_pvalue = args[4]


cutoff1 = 0.585
cutoff2 = -1 * 0.585

#data <- read.table(input, header = T,row.names = 1)
data<- read.csv("CZ_IM_all.csv", header = T, row.names = 1, check.names = F)
data <- na.omit(data)
data <- data[data$Padj < 0.9999 & data$Padj > 0.0001, ]

data$Symbol <-rownames(data)

ylabel = "-log10(adjusted p-value)"
if (parm_pvalue == "padj") {
  data$plotp <- data$Padj
}else{
  data$plotp <- data$pvalue
  ylabel = "-log10(p-value)"
}

data$diffexpressed <- "NO"
data$diffexpressed[data$FoldChange > cutoff1 & data$Padj < 0.20] <- "UP"
data$diffexpressed[data$FoldChange < cutoff2 & data$Padj < 0.20] <- "DOWN"
data$diffexpressed[data$FoldChange > cutoff1 & data$Padj >= 0.20] <- "FC"
data$diffexpressed[data$FoldChange < cutoff2 & data$Padj>= 0.20] <- "FC"

up_gene <- subset(data, data$diffexpressed == "UP")
up_gene_name <- up_gene$Symbol[order(up_gene$Padj)[1:5]]
down_gene <- subset(data, data$diffexpressed == "DOWN")
down_gene_name <- down_gene$Symbol[order(down_gene$Padj)[1:5]]

up_gene_name <- na.omit(up_gene_name)
down_gene_name <- na.omit(down_gene_name)

data$delabel <- NA
data$delabel[match(up_gene_name, data$Symbol)] <- up_gene_name
data$delabel[match(down_gene_name, data$Symbol)] <- down_gene_name

y_max = max(-log10(data$Padj))
x_max = max(abs(data$FoldChange))

p1 <- ggplot(data, aes(x=FoldChange, y=-log10(Padj), 
                      col=diffexpressed, label=delabel)) +
  geom_point(size = 2, alpha = 0.5) + theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank()) +
  #geom_label_repel(aes(label =delabel,size = 2,box.padding = 0.1, max.overlaps = Inf+
                  #point.padding = unit(0.4, "lines"),color = "black") +  
  theme(legend.position="right") +
  scale_color_manual(values=c("red2","royalblue","forestgreen","grey30"),
                     limits=c("UP","DOWN","FC","NO"),
                     labels=c("up","down","logFC","N.S.")) +
  geom_vline(xintercept=c(cutoff2, cutoff1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  labs(x="log2FoldChange", y=ylabel, col="") 
  #xlim(-x_max,x_max) 
  
  # geom_segment(aes(x=6, xend=6, y=y_max-3.5, yend=y_max-1), colour="red2",
  #              arrow = arrow(length=unit(0.2, "cm"),type="closed")) +
  # geom_segment(aes(x=-6, xend=-6, y=y_max-1, yend=y_max-3.5), colour="royalblue",
  #              arrow = arrow(length=unit(0.2, "cm"),type="closed")) +
  # annotate("text", x=8, y=y_max-2.15,label=nrow(up_gene),colour="red2",size = 3) +
  # annotate("text", x=-8, y=y_max-2.15,label=nrow(down_gene),colour="royalblue",size = 3)+
  # 
  # xlim(-15,21) 

p1

geneList <- c('FOXA1','VAV2','ECM1',"ITGA2","TNF","MAPK1","JUN","GSK3B","CXCL9","CXCL5",
              "TLR1","CCRL2","CCL19","ICAM1","RHOA","RAF1","TLR5","CXCL14","JUNB","CXCL17",
              "RAC2","CXCL10","CARD16","B4GALT5","ASB14","IFIT1","FAR2","SP110","IL1RN")
geneList <- data.frame(geneList)
geneList$gene <- geneList$geneList
List <- data %>% left_join(geneList,by=c("Symbol"="geneList"))

p2 <-ggplot(List, aes(x=FoldChange, y=-log10(Padj), 
                      col=diffexpressed)) +
  geom_point(size = 2, alpha = 0.5) + theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank()) +
  theme(legend.position="right") +
  scale_color_manual(values=c("red2","royalblue","forestgreen","grey30"),
                     limits=c("UP","DOWN","FC","NO"),
                     labels=c("up","down","logFC","N.S.")) +
  geom_vline(xintercept=c(cutoff2, cutoff1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  labs(x="log2FoldChange", y=ylabel, col="")+ 
  geom_label_repel(aes(label=gene),fontface="bold",
                  color="grey50",box.padding = unit(0.25,"lines"),
                  point.padding = unit(0.3,"lines"),segment.color="grey",max.overlaps=80)
 
p2


ggsave(paste(output,"_Volcano.pdf",sep=""), p2, width = 5, height = 4)
ggsave(paste(output,"_Volcano.png",sep=""), p2, width = 5, height = 4)

