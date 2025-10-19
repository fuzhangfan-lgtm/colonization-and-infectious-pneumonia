
# list.files(".")
# input <- "Microbiome.Braken.species.txt"
# group_data <- "group"
library(ggplot2)
library(ggsci)
library(ggpubr)
library(reshape2)
library(vegan)
library(rstatix)


input <- "DNA_microbiome.csv"
group_data <-"group.csv" 
#info<- read.table("group",header = F,stringsAsFactors = F)
otu <- read.csv(input, row.names = 1, header=T, stringsAsFactors = FALSE, check.names = FALSE)
info <- read.csv(group_data,header = T,stringsAsFactors = F,quote = "")
info$Name<- as.character(info$Name)
opts<- list()
opts$group <- unique(info$Group)
opts$colors <- pal_npg("nrc")(length(opts$group))
names(opts$colors)<- opts$group

# alpha_diversity ---------------------------------------------------------
otu <- otu[,info$Name]
otu <-otu[rowSums(otu)>0,]
otu <- t(otu)
# pez.evenness(otu)
# d <- evenness(otu)
alpha_diversity <- function(x, tree = NULL) {
  Richness <- estimateR(x)[1, ]
  Chao1 <- estimateR(x)[2, ]
  ACE <- estimateR(x)[4, ]
  Shannon <- diversity(x, index = 'shannon',base = 2)
  Simpson <- diversity(x, index = 'simpson')
  goods_Coverage <- 1 - rowSums(x == 1) / rowSums(x)
  
  Shannon.wiener = diversity(otu, "shannon")
  S = specnumber(otu)
  Evenness = Shannon.wiener / log(S)
  
  Shannon <- sprintf("%0.4f", Shannon)
  Simpson <- sprintf("%0.4f", Simpson)
  goods_Coverage <- sprintf("%0.4f", goods_Coverage)
  
  result <- data.frame(Richness, ACE,Chao1, Shannon, Simpson, goods_Coverage,Evenness)
  
  if (!is.null(tree)) {
    PD_whole_tree <- pd(x, tree, include.root = FALSE)[1]
    names(PD_whole_tree) <- 'PD_whole_tree'
    result <- cbind(result, PD_whole_tree)
    
    result <- data.frame(Richness, ACE,Chao1, Shannon, Simpson,
                         PD_whole_tree ,goods_Coverage,Evenness)
  }
  result
}

alpha <- alpha_diversity (otu)
alpha$goods_Coverage <-NULL
head(alpha)
dim(alpha)
alpha$group <- info$Group
plot <- melt(alpha,id="group")

head(plot)
dim(plot)
plot$value <- as.numeric(plot$value)
# rbind(rownames(alpha),info$V1)
my_com <- lapply(apply(t(combn(unique(info$Group), 2)), 1, function(x) return(list(x[1], x[2]))), unlist)
plot$group <- factor(plot$group,levels = unique(info$Group))
p <- ggplot(plot,aes(x=group,y=value,fill=group))+
  
  # geom_smooth(method = "lm")+
  geom_boxplot(alpha=0.8)+
  # geom_beeswarm(cex=2.5)+
  geom_signif(comparisons = my_com,step_increase = 0.1,
              map_signif_level =T,test = "wilcox.test",size=0.7,textsize = 2,na.rm=T,hide.ns = T,color="black")+
  geom_jitter(shape=21,size=3,
              position = position_jitterdodge(0.3))+  # geom_point(position = "dodge2",size=3,shape=21)+
  # stat_compare_means(comparisons = my_com,label="p.signif",method="wilcox",paired=F,hide.ns = T,color="black")+
  scale_fill_manual(values=opts$colors)+
  # scale_fill_npg()+
  labs(x="",y="",fill="")+
  theme(
    # legend.position="none",
    # plot.margin = unit(c(0.5,0.5,0.5,2), "cm"),
    axis.text.x = element_text(size = 10,colour="black", angle = 45,hjust = 1, vjust=1),
    axis.text.y = element_text(size = 12,colour="black"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 12),
    #axis.ticks = element_blank(),
    plot.title = element_text(hjust = 1, vjust=1),
    panel.background = element_rect(fill="white",color = "black"),
    # panel.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill=NA)
  )+
  facet_wrap( ~ variable,nrow=2,scales = "free_y")+
  NULL

p

name <- paste0("alpha_diversity.pdf")
ggsave(name,p,width = 12,height = 8)
name <- paste0("alpha_diversity.png")
ggsave(name,p,width = 12,height = 8)

write.table(alpha, "alpha_diversity.txt", quote = FALSE,sep = "\t")

colnames(plot)[2:3] <- c("class","number")
df_p_val1 <- plot %>% 
  group_by(class,group)%>% 
  get_summary_stats(number,type = "mean_sd")
# melt(df_p_val1)
df_p_val1  <- dcast(df_p_val1,class~group,value=mean)
colnames(df_p_val1)[2:ncol(df_p_val1)] <- paste0("mean_",colnames(df_p_val1)[2:ncol(df_p_val1)])

df_p_val2 <- plot %>% 
  group_by(class)%>% 
  wilcox_test(formula = number  ~ group) %>% 
  add_significance(p.col = 'p',cutpoints = c(0,0.001,0.01,0.05,1),symbols = c('***','**','*','ns'))

stat  <- merge(df_p_val1,df_p_val2,by="class")
write.table(stat, "alpha_diversity_stat.txt",row.names = F, quote = FALSE,sep = "\t")
