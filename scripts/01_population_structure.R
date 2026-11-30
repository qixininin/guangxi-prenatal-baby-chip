library(dplyr)
library(data.table)
library(ggplot2)
library(tidyr)
library(ggpubr)
library(sf)

# Guangxi PCA ----
prefix = "Guangxi.qc2.prune01"
pc = read.table(file = paste0(prefix, ".eigenvec"), header = T, comment.char = "")
val = read.table(file = paste0(prefix, ".eigenval"), header = F)
fhat = read.table(file = paste0(prefix, ".ibc"), header = T)
eigensum = sum(fhat$Fhat1+1)
eigenprop = val/eigensum

ethnicity = read.table(file = "000_iid_ethnicity.txt", header = F)
rownames(ethnicity) = ethnicity[,1]
pc$ethnic = ethnicity[as.character(pc$X.FID),2]
pc$ethnic = factor(pc$ethnic, levels = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi",
                                         "Jing","Man","Hui","Tujia","Shui","Yi","Li","Menggu","Dai",
                                         "Chaoxian","Bai","She","Gaoshan","Hani","Zang","Vietnam","LaHu"
                                         ,"Qiang","Weiwuer"))

pc =  pc %>% arrange(ethnic)

cohortName = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan",
               "Buyi","Jing","Man","Hui","Tujia","Shui","Yi",
               "Li","Menggu","Dai","Chaoxian","Bai","She","Gaoshan",
               "Hani","Zang","Vietnam","LaHu","Qiang","Weiwuer")
cohortColor = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFD92F", "#A65628",
                "#F781BF", "#999999", "#66C2A5", "#FC8D62", "#8DA0CB", "#E5C494", "#A6D854",
                rep("#000000",13))
names(cohortColor) = cohortName

count = pc %>%
  group_by(ethnic) %>%
  summarise(count = n()) %>%
  filter(!is.na(ethnic)) %>%
  as.data.frame()
rownames(count) = count$ethnic
cohortSize = count[cohortName,"count"]

p = list()
for(i in 1:length(cohortName)){
  disp_name = ifelse(cohortName[i] == "Man", "Manchu", cohortName[i])

  p[[i]] = ggplot(pc %>% filter(ethnic==cohortName[i]), aes(x = PC1, y = -PC2, color = ethnic)) +
    geom_vline(color = "black",  xintercept = 0, linetype = 1) +
    geom_hline(color = "black",  yintercept = 0, linetype = 1) +
    geom_point(alpha = 0.7, size = 1, color = cohortColor[i])+
    labs(x = paste0("PC1"), y = paste0("PC2"), title = paste0(disp_name," (n=",cohortSize[i],")")) +
    scale_x_continuous(limits = c(-0.007,0.02)) +
    scale_y_continuous(limits = c(-0.07,0.01)) +
    geom_vline(color = cohortColor[i], linetype = 5, xintercept = as.numeric(pc %>% filter(ethnic==cohortName[i]) %>% summarise(mean(PC1))))+
    geom_hline(color = cohortColor[i], linetype = 5, yintercept = as.numeric(pc %>% filter(ethnic==cohortName[i]) %>% summarise(mean(-PC2))))+
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          axis.title = element_text(size = 11, face = "bold"),
          legend.title = element_text(size = 10, face = "bold"))
}
tiff("01_01_guangxi_pca_sep.tiff", width = 15, height = 6.5, units = "in", res = 300, compression = "lzw")
print(do.call("ggarrange", c(p[1:10], list(ncol = 5, nrow = 2))))
dev.off()
pcmean = pc %>%
  filter(ethnic %in% c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi","Jing","Man")) %>%
  group_by(ethnic) %>%
  summarise(pc1mean = mean(PC1),pc2mean = mean(-PC2)) %>%
  mutate(pc1mean = sprintf("%+0.4f", pc1mean),
         pc2mean = sprintf("%+0.4f", pc2mean)) %>%
  dplyr::rename(Ethnicity = ethnic, `Mean PC1` = pc1mean, `Mean PC2` = pc2mean) %>%
  as.data.frame()

cohortColor["Manchu"] <- cohortColor["Man"]
p_all = ggplot(pc %>%
                 filter(ethnic %in% c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi","Jing","Man")) %>%
                 mutate(ethnic = if_else(ethnic == "Man", "Manchu", as.character(ethnic)),
                        ethnic = factor(ethnic, levels = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi","Jing","Manchu"))),
               aes(x = PC1, y = -PC2, color = ethnic)) +
  geom_point(alpha = 0.7, size = 1)+
  scale_color_manual(name = "Ethnicity", values = cohortColor,
                     guide = guide_legend(ncol = 2, override.aes = list(size = 2, alpha = 1))) +
  labs(x = paste0("PC1 (", format(val[1,]/75908*100, digit = 2),"%)"),
       y = paste0("PC2 (", format(val[2,]/75908*100, digit = 2),"%)")) +
  theme_classic() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.8, 0.2),
        legend.background = element_blank(),
        legend.box.background = element_blank(),
        legend.key = element_blank(),
        axis.title = element_text(size = 11, face = "bold"),
        legend.title = element_text(size = 10, face = "bold")
  )
tiff("01_01_guangxi_pca_all.tiff", width = 8, height = 8, units="in", res=300, compression = 'lzw')
p_all
dev.off()

# Global reference PCA ----
prefix = "Guangxi.qc2_global_merge.prune01"
pc = read.table(file = paste0(prefix, ".eigenvec"), header = T, comment.char = "")
val = read.table(file = paste0(prefix, ".eigenval"), header = F)

base1 = read.table(file = "CHB.txt", header = T)
base2 = read.table(file = "CHS.txt", header = T)
base3 = read.table(file = "CEU.txt", header = T)
base4 = read.table(file = "TSI.txt", header = T)
base5 = read.table(file = "YRI.txt", header = T)
base6 = read.table(file = "LWK.txt", header = T)
base = rbind(base1,base2,base3,base4,base5,base6)[,c(1,3)]
ethnicity = read.table(file = "000_iid_ethnicity.txt", header = F)
colnames(base) = colnames(ethnicity) = c("FID","Label")
ethnicity = rbind(base,ethnicity)

rownames(ethnicity) = ethnicity[,1]
pc$ethnic = ethnicity[as.character(pc$X.FID),2]
pc = pc %>%
  filter(!is.na(ethnic)) %>%
  mutate(tag = ifelse(ethnic %in% c("CHB","CHS","CEU","TSI","YRI","LWK"), ethnic, "This study"))
pc$tag = factor(pc$tag, levels = c("This study","CHB","CHS","CEU","TSI","YRI","LWK"))

pc$ethnic = factor(pc$ethnic, levels = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi",
                                         "Jing","Man","Hui","Tujia","Shui","Yi","Li","Menggu","Dai",
                                         "Chaoxian","Bai","She","Gaoshan","Hani","Zang","Vietnam","LaHu",
                                         "Qiang","Weiwuer",
                                         "CHB","CHS","CEU","TSI","YRI","LWK"))

global_palette <- c(
  "This study" = "#cccccc",
  "CHB"        = "#4393C3",
  "CHS"        = "#92C5DE",
  "CEU"        = "#7B2CBF",
  "TSI"        = "#9D4EDD",
  "YRI"        = "#2D6A4F",
  "LWK"        = "#52B788"
)

p_global = ggplot(pc, aes(x = PC1, y = PC3, color = tag)) +
  geom_point() +
  labs(x = "PC1", y = "PC3") +
  scale_color_manual(name = "Population", values = global_palette) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1))) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.position = c(0.15, 0.5),
    legend.spacing.x = unit(0.1, 'cm'),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9, face = "bold"),
    legend.background = element_rect(color = "#cccccc", fill = "white", linewidth = 0.5),
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(face = "bold", size = 10)
  )
tiff("01_02_global_reference_pca.tiff", width = 1500, height = 1500, res = 300, units = "px",compression = "lzw")
p_global
dev.off()

# East Asian reference PCA ----
prefix = "Guangxi.qc2_asian_merge.prune01"
pc = read.table(file = paste0(prefix, ".eigenvec"), header = T, comment.char = "")
val = read.table(file = paste0(prefix, ".eigenval"), header = F)

base1 = read.table(file = "CHB.txt", header = T)
base2 = read.table(file = "CHS.txt", header = T)
base3 = read.table(file = "CDX.txt", header = T)
base4 = read.table(file = "KHV.txt", header = T)
base = rbind(base1,base2,base3,base4)[,c(1,3)]
ethnicity = read.table(file = "000_iid_ethnicity.txt", header = F)
colnames(base) = colnames(ethnicity) = c("FID","Label")
ethnicity = rbind(base,ethnicity)

rownames(ethnicity) = ethnicity[,1]
pc$ethnic = ethnicity[as.character(pc$X.FID),2]
pc = pc %>%
  filter(!is.na(ethnic)) %>%
  mutate(tag = ifelse(ethnic %in% c("CHB","CHS","CDX","KHV"), ethnic, "This study"))
pc$tag = factor(pc$tag, levels = c("This study","CHB","CHS","CDX","KHV"))

pc$ethnic = factor(pc$ethnic, levels = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi",
                                         "Jing","Man","Hui","Tujia","Shui","Yi","Li","Menggu","Dai",
                                         "Chaoxian","Bai","She","Gaoshan","Hani","Zang","Vietnam","LaHu",
                                         "Qiang","Weiwuer",
                                         "CHB","CHS","CDX","KHV"))

pc =  pc %>% arrange(ethnic)

asian_palette <- c(
  "This study" = "#cccccc",
  "CHB"        = "#4393C3",
  "CHS"        = "#92C5DE",
  "CDX"        = "#F4A582",
  "KHV"        = "#D6604D"
)
p_asian = ggplot(pc, aes(x = PC1, y = -PC2, color = tag)) +
  geom_point() +
  labs(x = "PC1", y = "PC2") +
  scale_color_manual(name = "Population", values = asian_palette) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1))) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
    legend.position = c(0.8, 0.25),
    legend.spacing.x = unit(0.1, 'cm'),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9, face = "bold"),
    legend.background = element_rect(color = "#cccccc", fill = "white", linewidth = 0.5),
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(face = "bold", size = 10)
  )
tiff("01_03_east_asian_reference_pca.tiff", width = 1500, height = 1500, res = 300, units = "px",compression = "lzw")
p_asian
dev.off()

# City mean PC maps ----
theme_map <- function(...) {
  theme_minimal() +
    theme(legend.position = "right",
          plot.title = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 12)),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_blank(),
          panel.background = element_rect(fill = "transparent", colour = NA),
          plot.background = element_rect(fill = "transparent", colour = NA),
          panel.border = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank()
    )
}
starsnp_guangxi <- fread("starsnp.pc1_guangxi.txt")
guangxi_map     <- read_sf("450000_full.json")

guangxi_map <- guangxi_map %>%
  left_join(starsnp_guangxi, by = c("name" = "city")) %>%
  mutate(PC1 = -PC1)

pc1_min_gx <- min(guangxi_map$PC1, na.rm = TRUE)
pc1_max_gx <- max(guangxi_map$PC1, na.rm = TRUE)
p_guangxi_pc1 = ggplot() +
  geom_sf(data = guangxi_map, aes(fill = PC1), linewidth = 0.2, color = "gray40") +
  coord_sf(crs = "+proj=laea +lat_0=40 +lon_0=104") +
  theme_map() +
  guides(fill = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(1.5, "cm"))) +
  scale_fill_gradient2(
    name = "PC1",
    low = "#D95F02", mid = "#F4F3EF", high = alpha("#2B5C8F", 0.5), midpoint = 0,
    breaks = c(pc1_min_gx, pc1_max_gx),
    labels = c(sprintf("%.3f", pc1_min_gx), sprintf("%.3f", pc1_max_gx))) +
  theme_map() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = c(0.02, 0.02),
    legend.justification = c("left", "bottom"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.margin = margin(3, 3, 3, 3),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.spacing.y = unit(0.05, "cm")
  )
ggsave("01_04_guangxi_pc1_map.tiff", p_guangxi_pc1, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")
starsnp_guangxi <- fread("starsnp.pc3_guangxi.txt")
guangxi_map     <- read_sf("450000_full.json")

guangxi_map <- guangxi_map %>%
  left_join(starsnp_guangxi, by = c("name" = "city")) %>%
  mutate(PC1 = -PC1)

pc3_min_gx <- min(guangxi_map$PC3, na.rm = TRUE)
pc3_max_gx <- max(guangxi_map$PC3, na.rm = TRUE)
p_guangxi_pc3 = ggplot() +
  geom_sf(data = guangxi_map, aes(fill = PC3), linewidth = 0.2, color = "gray40") +
  coord_sf(crs = "+proj=laea +lat_0=40 +lon_0=104") +
  theme_map() +
  guides(fill = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(1.5, "cm"))) +
  scale_fill_gradient2(
    name = "PC2",
    low = "#D95F02", mid = "#F4F3EF", high = alpha("#2B5C8F", 0.5), midpoint = 0,
    breaks = c(pc3_min_gx, pc3_max_gx),
    labels = c(sprintf("%.3f", pc3_min_gx), sprintf("%.3f", pc3_max_gx))) +
  theme_map() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = c(0.02, 0.02),
    legend.justification = c("left", "bottom"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    legend.margin = margin(3, 3, 3, 3),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    legend.spacing.y = unit(0.05, "cm")
  )
ggsave("01_05_guangxi_pc2_map.tiff", p_guangxi_pc3, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# fStructure ----
library(ggplot2)
library(reshape2)
library(egg)
cohortName = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi","Jing","Man")
displayName = c("Han","Zhuang","Yao","Miao","Mulao","Dong","Maonan","Buyi","Jing","Manchu")
cohortN = c(40244,29994,1560,268,202,174,154,94,84,64)
ctlName = c("CHB","CHS","CDX","KHV")
ctlN = c(103, 105, 93, 99)

ctlX = list()
for(j in 1:length(ctlName))
{
  ctlX[[j]] = read.table(paste0(ctlName[j],".frq"),header = T)
}
M = nrow(ctlX[[j]])

Fst = matrix(NA, length(cohortName), length(ctlName))
for(i in 1:length(cohortName))
{
  X = read.table(paste0(cohortName[i],".frq"),header = T)
  for(j in 1:length(ctlName))
  {
    dt = cbind(ctlX[[j]], X)
    n1 = ctlN[j]
    n2 = cohortN[i]
    n = n1+n2
    p1 = dt[,5]
    p2 = dt[,11]
    # Change major and minor in p2
    changeA1 = which(dt[,3]!=dt[,9])
    p2[changeA1]=1-dt[changeA1,11]
    # average p
    pMean = n1*p1/n+n2*p2/n
    Fst[i,j] = mean( 2*( n1*(p1-pMean)^2 + n2*(p2-pMean)^2 ) /n/pMean/(1-pMean), na.rm = T)
  }
}

Fst_sc = t(apply(1/Fst, 1, function(x) {x/sum(x)}))
rownames(Fst_sc) = cohortName
colnames(Fst_sc) = ctlName
df = data.frame(cohortName, Fst_sc)
colnames(df)[-c(1)] = ctlName
df = melt(df, id.vars = "cohortName")

df$cohortName = factor(df$cohortName, levels = cohortName)
df$displayName = ifelse(df$cohortName=="Man","Manchu",as.character(df$cohortName))
df$displayName = factor(df$displayName, levels = displayName)
my_palette <- c("CHB" = "#4393C3", "CHS" = "#92C5DE", "CDX" = "#F4A582", "KHV" = "#D6604D")

p_fstructure = ggplot(df, aes(x = displayName, y = value, fill = variable)) +
  geom_bar(stat = 'identity', position = "stack", width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = my_palette) +
  labs(x = "Guangxi Cohorts", y = "Estimated Genetic Proportion", fill = "Reference (1KG)") +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.4, 'cm'),

    axis.line = element_line(colour = "#333333", linewidth = 0.5),
    axis.ticks = element_line(colour = "#333333"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, colour = "black", face = "plain"),
    axis.text.y = element_text(size = 10, colour = "black"),
    axis.title = element_text(size = 11, face = "bold"),

    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
  )
tiff("01_07_fstructure.tiff", width = 3000, height = 1500, res = 300, units = "px",compression = "lzw")
p_fstructure
dev.off()

# ADMIXTURE ----
# K=3 
mixdata <- read.table("Guangxi.qc2.prune01.3.Q")
fam_data <- read.table("Guangxi.qc2.prune01.fam", col.names = c("FID", "IID", "Father", "Mother", "Sex", "Pheno"))
load("guangxi-pheno-qc-nid-map.Rdata")

plot_df <- cbind(fam_data[, 1:2], mixdata) %>%
  select(-FID) %>%
  left_join(mapped_data %>% select(芯片号, Ethnic), by = c("IID" = "芯片号")) %>%
  filter(complete.cases(.)) %>%
  mutate(Ethnic = factor(ifelse(Ethnic %in% c("Han","Zhuang","Yao"), Ethnic, "Others"),
                         levels = c("Han","Zhuang","Yao","Others"))) %>%
  group_by(Ethnic) %>%
  arrange(desc(V1), desc(V2), .by_group = TRUE) %>%
  ungroup() %>%
  mutate(IID = factor(IID, levels = unique(IID))) %>%
  pivot_longer(cols = starts_with("V"), names_to = "Ancestry", values_to = "Proportion")

tiff("01_06_admixture_k3.tiff", width = 18, height = 5, units="in", res=300, compression = 'lzw')
ggplot(plot_df, aes(x = IID, y = Proportion, fill = Ancestry)) +
  geom_col(aes(fill = Ancestry), width = 1) +
  facet_grid(~Ethnic, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("#E41A1C", "#1CB1CE", "#E5B900")) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 12, face = "bold"),
    panel.grid = element_blank(),
    panel.spacing = unit(0.2, "lines"),
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text.x = element_text(angle = 0, size = 10, face = "bold"),
    legend.position = "right"
  ) +
  labs(x = "Individuals", y = "Ancestry Proportion", fill = "K=3")
dev.off()

# K=4 
mixdata <- read.table("Guangxi.qc2.prune01.4.Q")
fam_data <- read.table("Guangxi.qc2.prune01.fam", col.names = c("FID", "IID", "Father", "Mother", "Sex", "Pheno"))
load("guangxi-pheno-qc-nid-map.Rdata")

plot_df <- cbind(fam_data[, 1:2], mixdata) %>%
  select(-FID) %>%
  left_join(mapped_data %>% select(芯片号, Ethnic), by = c("IID" = "芯片号")) %>%
  filter(complete.cases(.)) %>%
  mutate(Ethnic = factor(ifelse(Ethnic %in% c("Han","Zhuang","Yao"), Ethnic, "Others"),
                         levels = c("Han","Zhuang","Yao","Others"))) %>%
  group_by(Ethnic) %>%
  arrange(desc(V1), desc(V2), .by_group = TRUE) %>%
  ungroup() %>%
  mutate(IID = factor(IID, levels = unique(IID))) %>%
  pivot_longer(cols = starts_with("V"), names_to = "Ancestry", values_to = "Proportion")

tiff("01_06_admixture_k4.tiff", width = 18, height = 5, units="in", res=300, compression = 'lzw')
ggplot(plot_df, aes(x = IID, y = Proportion, fill = Ancestry)) +
  geom_col(aes(fill = Ancestry), width = 1) +
  facet_grid(~Ethnic, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("#E41A1C", "#1CB1CE", "#E5B900", "#984EA3")) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 12, face = "bold"),
    panel.grid = element_blank(),
    panel.spacing = unit(0.2, "lines"),
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text.x = element_text(angle = 0, size = 10, face = "bold"),
    legend.position = "right"
  ) +
  labs(x = "Individuals", y = "Ancestry Proportion", fill = "K=4")
dev.off()
