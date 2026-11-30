library(dplyr)
library(data.table)
library(ggplot2)
library(ggrepel)

# Manhattan plot ----
plot_manhattan <- function(data,
                           chr="CHR", bp="BP", p="P", snp="SNP",
                           sig_level = 5e-8,
                           sugg_level = 5e-6,
                           downsample_prop = 0.05,
                           highlight_snps = NULL,
                           annotate_df = NULL,
                           colors = c("lightblue", "#084594")) {

  df <- data %>%
    dplyr::rename(CHR = !!sym(chr), BP = !!sym(bp), P = !!sym(p), SNP = !!sym(snp)) %>%
    filter(!is.na(P)) %>%
    mutate(logP = -log10(P))

  df_sig <- df %>% filter(P < sugg_level)
  df_nonsig <- df %>% filter(P >= sugg_level) %>% sample_frac(downsample_prop)
  df_plot <- bind_rows(df_sig, df_nonsig)

  data_cum <- df_plot %>%
    group_by(CHR) %>%
    summarise(max_bp = as.numeric(max(BP))) %>%
    mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
    select(CHR, bp_add)

  df_plot <- df_plot %>%
    inner_join(data_cum, by = "CHR") %>%
    mutate(BPcum = BP + bp_add)

  axis_set <- df_plot %>%
    group_by(CHR) %>%
    summarise(center = mean(BPcum))

  df_plot <- df_plot %>%
    mutate(is_highlight = ifelse(SNP %in% highlight_snps, "yes", "no"))

  if (!is.null(annotate_df)) {
    df_plot <- df_plot %>%
      left_join(annotate_df, by = "SNP")
  } else {
    df_plot$Gene <- NA
  }

  p_plot <- ggplot(df_plot, aes(x = BPcum, y = logP)) +
    geom_point(aes(color = as.factor(CHR)), alpha = 0.75, size = 0.8) +
    scale_color_manual(values = rep(colors, length(unique(axis_set$CHR)))) +
    geom_point(data = subset(df_plot, is_highlight == "yes"),
               color = "#FF8C00", size = 0.8, alpha = 0.9) +
    geom_hline(yintercept = -log10(sig_level), color = "red", linetype = "dashed", linewidth = 0.8) +
    geom_hline(yintercept = -log10(sugg_level), color = "grey40", linetype = "dashed", linewidth = 0.8) +
    geom_label_repel(aes(label = Gene),
                     size = 3.5,
                     box.padding = 0.5,
                     point.padding = 0.1,
                     segment.color = "black",
                     min.segment.length = 0.5,
                     max.overlaps = Inf,
                     na.rm = TRUE) +
    scale_x_continuous(label = axis_set$CHR, breaks = axis_set$center) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(x = "Chromosome", y = expression(-log[10](italic(P)))) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "none",
      panel.border = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.text.x = element_text(angle = 0, size = 10, vjust = 0.5)
    )

  return(p_plot)
}

prefix = "guangxi.tiantanimpute.rsq0.4.thalassemia.prevalence"

glm <- fread(paste0(prefix, ".glm.linear"),
             select = c("#CHROM", "POS", "ID", "REF", "ALT", "A1","BETA", "SE", "T_STAT", "P", "OBS_CT"),
             sep = "\t", header = TRUE, fill = TRUE, data.table = FALSE)
n = glm[1, "OBS_CT"]
glm.qc = glm %>%
  filter(P > 0) %>%
  mutate(POS = as.numeric(POS)) %>%
  mutate(chi = T_STAT^2)
lambda_gc = median(glm.qc$chi, na.rm = T) / qchisq(0.5, df = 1)
glm.qc$c_chi = glm.qc$chi / lambda_gc
glm.qc$c_P = pchisq(glm.qc$c_chi, df = 1, lower.tail = FALSE)

annodf = data.frame(SNP = c("2:156406354:G:A","2:186199755:A:C","3:90296325:C:T","3:93820813:A:T",
                            "4:97776014:G:A","5:85326266:G:A","6:26987971:C:A","7:65430169:T:C",
                            "9:1196586:A:G","10:56122547:C:T","12:114902775:C:T"),
                    Gene = c("NR4A2","ZC3H15","U3","NSUN3",
                             "STPG2","RBBP4P6","BTN family","ZNF117",
                             "rs1933041","ZWINT","rs1316804"))
p_4b = plot_manhattan(data = glm.qc %>% select(`#CHROM`, POS, c_P, ID), chr = "#CHROM", bp = "POS", p = "c_P", snp = "ID",
                      annotate_df = annodf, highlight_snps = annodf$SNP)
chr6_add <- p_4b$data$bp_add[p_4b$data$CHR == 6 | p_4b$data$CHR == "6"][1]
region_xmin <- 26987971-5e5 + chr6_add
region_xmax <- 27186895+5e5 + chr6_add
p_4b <- p_4b +
  annotate("rect", xmin = region_xmin, xmax = region_xmax,
           ymin = -Inf, ymax = Inf,
           fill = "#4CAF50", alpha = 0.25, color = "#4CAF50", linetype = "dashed", linewidth = 0.3)
p_4b$layers <- c(p_4b$layers[[length(p_4b$layers)]], p_4b$layers[-length(p_4b$layers)])
ggsave("06_01_regional_confirmation_manhattan.tiff", p_4b, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# ecological allele frequencies ----
starsnp = fread("starsnp.prevalence.hg38.txt")
glm <- fread("guangxi.tiantanimpute.rsq0.4.thalassemia.prevalence.glm.linear", select = c(1:5,7:9),
             col.names = c("chr", "pos", "ID", "REF", "ALT", "A1", "A2","A1_FREQ"))

setkey(starsnp, chr, pos)
setkey(glm, chr, pos)
merged <- glm[starsnp, nomatch = 0]

## determine effect allele beta
merged1 = merged %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, non_effect_allele, effect_allele, beta, p, genes) %>%
  mutate(beta = ifelse(A1 == effect_allele, beta, -beta)) %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, beta, p, genes)

fwrite(merged1, file = "starsnp.prevalence.hg38.txt", sep = "\t")
fwrite(merged1 %>% select(ID), file = "starsnp.prevalence.hg38.snp", sep = "\t")

load("guangxi-pheno-qc-nid-map.Rdata")
starsnp = fread("starsnp.prevalence.hg38.txt")
geno = read.table("starsnp.prevalence.hg38.raw", header = T,check.names = F)

## replace uniqid with rsid
uniqid = sub("_[ACGT]+$", "", colnames(geno)[-(1:6)])
allele = sub("^.*_", "", colnames(geno)[-(1:6)])
rsid <- starsnp$rsID[match(uniqid, starsnp$ID)]
colnames(geno)[-(1:6)] <- paste(rsid, allele, sep = "_")
snpnum = length(rsid)

heatmap_china = mapped_data %>%
  select(芯片号, province) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(province)) %>%
  group_by(province) %>%
  summarise(count = n(),
            across(2:(snpnum+2), ~ mean(.x, na.rm = TRUE) / 2))

heatmap_guangxi = mapped_data %>%
  select(芯片号, city) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(city)) %>%
  group_by(city) %>%
  summarise(count = n(),
            across(2:(snpnum+2), ~ mean(.x, na.rm = TRUE) / 2))

fwrite(heatmap_china, file = "starsnp.prevalence_china.txt", sep = "\t")
fwrite(heatmap_guangxi, file = "starsnp.prevalence_guangxi.txt", sep = "\t")
