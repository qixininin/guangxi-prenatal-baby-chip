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

# PC1 ----
prefix = "guangxi.tiantanimpute.rsq0.4.qc2"

i = 1
PC = paste0("PC",i)
glm <- fread(paste0(prefix, ".", PC, ".glm.linear"),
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
glm.qc = glm.qc %>% mutate(c_P = if_else(c_P == 0, 1e-320, c_P))

annodf = data.frame(SNP = c("1:207581354:A:G","3:150411384:A:AT","4:38762072:G:A","4:99414826:T:C","4:126304629:A:G",
                            "11:48136417:T:C","11:56467257:T:C","11:61772219:G:A","12:54193651:G:T",
                            "13:20189503:C:T","15:101365093:G:C","16:48224287:C:T","17:3967807:A:G"),
                    Gene = c("CR1","TSC22D2","TLR6-1-10 cluster","ADH7","rs4833340",
                             "PTPRJ","OR5M3","FADS2","SMUG1",
                             "GJB2","PCSK6","ABCC11","ATP2A3"))
p_pc1 <- plot_manhattan(glm.qc %>% select(`#CHROM`, POS, ID, c_P), chr="#CHROM", bp="POS", snp="ID", p="c_P",
                        annotate_df=annodf, highlight_snps=annodf$SNP)
ggsave("03_01_eigengwas_pc1_manhattan.tiff", p_pc1, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# PC3  ----
prefix = "guangxi.tiantanimpute.rsq0.4.qc2"

i = 3
PC = paste0("PC",i)
glm <- fread(paste0(prefix, ".", PC, ".glm.linear"),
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
glm.qc = glm.qc %>% mutate(c_P = if_else(c_P == 0, 1e-320, c_P))

annodf = data.frame(SNP = c("3:19491367:C:T",
                            "3:29137255:G:C",
                            "5:38378381:C:T",
                            "7:157399294:G:C",
                            "9:94615243:C:T",
                            "13:102814767:C:T",
                            "20:57217109:C:A"),
                    Gene = c("KCNH8;EFHB",
                             "RBMS3-AS3",
                             "EGFLAM",
                             "DNAJB6",
                             "FBP2;FBP1",
                             "ERCC5",
                             "BMP7"))
p_pc2 <- plot_manhattan(glm.qc %>% select(`#CHROM`, POS, ID, c_P), chr="#CHROM", bp="POS", snp="ID", p="c_P",
                        annotate_df=annodf, highlight_snps=annodf$SNP)
ggsave("03_02_eigengwas_pc2_manhattan.tiff", p_pc2, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# PC1 allele frequencies ----
starsnp = fread("starsnp.pc1.hg38.txt")
glm <- fread("guangxi.tiantanimpute.rsq0.4.qc2.PC1.glm.linear", select = c(1:5,7:9),
             col.names = c("chr", "pos", "ID", "REF", "ALT", "A1", "A2","A1_FREQ"))

setkey(starsnp, chr, pos)
setkey(glm, chr, pos)
merged <- glm[starsnp, nomatch = 0]

## determine effect allele beta
merged1 = merged %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, non_effect_allele, effect_allele, beta, p, genes) %>%
  mutate(beta = ifelse(A1 == effect_allele, beta, -beta)) %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, beta, p, genes)

fwrite(merged1, file = "starsnp.pc1.hg38.txt", sep = "\t")
fwrite(merged1 %>% select(ID), file = "starsnp.pc1.hg38.snp", sep = "\t")

load("guangxi-pheno-qc-nid-map.Rdata")
pc = fread("guangxi.tiantanimpute.rsq0.4.qc2.prune01.eigenvec")
starsnp = fread("starsnp.pc1.hg38.txt")
geno = read.table("starsnp.pc1.hg38.raw", header = T,check.names = F)

## replace uniqid with rsid
uniqid = sub("_[ACGT]+$", "", colnames(geno)[-(1:6)])
allele = sub("^.*_", "", colnames(geno)[-(1:6)])
rsid <- starsnp$rsID[match(uniqid, starsnp$ID)]
colnames(geno)[-(1:6)] <- paste(rsid, allele, sep = "_")
snpnum = length(rsid)

heatmap_china = mapped_data %>%
  select(芯片号, province) %>%
  left_join(pc %>% select(IID, PC1:PC5), by = c("芯片号"="IID")) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(province)) %>%
  group_by(province) %>%
  summarise(count = n(),
            across(PC1:PC5, ~ mean(.x, na.rm = TRUE)),
            across(all_of(colnames(geno)[-(1:6)]), ~ mean(.x, na.rm = TRUE) / 2))

heatmap_guangxi = mapped_data %>%
  select(芯片号, city) %>%
  left_join(pc %>% select(IID, PC1:PC5), by = c("芯片号"="IID")) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(city)) %>%
  group_by(city) %>%
  summarise(count = n(),
            across(PC1:PC5, ~ mean(.x, na.rm = TRUE)),
            across(all_of(colnames(geno)[-(1:6)]), ~ mean(.x, na.rm = TRUE) / 2))

fwrite(heatmap_china, file = "starsnp.pc1_china.txt", sep = "\t")
fwrite(heatmap_guangxi, file = "starsnp.pc1_guangxi.txt", sep = "\t")

# PC3 allele frequencies ----
starsnp = fread("starsnp.pc3.hg38.txt")
glm <- fread("guangxi.tiantanimpute.rsq0.4.qc2.PC3.glm.linear", select = c(1:5,7:9),
             col.names = c("chr", "pos", "ID", "REF", "ALT", "A1", "A2","A1_FREQ"))

setkey(starsnp, chr, pos)
setkey(glm, chr, pos)
merged <- glm[starsnp, nomatch = 0]

## determine effect allele beta
merged1 = merged %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, non_effect_allele, effect_allele, beta, p, genes) %>%
  mutate(beta = ifelse(A1 == effect_allele, beta, -beta)) %>%
  select(ID, rsID, chr, pos, REF, ALT, A1, A2, A1_FREQ, beta, p, genes)

fwrite(merged1, file = "starsnp.pc3.hg38.txt", sep = "\t")
fwrite(merged1 %>% select(ID), file = "starsnp.pc3.hg38.snp", sep = "\t")

load("guangxi-pheno-qc-nid-map.Rdata")
pc = fread("guangxi.tiantanimpute.rsq0.4.qc2.prune01.eigenvec")
starsnp = fread("starsnp.pc3.hg38.txt")
geno = read.table("starsnp.pc3.hg38.raw", header = T,check.names = F)

## replace uniqid with rsid
uniqid = sub("_[ACGT]+$", "", colnames(geno)[-(1:6)])
allele = sub("^.*_", "", colnames(geno)[-(1:6)])
rsid <- starsnp$rsID[match(uniqid, starsnp$ID)]
colnames(geno)[-(1:6)] <- paste(rsid, allele, sep = "_")
snpnum = length(rsid)

heatmap_china = mapped_data %>%
  select(芯片号, province) %>%
  left_join(pc %>% select(IID, PC1:PC5), by = c("芯片号"="IID")) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(province)) %>%
  group_by(province) %>%
  summarise(count = n(),
            across(PC1:PC5, ~ mean(.x, na.rm = TRUE)),
            across(all_of(colnames(geno)[-(1:6)]), ~ mean(.x, na.rm = TRUE) / 2))

heatmap_guangxi = mapped_data %>%
  select(芯片号, city) %>%
  left_join(pc %>% select(IID, PC1:PC5), by = c("芯片号"="IID")) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(city)) %>%
  group_by(city) %>%
  summarise(count = n(),
            across(PC1:PC5, ~ mean(.x, na.rm = TRUE)),
            across(all_of(colnames(geno)[-(1:6)]), ~ mean(.x, na.rm = TRUE) / 2))

fwrite(heatmap_china, file = "starsnp.pc3_china.txt", sep = "\t")
fwrite(heatmap_guangxi, file = "starsnp.pc3_guangxi.txt", sep = "\t")

# 1KG allele frequencies ----
library(data.table)
library(dplyr)
library(tidyr)

pfile <- "all_phase3"
remove_file <- "deg1_phase3.king.cutoff.out.id"

pops <- c("CHB", "CHS", "CDX", "KHV")

snp_pc1 <- fread("starsnp.pc1.hg38.txt", data.table = FALSE)
snp_pc3 <- fread("starsnp.pc3.hg38.txt", data.table = FALSE)

targets <- bind_rows(
  snp_pc1 %>% select(rsID, A1),
  snp_pc3 %>% select(rsID, A1)
) %>%
  mutate(rsID = trimws(rsID), A1 = toupper(trimws(A1))) %>%
  distinct()

extract_file <- "starsnp.rsID.txt"
writeLines(targets$rsID, extract_file)

for (pop in pops) {
  keep_file <- paste0(pop, ".keep")
  out_prefix <- pop

  status <- system2("plink2", args = c(
    "--pfile", shQuote(pfile),
    "--remove", shQuote(remove_file),
    "--keep", shQuote(keep_file),
    "--extract", shQuote(extract_file),
    "--freq",
    "--out", shQuote(out_prefix)
  ))

}

get_a1_freq <- function(a1, ref, alt, alt_freqs) {

  alleles <- strsplit(alt, ",", fixed = TRUE)[[1]]
  freqs <- suppressWarnings(as.numeric(strsplit(alt_freqs, ",", fixed = TRUE)[[1]]))

  if (isTRUE(a1 == ref)) return(1 - sum(freqs))
  idx <- match(a1, alleles)

  return(freqs[idx])
}

freq_list <- lapply(pops, function(pop) {
  af <- fread(paste0(pop, ".afreq"), data.table = FALSE) %>%
    transmute(rsID = ID, REF = toupper(REF), ALT = toupper(ALT),
              ALT_FREQS = as.character(ALT_FREQS))

  targets %>%
    left_join(af, by = "rsID") %>%
    mutate(
      Population = pop,
      A1_FREQ = mapply(get_a1_freq, A1, REF, ALT, ALT_FREQS),
      Status = case_when(
        is.na(REF) ~ "Not_found",
        is.na(A1_FREQ) ~ "Check_alleles_or_frequency",
        TRUE ~ "OK"
      )
    )
})

freq_long <- bind_rows(freq_list)

freq_table <- freq_long %>%
  select(rsID, A1, Population, A1_FREQ) %>%
  pivot_wider(names_from = Population, values_from = A1_FREQ) %>%
  select(rsID, A1, all_of(pops))

freq_table$pre <- with(freq_table, sprintf("(%.2f/%.2f/%.2f/%.2f)", CHB, CHS, KHV, CDX))
fwrite(freq_table, "starsnp.A1_frequency.1kg.csv")
