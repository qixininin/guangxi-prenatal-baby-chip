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

# Maternal alpha thalassemia ----
prefix = "guangxi.tiantanimpute.rsq0.4.qc2.mom_alpha"

glm <- fread(paste0(prefix, ".glm.logistic"),
             select = c("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_FREQ","OR", "LOG(OR)_SE", "Z_STAT", "P", "OBS_CT"),
             sep = "\t", header = TRUE, fill = TRUE, data.table = FALSE)
colnames(glm)<-c("CHR","BP","SNP","REF","ALT","A1", "A1_FREQ", "BETA","SE","Z_STAT","P","OBS_CT")
n=glm[1,"OBS_CT"]
glm.qc = glm %>%
  filter(P > 0) %>%
  mutate(BP = as.numeric(BP)) %>%
  mutate(chi = Z_STAT^2)
lambda_gc = median(glm.qc$chi, na.rm = T)/qchisq(0.5, df = 1)
glm.qc$c_chi = glm.qc$chi/lambda_gc
glm.qc$c_P = pchisq(glm.qc$c_chi, df = 1, lower.tail = FALSE)
glm.qc = glm.qc %>% mutate(c_P = if_else(c_P == 0, 1e-320, c_P))

annodf = data.frame(SNP = c("16:340780:A:G"),
                    Gene = c("HBA1"))
p_4c = plot_manhattan(data = glm.qc %>% select(CHR, BP, SNP, c_P), p = "c_P",
                      annotate_df = annodf, highlight_snps = annodf$SNP)
ggsave("04_01_alpha_thalassemia_manhattan.tiff", p_4c, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# Maternal beta thalassemia ----
prefix = "guangxi.tiantanimpute.rsq0.4.qc2.mom_beta"

glm <- fread(paste0(prefix, ".glm.logistic"),
             select = c("#CHROM", "POS", "ID", "REF", "ALT", "A1", "A1_FREQ","OR", "LOG(OR)_SE", "Z_STAT", "P", "OBS_CT"),
             sep = "\t", header = TRUE, fill = TRUE, data.table = FALSE)
colnames(glm)<-c("CHR","BP","SNP","REF","ALT","A1", "A1_FREQ", "BETA","SE","Z_STAT","P","OBS_CT")
n=glm[1,"OBS_CT"]
glm.qc = glm %>%
  filter(P > 0) %>%
  mutate(BP = as.numeric(BP)) %>%
  mutate(chi = Z_STAT^2)
lambda_gc = median(glm.qc$chi, na.rm = T)/qchisq(0.5, df = 1)
glm.qc$c_chi = glm.qc$chi/lambda_gc
glm.qc$c_P = pchisq(glm.qc$c_chi, df = 1, lower.tail = FALSE)

annodf = data.frame(SNP = c("11:5339447:C:G"),
                    Gene = c("HBB"))
p_4d = plot_manhattan(data = glm.qc %>% select(CHR, BP, SNP, c_P), p = "c_P",
                      annotate_df = annodf, highlight_snps = annodf$SNP)
ggsave("04_02_beta_thalassemia_manhattan.tiff", p_4d, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")

# Fine mapping and allele frequencies by region ----
library(susieR)
library(data.table)

run_susie_finemapping <- function(logistic_file, ld_file, bim_file, start_pos, end_pos, sample_size) {
  gwas <- fread(logistic_file)
  bim <- fread(bim_file, header = FALSE)
  colnames(bim) <- c("CHR", "ID", "CM", "POS", "BIM_A1", "BIM_A2")
  region_gwas <- gwas[POS >= start_pos & POS <= end_pos]

  merged_data <- merge(bim, region_gwas, by = c("POS", "ID"), sort = FALSE)
  merged_data <- merged_data[order(match(merged_data$ID, bim$ID)), ]

  full_R <- as.matrix(fread(ld_file, header = FALSE))

  match_idx <- match(merged_data$ID, bim$ID)
  R <- full_R[match_idx, match_idx]

  R[is.na(R)] <- 0
  R <- (R + t(R)) / 2
  diag(R) <- 1

  delta <- 1e-3
  R <- (1 - delta) * R + delta * diag(nrow(R))

  merged_data$log_or <- log(merged_data$OR)
  merged_data$se <- merged_data$`LOG(OR)_SE`

  set.seed(12345)
  fitted <- susie_rss(bhat = merged_data$log_or,
                      shat = merged_data$se,
                      R = R,
                      n = sample_size,
                      L = 10,
                      max_iter = 500)

  sum_fitted <- summary(fitted)

  result_summary <- merged_data[, c("ID", "POS", "REF", "ALT", "A1", "OMITTED", "A1_FREQ", "OR", "LOG(OR)_SE", "P")]
  result_summary$PIP <- fitted$pip

  result_summary$cs_id <- NA
  cs_sets <- fitted$sets$cs
  if (!is.null(cs_sets)) {
    for (i in seq_along(cs_sets)) {
      snp_indices <- cs_sets[[i]]
      result_summary$cs_id[snp_indices] <- paste0("CS_", i)
    }
  }

  result_summary <- result_summary[order(-result_summary$PIP), ]

  return(list(fit = fitted, summary = result_summary, cs_details = sum_fitted))
}

######## alpha
alpha_result <- run_susie_finemapping(
    logistic_file = "guangxi.tiantanimpute.rsq0.4.qc2.mom_alpha.glm.logistic",
    ld_file = "alpha.region.ld",
    bim_file = "alpha.region.bim",
    start_pos = 1,
    end_pos = 661244,
    sample_size = 70643
)
starsnp = alpha_result$summary[!is.na(alpha_result$summary$cs_id), ]
fwrite(starsnp, file = "starsnp.alpha.hg38.txt", sep = "\t")
fwrite(starsnp %>% select(ID), file = "starsnp.alpha.hg38.snp", sep = "\t")

load("guangxi-pheno-qc-nid-map.Rdata")
starsnp = fread("starsnp.alpha.hg38.txt")
geno = read.table("starsnp.alpha.hg38.raw", header = T,check.names = F)

snp_cols <- colnames(geno)[-(1:6)]
snpnum = length(snp_cols)

heatmap_china = mapped_data %>%
  select(芯片号, province) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(province)) %>%
  group_by(province) %>%
  summarise(count = n(), across(all_of(snp_cols), ~ mean(.x, na.rm = TRUE) / 2), .groups = "drop")

heatmap_guangxi = mapped_data %>%
  select(芯片号, city) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(city)) %>%
  group_by(city) %>%
  summarise(count = n(), across(all_of(snp_cols), ~ mean(.x, na.rm = TRUE) / 2), .groups = "drop")

fwrite(heatmap_china, file = "starsnp.alpha_china.txt", sep = "\t")
fwrite(heatmap_guangxi, file = "starsnp.alpha_guangxi.txt", sep = "\t")

######## beta
beta_result <- run_susie_finemapping(
    logistic_file = "guangxi.tiantanimpute.rsq0.4.qc2.mom_beta.glm.logistic",
    ld_file = "beta.region.ld",
    bim_file = "beta.region.bim",
    start_pos = 4839447,
    end_pos = 5839447,
    sample_size = 70643
)
starsnp = beta_result$summary[!is.na(beta_result$summary$cs_id), ]
fwrite(starsnp, file = "starsnp.beta.hg38.txt", sep = "\t")
fwrite(starsnp %>% select(ID), file = "starsnp.beta.hg38.snp", sep = "\t")

load("guangxi-pheno-qc-nid-map.Rdata")
starsnp = fread("starsnp.beta.hg38.txt")
geno = read.table("starsnp.beta.hg38.raw", header = T,check.names = F)

snp_cols <- colnames(geno)[-(1:6)]
snpnum = length(snp_cols)

heatmap_china = mapped_data %>%
  select(芯片号, province) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(province)) %>%
  group_by(province) %>%
  summarise(count = n(), across(all_of(snp_cols), ~ mean(.x, na.rm = TRUE) / 2), .groups = "drop")

heatmap_guangxi = mapped_data %>%
  select(芯片号, city) %>%
  left_join(geno %>% select(-FID, -PAT, -MAT, -SEX, -PHENOTYPE), by = c("芯片号"= "IID")) %>%
  filter(!is.na(city)) %>%
  group_by(city) %>%
  summarise(count = n(), across(all_of(snp_cols), ~ mean(.x, na.rm = TRUE) / 2), .groups = "drop")

fwrite(heatmap_china, file = "starsnp.beta_china.txt", sep = "\t")
fwrite(heatmap_guangxi, file = "starsnp.beta_guangxi.txt", sep = "\t")

# Risk allele frequency and elevation ----
library(sf)
map_objects <- new.env()
load("Figure1ab.Rdata", envir = map_objects)
elevation <- terra::rast("Guangxi_elevation.tif")
gx_cities <- map_objects$p_guangxi$layers[[1]]$data %>%
  select(name) %>%
  st_transform(terra::crs(elevation))

elevation_3km <- terra::aggregate(elevation, fact = 3, fun = "mean", na.rm = TRUE)
gx_contours <- terra::as.contour(elevation_3km, levels = c(500, 1000)) %>%
  st_as_sf() %>%
  st_intersection(st_union(st_geometry(st_make_valid(gx_cities)))) %>%
  mutate(level = factor(level, levels = c(500, 1000), labels = c("500", "1,000")))

plot_frequency_altitude <- function(city_table, frequency_col, variant, allele) {
  map_data <- gx_cities %>%
    left_join(select(city_table, city, frequency = all_of(frequency_col)),
              by = c("name" = "city"), relationship = "one-to-one")

  ggplot() +
    geom_sf(data = map_data, aes(fill = frequency), colour = NA) +
    geom_sf(data = gx_contours, aes(linetype = level, colour = level),
            linewidth = 0.25, alpha = 0.95) +
    geom_sf(data = map_data, fill = NA, colour = "#516773", linewidth = 0.24) +
    scale_fill_gradientn(paste(allele, "allele frequency"),
                         colours = c("#FFF7E7", "#FCEACD", "#F5D7AF", "#EDC493", "#DFA378"),
                         limits = c(0.09, 0.15), breaks = c(0.09, 0.11, 0.13, 0.15),
                         labels = scales::label_percent(accuracy = 1)) +
    scale_linetype_manual("Elevation (m)", values = c("500" = "22", "1,000" = "solid")) +
    scale_colour_manual("Elevation (m)", values = c("500" = "#71808A", "1,000" = "#414E58")) +
    guides(fill = guide_colourbar(order = 1),
           linetype = guide_legend(order = 2), colour = guide_legend(order = 2)) +
    coord_sf(expand = FALSE, datum = NA) +
    labs(title = variant) +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
          plot.background = element_rect(fill = "transparent", colour = NA),
          legend.position = "bottom", legend.box = "horizontal",
          legend.title.position = "top", legend.title = element_text(size = 8),
          legend.text = element_text(size = 7), legend.key.height = grid::unit(2, "mm"),
          legend.margin = margin(1, 2, 1, 2), legend.box.spacing = grid::unit(1, "mm"))
}

p_alpha_altitude <- plot_frequency_altitude(fread("starsnp.alpha_guangxi.txt"),
                                            "16:394956:G:A_A", "rs59676334 (G>A)", "A")
ggsave("04_03_alpha_rs59676334_A_frequency_guangxi.tiff", p_alpha_altitude, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")
p_beta_altitude <- plot_frequency_altitude(fread("starsnp.beta_guangxi.txt"),
                                           "11:5339447:C:G_G", "rs74644253 (C>G)", "G")
ggsave("04_04_beta_rs74644253_G_frequency_guangxi.tiff", p_beta_altitude, width = 8, height = 5, units = "in", dpi = 300, compression = "lzw")
