library(dplyr)
library(data.table)
library(ggplot2)
# LD decay ----
prefix = "Guangxi.qc2"
ld <- read.table(paste0(prefix, ".ld"), header = TRUE)
ld <- ld %>% mutate(dist_kb = abs(BP_A - BP_B) / 1000)

ld_summary <- ld %>%
  dplyr::mutate(bin = cut(dist_kb, breaks = seq(0, max(dist_kb), by = 10))) %>%
  group_by(bin) %>%
  summarise(mean_r2 = mean(R2, na.rm = TRUE),
            mid = mean(dist_kb, na.rm = TRUE))

p_decay = ggplot(ld_summary, aes(x = mid, y = mean_r2)) +
  geom_line(color = "grey80") +
  geom_point(color = "orange", size = 0.7) +
  labs(x = "Distance (kb)", y = expression(mean~r^2)) +
  theme_classic()
ggsave("02_01_ld_decay.tiff", p_decay, width = 5, height = 5, units = "in", dpi = 300, compression = "lzw")

# LD regression ----
library(dplyr)
library(ggplot2)
library(scales)

files <- c(
  "Guangxi" = "guangxi.ukbcommon.xldr",
  "UKB White" = "UKBW.xldr",
  "UKB Black" = "UKBB.xld"
)
highlight_chr <- c(11)
point_size <- 7
point_color <- "#639FD0"
highlight_color <- "#EE7D29"

read_intra <- function(file, population) {
  x <- read.table(file, header = TRUE, stringsAsFactors = FALSE)
  required <- c("Tagi", "SNPi", "Tagj", "SNPj", "rsq")
  x <- x %>%
    filter(Tagi == Tagj) %>%
    transmute(Population = population, Chr = as.integer(sub("^chr", "", Tagi)),
              SNPi = SNPi, SNPj = SNPj, rsq = rsq) %>%
    filter(Chr %in% 1:22) %>%
    arrange(Chr)
  mutate(x, snp_1 = 1 / SNPi)
}

plot_df <- bind_rows(lapply(names(files), function(pop) read_intra(files[[pop]], pop)))
plot_df$Population <- factor(plot_df$Population, levels = names(files))

snp_check <- plot_df %>% group_by(Chr) %>% summarise(n_counts = n_distinct(SNPi), .groups = "drop")

fit_list <- lapply(split(plot_df, plot_df$Population), function(d) lm(rsq ~ snp_1, data = d))

reg_stats <- bind_rows(lapply(names(fit_list), function(pop) {
  fit <- fit_list[[pop]]
  s <- summary(fit)
  ci <- confint(fit)

  data.frame(
    Population = pop,
    N_chr = nobs(fit),
    Intercept = unname(coef(fit)[1]),
    Slope = unname(coef(fit)[2]),
    Slope_lower = ci[2, 1],
    Slope_upper = ci[2, 2],
    R2 = s$r.squared,
    P = s$coefficients[2, 4]
  )
}))

reg_stats <- reg_stats %>%
  mutate(
    Population = factor(Population, levels = names(files)),
    equation = sprintf("y = %.3g %s %.3g x", Intercept, ifelse(Slope >= 0, "+", "-"), abs(Slope)),
    statistics = sprintf("italic(R)^2 == %.3f * ',' ~~ italic(P) == %s", R2, formatC(P, format = "e", digits = 2))
  )

ci_values <- unlist(lapply(fit_list, function(fit) {
  predict(fit, interval = "confidence")[, c("lwr", "upr")]
}))
y_range <- range(c(plot_df$rsq, ci_values))
y_span <- diff(y_range)
y_limits <- c(y_range[1] - 0.08 * y_span, y_range[2] + 0.35 * y_span)
x_range <- range(plot_df$snp_1)
label_x <- x_range[1] + 0.03 * diff(x_range)

pop_colors <- c("Guangxi" = "#D55E00", "UKB White" = "#0072B2", "UKB Black" = "#009E73")

legend_labels <- setNames(
  sprintf("%s\ny = %.5f %s %.3g x, R² = %.2f", reg_stats$Population,
          reg_stats$Intercept, ifelse(reg_stats$Slope >= 0, "+", "-"),
          abs(reg_stats$Slope), reg_stats$R2),
  as.character(reg_stats$Population)
)

p_reg <- ggplot(plot_df, aes(x = snp_1, y = rsq, color = Population, fill = Population)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, level = 0.95, alpha = 0.10, linewidth = 1, key_glyph = "path") +
  geom_point(size = 2.5, alpha = 0.65) +
  scale_color_manual(values = pop_colors, breaks = names(files), labels = legend_labels[names(files)]) +
  scale_fill_manual(values = pop_colors, guide = "none") +
  scale_x_continuous(labels = label_number(scale = 1e6, accuracy = 0.1), breaks = breaks_pretty(n = 5), expand = expansion(mult = c(0.05, 0.06))) +
  scale_y_continuous(labels = label_number(accuracy = 0.0001), expand = expansion(mult = c(0.06, 0.10))) +
  labs(x = expression("1/Number of SNPs (" * 10^{-6} * ")"), y = "Intra-chromosome LD", color = NULL) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2.5), ncol = 1)) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.03, 1),
    legend.justification = c(0, 1),
    legend.direction = "vertical",
    legend.title = element_blank(),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 10, hjust = 0, vjust = -2, lineheight = 1.15, margin = margin(l = 5)),
    legend.key.width = grid::unit(0.8, "cm"),
    legend.key.height = grid::unit(0.85, "cm"),
    legend.key.spacing.y = grid::unit(0.15, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    axis.text = element_text(color = "black"),
    plot.margin = margin(8, 12, 8, 8)
  )

ggsave("02_02_chromosome_ld_regression.tiff", p_reg, width = 5, height = 5, units = "in", dpi = 300, compression = "lzw")

# Within-chromosome LD across 22 autosomes ----
library(circlize)

dat <- read.table("guangxi.tiantanimpute.rsq0.4.qc2_1000.xldr", header = TRUE, sep = "\t",
                  quote = "", comment.char = "", stringsAsFactors = FALSE,
                  colClasses = c("character", "NULL", "character", "NULL", "numeric", "NULL", "NULL", "NULL"))
dat <- dat[sub("_.*", "", dat$Tagi) == sub("_.*", "", dat$Tagj), ]

parse_tag <- function(x) {
  pieces <- strsplit(as.character(x), "_", fixed = TRUE)
  chromosome <- suppressWarnings(as.integer(vapply(pieces, `[`, character(1), 1L)))
  block <- suppressWarnings(as.integer(vapply(pieces, `[`, character(1), 2L)))
  list(chromosome = chromosome, block = block)
}

tag_i <- parse_tag(dat$Tagi)
tag_j <- parse_tag(dat$Tagj)
rsq <- dat$rsq
rm(dat)

color_fun <- circlize::colorRamp2(c(-8, -6, -4, -2, 0), c("#440154", "#3B528B", "#21918C", "#5EC962", "#FDE725"))

draw_chromosome <- function(chromosome) {
  rows <- which(tag_i$chromosome == chromosome & tag_j$chromosome == chromosome & !is.na(tag_i$block) & !is.na(tag_j$block))

  n <- max(tag_i$block[rows], tag_j$block[rows], na.rm = TRUE)

  panel <- matrix("#FFFFFF", nrow = n, ncol = n)
  keep <- rows[is.finite(rsq[rows])]
  values <- rsq[keep]
  score <- rep(-8, length(values))
  positive <- values > 0
  score[positive] <- log10(values[positive])
  score <- pmax(-8, pmin(0, score))
  fills <- color_fun(score)

  bi <- tag_i$block[keep]
  bj <- tag_j$block[keep]
  panel[cbind(bi, bj)] <- fills
  panel[cbind(bj, bi)] <- fills

  list(raster = as.raster(panel), blocks = n)
}

chrom_panels <- lapply(1:22, draw_chromosome)
names(chrom_panels) <- as.character(1:22)

draw_square <- function(p, chromosome, column, y, side, large = FALSE) {
  x <- 1.00 + column * 0.80
  panel <- chrom_panels[[as.character(chromosome)]]

  label_y <- if (large || y > 1) y + side + 0.07 else y - 0.075
  label <- if (large) paste0("chr", chromosome) else as.character(chromosome)

  p +
    annotation_raster(panel$raster, xmin = x, xmax = x + side, ymin = y, ymax = y + side, interpolate = FALSE) +
    annotate("rect", xmin = x, xmax = x + side, ymin = y, ymax = y + side, fill = NA,
             color = if (large) "#E94B35" else "#B8C2CC", linewidth = if (large) 0.4 else 0.2) +
    annotate("text", x = x + side / 2, y = label_y, label = label,
             size = if (large) 3.0 else 2.5, fontface = "bold",
             color = if (large) "#D94735" else "#39424E")
}

# Panel layout
small <- 0.62
large <- 2 * small + 0.18
y_bottom <- 0.75
y_top <- y_bottom + small + 0.18

p_ld <- ggplot()

# Upper row
for (k in 0:4) p_ld <- draw_square(p_ld, k + 1L, k, y_top, small)
p_ld <- draw_square(p_ld, 6L, 5, y_bottom, large, large = TRUE)
for (k in 0:3) p_ld <- draw_square(p_ld, k + 7L, k + 7L, y_top, small)
p_ld <- draw_square(p_ld, 11L, 11, y_bottom, large, large = TRUE)
p_ld <- draw_square(p_ld, 12L, 13, y_top, small)

# Lower row
for (k in 0:4) p_ld <- draw_square(p_ld, k + 13L, k, y_bottom, small)
for (k in 0:3) p_ld <- draw_square(p_ld, k + 18L, k + 7L, y_bottom, small)
p_ld <- draw_square(p_ld, 22L, 13, y_bottom, small)

legend_x <- 12.25
legend_y <- y_bottom
legend_h <- large
legend_w <- 0.18

# Legend data
legend_df <- data.frame(value = seq(-8, 0, length.out = 128),
                        legend_x = 12.25, legend_y = y_bottom, legend_w = 0.18, legend_h = large)

legend_df$xmin <- legend_df$legend_x
legend_df$xmax <- legend_df$legend_x + legend_df$legend_w
legend_df$ymin <- legend_df$legend_y + (seq_len(nrow(legend_df)) - 1) * legend_df$legend_h / nrow(legend_df)
legend_df$ymax <- legend_df$legend_y + seq_len(nrow(legend_df)) * legend_df$legend_h / nrow(legend_df)
legend_df$color <- color_fun(legend_df$value)

# Legend border
legend_box <- legend_df[1, ]
legend_box$ymin <- legend_box$legend_y
legend_box$ymax <- legend_box$legend_y + legend_box$legend_h

# Legend ticks
ticks <- data.frame(value = c(-8, -6, -4, -2, 0))
ticks$y <- legend_df$legend_y[1] + (ticks$value + 8) / 8 * legend_df$legend_h[1]
ticks$x <- legend_df$legend_x[1] + legend_df$legend_w[1]
ticks$xend <- ticks$x + 0.04
ticks$label_x <- ticks$x + 0.09

# Legend title
legend_label <- data.frame(x = 13.63, y = legend_df$legend_y[1] + legend_df$legend_h[1] / 2,
                           label = "log[10](r^2)")

# Add legend
p_ld <- p_ld +
  geom_rect(data = legend_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = color), color = NA) +
  scale_fill_identity() +
  geom_rect(data = legend_box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, color = "#AAB2BC", linewidth = 0.2) +
  geom_segment(data = ticks, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.2, color = "#39424E") +
  geom_text(data = ticks, aes(x = label_x, y = y, label = value), hjust = 0, size = 2.5, color = "#39424E") +
  geom_text(data = legend_label, aes(x = x, y = y, label = label), parse = TRUE, angle = 90,
            size = 2.8, color = "#39424E") +
  coord_fixed(ratio = 1, xlim = c(0.85, 13.85), ylim = c(0.55, 2.38), expand = FALSE) +
  theme_void() +
  theme(plot.margin = margin(1, 1, 1, 1))

ggsave("02_03_cross_chromosome_ld.tiff", p_ld, width = 13, height = 2, units = "in", dpi = 300, compression = "lzw")
