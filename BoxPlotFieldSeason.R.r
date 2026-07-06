##############################################################################
# 0. Install + load packages -------------------------------------------------
##############################################################################
required_packages <- c(
  "ggplot2",
  "agricolae",
  "dplyr",
  "car",
  "RColorBrewer",
  "gtable",
  "grid",
  "ggnewscale",
  "showtext"
)

installed <- rownames(installed.packages())

for (pkg in required_packages) {
  if (!pkg %in% installed) {
    install.packages(pkg, dependencies = TRUE)
  }
}

library(ggplot2)
library(agricolae)
library(dplyr)
library(car)
library(RColorBrewer)
library(gtable)
library(grid)
library(ggnewscale)
library(showtext)

##############################################################################
# 1. Read data ---------------------------------------------------------------
##############################################################################
data_path <- "D:/ToleranceSusceptibility/ForThePaper/InputFilesForPlots/DiseaseAssayPlotInput.tsv"

Data <- read.delim(data_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

Data <- Data %>%
  mutate(
    Treatment = factor(trimws(Treatment), levels = c("Mock", "BP", "ASM")),
    Cultivar  = factor(Cultivar, levels = c("Enterprise", "NY-35", "Liberty", "PinkLady", "IdaRed", "Gala")),
    Status    = ifelse(Cultivar %in% c("Enterprise", "NY-35", "Liberty"),
                       "Tolerant", "Susceptible"),
    Status    = factor(Status, levels = c("Tolerant", "Susceptible"))
  )

font_add(
  family = "Arial",
  regular = "C:/Windows/Fonts/arial.ttf",
  bold    = "C:/Windows/Fonts/arialbd.ttf",
  italic  = "C:/Windows/Fonts/ariali.ttf",
  bolditalic = "C:/Windows/Fonts/arialbi.ttf"
)

showtext_auto()
##############################################################################
# 2. Statistics --------------------------------------------------------------
##############################################################################

# Overall ANOVA across all data (optional, for reporting)
model <- lm(Measurement ~ Treatment * Cultivar, data = Data)
anova_results <- Anova(model, type = 2)
print(anova_results)

# LSD letters calculated separately within each cultivar
lsd_letters <- Data %>%
  group_by(Cultivar) %>%
  group_modify(~{
    sub <- .x
    sub$Treatment <- factor(sub$Treatment, levels = levels(Data$Treatment))
    
    if (n_distinct(sub$Treatment) < 2) {
      return(
        sub %>%
          distinct(Treatment) %>%
          mutate(groups = "a")
      )
    }
    
    m <- lm(Measurement ~ Treatment, data = sub)
    lsd <- agricolae::LSD.test(m, "Treatment", alpha = 0.05, p.adj = "none", console = FALSE)
    
    out <- as.data.frame(lsd$groups)
    out$Treatment <- rownames(out)
    rownames(out) <- NULL
    
    out %>%
      dplyr::select(Treatment, groups)
  }) %>%
  ungroup()

# Bar heights and letter positions for each cultivar × treatment
boxplot_stats <- Data %>%
  group_by(Cultivar, Treatment) %>%
  summarise(
    Top = max(Measurement, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(lsd_letters, by = c("Cultivar", "Treatment")) %>%
  group_by(Cultivar) %>%
  mutate(
    LabelY = Top + 0.03 * diff(range(Data$Measurement[Data$Cultivar == first(Cultivar)], na.rm = TRUE))
  ) %>%
  ungroup()
##############################################################################
# 3. Colors ------------------------------------------------------------------
##############################################################################
color_palette <- brewer.pal(min(8, nlevels(Data$Treatment)), "Set2")
names(color_palette) <- levels(Data$Treatment)

status_palette <- c(
  "Tolerant" = "red",
  "Susceptible" = "green"
)

legend_df <- data.frame(
  Status = factor(c("Tolerant", "Susceptible"), levels = c("Tolerant", "Susceptible")),
  x = 1,
  y = 1
)

##############################################################################
# 4. Plot --------------------------------------------------------------------
##############################################################################
box_plot <- ggplot(Data, aes(x = Treatment, y = Measurement)) +
  
  geom_boxplot(
    aes(fill = Treatment),
    outlier.shape = NA,
    colour = "black",
    width = 0.6,
    linewidth = 0.9
  ) +
  
  geom_jitter(
    aes(fill = Treatment, color = Treatment),
    width = 0.2,
    size = 2,
    alpha = 0.8,
    shape = 21,
    stroke = 0.5
  ) +
  
  geom_text(
    data = boxplot_stats,
    aes(x = Treatment, y = LabelY, label = groups),
    vjust = 0,
    size = 5,
    color = "black",
    family = "Arial",
    inherit.aes = FALSE
  ) +
  
  facet_wrap(~ Cultivar, nrow = 1, strip.position = "bottom") +
  
  scale_fill_manual(values = color_palette, name = "Treatment") +
  scale_color_manual(
    values = color_palette,
    name = "Treatment",
    guide = guide_legend(override.aes = list(
      shape = 21, alpha = 1, size = 4, stroke = 0.5
    ))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  
  labs(
    title = "Disease Incidence Across Apple Cultivars by Treatment",
    x = "Treatment",
    y = "Disease (% infected flowers)"
  ) +
  
  theme_minimal(base_size = 14, base_family = "Arial") +
  theme(
    strip.text = element_text(size = 20, face = "bold", family = "Arial"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.position = "top",
    legend.title = element_text(size = 14, family = "Arial"),
    legend.text = element_text(size = 13, family = "Arial"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 15, colour = "black", family = "Arial"),
    axis.text.y = element_text(size = 15, colour = "black", family = "Arial"),
    axis.title.x = element_text(size = 20, colour = "black", family = "Arial"),
    axis.title.y = element_text(size = 20, colour = "black", family = "Arial"),
    panel.border = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", family = "Arial")
  )

##############################################################################
# 5. Add cultivar-group legend -----------------------------------------------
##############################################################################
box_plot <- box_plot +
  ggnewscale::new_scale_color() +
  geom_point(
    data = legend_df,
    aes(x = x, y = y, color = Status),
    inherit.aes = FALSE,
    alpha = 0,
    size = 4,
    show.legend = TRUE
  ) +
  scale_color_manual(
    values = status_palette,
    name = "Cultivar group",
    guide = guide_legend(override.aes = list(shape = 15, alpha = 1, size = 5))
  )

##############################################################################
# 6. Add borders -------------------------------------------------------------
##############################################################################
cultivar_border_colors <- c(
  "Enterprise" = "red",
  "NY-35"      = "red",
  "Liberty"    = "red",
  "PinkLady"   = "green",
  "IdaRed"     = "green",
  "Gala"       = "green"
)

add_facet_borders <- function(plot, border_colors) {
  gt <- ggplotGrob(plot)
  panel_ids <- which(grepl("^panel", gt$layout$name))
  
  for (i in seq_along(panel_ids)) {
    gt <- gtable::gtable_add_grob(
      gt,
      grid::rectGrob(gp = grid::gpar(fill = NA, col = border_colors[i], lwd = 2.5)),
      t = gt$layout$t[panel_ids[i]],
      l = gt$layout$l[panel_ids[i]],
      b = gt$layout$b[panel_ids[i]],
      r = gt$layout$r[panel_ids[i]],
      z = Inf
    )
  }
  gt
}

panel_border_cols <- unname(cultivar_border_colors[levels(Data$Cultivar)])
box_plot_grob <- add_facet_borders(box_plot, panel_border_cols)

grid::grid.newpage()
grid::grid.draw(box_plot_grob)

##############################################################################
# 7. Save PDF ----------------------------------------------------------------
##############################################################################
out_dir <- "D:/ToleranceSusceptibility/ForThePaper/FinalizedPlots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

save_path <- file.path(out_dir, "Disease_Assay_Boxplot.pdf")

pdf(file = save_path, width = 14, height = 8)
grid::grid.newpage()
grid::grid.draw(box_plot_grob)
dev.off()

message("Saved to: ", save_path)

##############################################################################
# 8. Save high-quality JPEG --------------------------------------------------
##############################################################################
jpeg_path <- file.path(out_dir, "Disease_Assay_Boxplot.jpg")

jpeg(
  filename = jpeg_path,
  width = 14,
  height = 8,
  units = "in",
  res = 100,
  quality = 100
)

grid::grid.newpage()
grid::grid.draw(box_plot_grob)
dev.off()

message("Saved JPEG to: ", jpeg_path)