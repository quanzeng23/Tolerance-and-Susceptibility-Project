##############################################################################
# 0. Install + load packages -------------------------------------------------
##############################################################################
required_packages <- c(
  "ggplot2",
  "dplyr",
  "readr",
  "emmeans",
  "multcompView",
  "RColorBrewer",
  "purrr",
  "agricolae"
)

# Install any missing packages
installed <- rownames(installed.packages())
for (pkg in required_packages) {
  if (!pkg %in% installed) {
    install.packages(pkg, dependencies = TRUE)
  }
}

##############################################################################
# 1. Load libraries ----------------------------------------------------------
##############################################################################
library(ggplot2)
library(dplyr)
library(readr)
library(emmeans)
library(multcompView)
library(RColorBrewer)
library(purrr)
library(agricolae)   # needed for LSD.test

##############################################################################
# 2. Read data ---------------------------------------------------------------
##############################################################################
data_path <- "/Users/jamesstandish/Downloads/TolerantvsSusceptible/ForThePaper/InputFilesForPlots/qPCRData_InputDataFile.tsv"

qpcr_df <- read_tsv(data_path, show_col_types = FALSE) %>%
  mutate(
    Day = factor(Day,
                 levels = c("0", "2", "4_NoEa"),
                 labels = c("Day 0", "Day 2", "Day 4")),
    Treatment = factor(trimws(Treatment), levels = c("Mock", "BP", "ASM")),
    Cultivar = factor(Cultivar)
  ) %>%
  filter(Day != "4_WithEa")   # keep this only if that level still exists in your file

##############################################################################
# 3. Plotting function -------------------------------------------------------
##############################################################################
plot_mock_normalized <- function(out_name = "qPCR_MockNormalized") {
  
  cultivar_order <- c("Enterprise", "NY-35", "Liberty", "Gala", "Pink Lady", "Ida Red")
  
  # Normalize each Cultivar × Day to its own Mock mean
  df <- qpcr_df %>%
    group_by(Cultivar, Day) %>%
    mutate(
      MockMean = mean(PR2_Expression[Treatment == "Mock"], na.rm = TRUE),
      NormExpression = PR2_Expression / MockMean
    ) %>%
    ungroup() %>%
    mutate(
      Cultivar = factor(Cultivar, levels = cultivar_order)
    )
  
  get_letters <- function(sub) {
    sub$Treatment <- factor(sub$Treatment, levels = levels(df$Treatment))
    
    if (length(unique(sub$Treatment)) < 2) {
      return(sub %>%
               group_by(Treatment) %>%
               summarise(
                 mean_expression = mean(NormExpression, na.rm = TRUE),
                 sd_expression   = sd(NormExpression, na.rm = TRUE),
                 .groups = "drop"
               ) %>%
               mutate(.group = "a",
                      y_pos = mean_expression + sd_expression * 1.2))
    }
    
    model <- lm(NormExpression ~ Treatment, data = sub)
  lsd_res <- agricolae::LSD.test(model, "Treatment",alpha = 0.05, console = FALSE, p.adj = "none")
    
    lsd_labels <- as.data.frame(lsd_res$groups)
    lsd_labels$Treatment <- rownames(lsd_labels)
    rownames(lsd_labels) <- NULL
    
    lsd_labels$Treatment <- factor(lsd_labels$Treatment, levels = levels(sub$Treatment))
    
    summary_df <- sub %>%
      group_by(Treatment) %>%
      summarise(
        mean_expression = mean(NormExpression, na.rm = TRUE),
        sd_expression   = sd(NormExpression, na.rm = TRUE),
        .groups = "drop"
      )
    
    summary_df$Treatment <- factor(summary_df$Treatment, levels = levels(sub$Treatment))
    
    summary_df %>%
      left_join(lsd_labels %>% dplyr::select(Treatment, groups), by = "Treatment") %>%
      rename(.group = groups) %>%
      mutate(y_pos = mean_expression + sd_expression * 1.2)
  }
  
  plot_data <- df %>%
    group_by(Cultivar, Day) %>%
    group_modify(~ get_letters(.x)) %>%
    ungroup()
  
  num_treatments <- nlevels(df$Treatment)
  color_palette <- RColorBrewer::brewer.pal(min(8, num_treatments), "Set2")
  names(color_palette) <- levels(df$Treatment)
  
  dodge <- position_dodge(width = 0.8)
  
  cultivar_order <- c("Enterprise", "NY-35", "Liberty", "Gala", "Pink Lady", "Ida Red")
  cultivar_breaks <- seq(1.5, length(cultivar_order) - 0.5, by = 1)
  
  p <- ggplot(plot_data, aes(x = Cultivar, y = mean_expression, fill = Treatment)) +
    geom_vline(xintercept = cultivar_breaks, linetype = "dashed", linewidth = 0.5, color = "grey50") +
    geom_col(position = dodge, width = 0.7, color = "black") +
    geom_errorbar(aes(ymin = mean_expression - sd_expression,
                      ymax = mean_expression + sd_expression),
                  width = 0.2, position = dodge) +
    geom_jitter(data = df,
                aes(x = Cultivar, y = NormExpression, color = Treatment),
                size = 2, alpha = 0.6,
                position = dodge,
                inherit.aes = FALSE) +
    geom_text(aes(y = y_pos, label = .group),
              position = dodge, vjust = 0,
              size = 5, family = "Helvetica") +
    facet_wrap(~Day, nrow = 1) +
    scale_fill_manual(values = color_palette) +
    scale_color_manual(values = color_palette) +
    labs(
      title = "PR2 Expression - Mock-normalized within each Cultivar × Day",
      y = "Expression relative to Mock",
      x = "Cultivar"
    ) +
    theme_minimal(base_family = "Helvetica") +
    theme(
      strip.text = element_text(size = 16, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "black"),
      legend.position = "top",
      axis.text = element_text(size = 12, colour = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_text(size = 16),
      plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
      panel.border = element_rect(linewidth = 1, fill = NA, color = "black")
    )
  
  out_dir <- "/Users/jamesstandish/Downloads/TolerantvsSusceptible/ForThePaper/InputFilesForPlots/Trash"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  save_path <- file.path(out_dir, paste0(out_name, ".pdf"))
  
  pdf(save_path, width = 14, height = 8, family = "Helvetica")
  print(p)
  dev.off()
  
  message("Saved to: ", save_path)

  # ---- save as high-quality JPEG ----
  jpeg_path <- file.path(out_dir, paste0(out_name, ".jpg"))
  jpeg(filename = jpeg_path, width = 14, height = 8, units = "in", res = 2000)
  print(p)
  dev.off()
  message("Saved JPEG to: ", jpeg_path)
}
##############################################################################
# 4. Run plot ---------------------------------------------------------------
##############################################################################
plot_mock_normalized()