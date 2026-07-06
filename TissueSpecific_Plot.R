## ============================================================
## PR2/Tubulin relative expression (ddCq) bar plots
## Enterprise (E) vs Gala (G), split by Tissue (Flower/Leaf),
## comparing ASM vs Mock WITHIN each tissue only.
## Output: single PDF, two panels side by side, matched y-axis.
## ============================================================

## ---- 0. Setup ----
input_file  <- "/Users/jamesstandish/Downloads/TolerantvsSusceptible/TissueSpecificity/PlotInput.tsv"
output_pdf  <- "/Users/jamesstandish/Downloads/TolerantvsSusceptible/TissueSpecificity/PR2_TissueSpecificity_Barplots.pdf"

## ---- 1. Read data ----
df <- read.table(input_file, header = TRUE, sep = "\t",
                 stringsAsFactors = FALSE, check.names = FALSE)

## Expect columns: Sample, RelativeExpression
stopifnot(all(c("Sample", "RelativeExpression") %in% colnames(df)))

## ---- 2. Parse Sample names: Cultivar-Treatment-Tissue-Rep ----
parts <- do.call(rbind, strsplit(df$Sample, "-"))
df$Cultivar  <- factor(parts[, 1], levels = c("E", "G"),
                       labels = c("Enterprise", "Gala"))
df$Treatment <- factor(parts[, 2], levels = c("M", "A"),
                       labels = c("Mock", "ASM"))
df$Tissue    <- factor(parts[, 3], levels = c("F", "L"),
                       labels = c("Flower", "Leaf"))
df$Rep       <- parts[, 4]

## ---- 3. Summary stats (mean, SD, SE, n) per Cultivar x Tissue x Treatment ----
grp_key <- interaction(df$Cultivar, df$Tissue, df$Treatment, drop = TRUE)
agg_mean <- tapply(df$RelativeExpression, grp_key, mean)
agg_sd   <- tapply(df$RelativeExpression, grp_key, sd)
agg_n    <- tapply(df$RelativeExpression, grp_key, length)
agg_se   <- agg_sd / sqrt(agg_n)

summary_df <- data.frame(
  key       = names(agg_mean),
  mean      = as.numeric(agg_mean),
  se        = as.numeric(agg_se),
  n         = as.numeric(agg_n)
)
split_key <- do.call(rbind, strsplit(summary_df$key, "\\."))
summary_df$Cultivar  <- split_key[, 1]
summary_df$Tissue    <- split_key[, 2]
summary_df$Treatment <- split_key[, 3]

## ---- 4. Statistics: ASM vs Mock, WITHIN each Cultivar x Tissue only ----
## (no comparisons made across tissues or across cultivars)
run_test <- function(sub_df) {
  mock <- sub_df$RelativeExpression[sub_df$Treatment == "Mock"]
  asm  <- sub_df$RelativeExpression[sub_df$Treatment == "ASM"]
  if (length(mock) >= 2 && length(asm) >= 2) {
    tt <- t.test(asm, mock)
    return(tt$p.value)
  } else {
    return(NA)
  }
}

cultivars <- c("Enterprise", "Gala")
tissues   <- c("Flower", "Leaf")

pvals <- expand.grid(Cultivar = cultivars, Tissue = tissues,
                     stringsAsFactors = FALSE)
pvals$p <- mapply(function(cult, tis) {
  sub <- df[df$Cultivar == cult & df$Tissue == tis, ]
  run_test(sub)
}, pvals$Cultivar, pvals$Tissue)

## ---- 5. Assign significance letters WITHIN each Cultivar x Tissue block ----
## Only two groups (Mock, ASM) are ever compared, and only within the same
## tissue. If significant (p < 0.05) -> different letters (a vs b).
## If not significant -> same letter (a vs a).
## Letters are assigned independently per tissue block (not compared across
## tissues or across cultivars), so "b" in Flower does NOT imply anything
## about "b" in Leaf.
get_letters <- function(p) {
  if (is.na(p)) return(c(Mock = "a", ASM = "a"))
  if (p < 0.05) return(c(Mock = "a", ASM = "b"))
  return(c(Mock = "a", ASM = "a"))
}

letters_list <- lapply(seq_len(nrow(pvals)), function(i) {
  get_letters(pvals$p[i])
})
names(letters_list) <- paste(pvals$Cultivar, pvals$Tissue, sep = "_")

summary_df$letter <- mapply(function(cult, tis, trt) {
  letters_list[[paste(cult, tis, sep = "_")]][trt]
}, summary_df$Cultivar, summary_df$Tissue, summary_df$Treatment)

## ---- 6. Common y-axis limit across BOTH panels ----
## Now based on the raw points (not just mean+SE) since individual dots
## will be plotted on top of the bars and may exceed mean+SE.
y_max <- max(df$RelativeExpression, summary_df$mean + summary_df$se,
             na.rm = TRUE)
y_lim <- c(0, y_max * 1.15)   # extra headroom for letters/points

## ---- 7. Plotting function for one cultivar panel ----
mock_col   <- "grey75"
asm_col    <- "steelblue3"
point_col  <- "black"
set.seed(1)  # reproducible jitter

plot_cultivar_panel <- function(cultivar_name) {
  ## Order: Flower-Mock, Flower-ASM, Leaf-Mock, Leaf-ASM
  order_key <- c("Flower.Mock", "Flower.ASM", "Leaf.Mock", "Leaf.ASM")
  sub <- summary_df[summary_df$Cultivar == cultivar_name, ]
  sub$sort_key <- paste(sub$Tissue, sub$Treatment, sep = ".")
  sub <- sub[match(order_key, sub$sort_key), ]
  
  bar_cols <- ifelse(sub$Treatment == "Mock", mock_col, asm_col)
  
  ## bar positions with a gap between the two tissue groups
  bar_pos <- c(1, 2, 3.2, 4.2)
  
  ## Draw manually at custom x positions for spacing control
  plot(NA, xlim = c(0.3, 5.1), ylim = y_lim, axes = FALSE,
       xlab = "", ylab = "")
  bar_width <- 0.8
  rect(bar_pos - bar_width / 2, 0, bar_pos + bar_width / 2, sub$mean,
       col = bar_cols, border = "black")
  
  ## error bars
  arrows(bar_pos, sub$mean - sub$se, bar_pos, sub$mean + sub$se,
         angle = 90, code = 3, length = 0.05)
  
  ## individual data points, jittered horizontally within each bar
  for (i in seq_along(bar_pos)) {
    pts <- df$RelativeExpression[df$Cultivar == cultivar_name &
                                   df$Tissue == sub$Tissue[i] &
                                   df$Treatment == sub$Treatment[i]]
    jitter_x <- bar_pos[i] + runif(length(pts), -bar_width / 4, bar_width / 4)
    points(jitter_x, pts, pch = 21, bg = "white", col = point_col,
           cex = 0.9, lwd = 1)
  }
  
  ## significance letters above error bars (and above the highest point)
  label_y <- pmax(sub$mean + sub$se, sapply(seq_along(bar_pos), function(i) {
    max(df$RelativeExpression[df$Cultivar == cultivar_name &
                                df$Tissue == sub$Tissue[i] &
                                df$Treatment == sub$Treatment[i]])
  })) + (y_lim[2] * 0.04)
  text(bar_pos, label_y, labels = sub$letter, cex = 1.1, font = 2)
  
  ## axes
  axis(2, las = 1)
  mtext("Relative expression (PR2 / Tubulin, vs Mock)", side = 2, line = 2.6,
        cex = 0.85)
  
  ## tissue group labels (below treatment labels)
  axis(1, at = bar_pos, labels = rep(c("Mock", "ASM"), 2),
       tick = FALSE, line = 0, cex.axis = 0.85)
  axis(1, at = c(mean(bar_pos[1:2]), mean(bar_pos[3:4])),
       labels = c("Flower", "Leaf"), tick = FALSE, line = 1.6,
       cex.axis = 1, font = 2)
  
  ## light separator between tissue blocks
  abline(v = mean(bar_pos[2:3]), lty = 3, col = "grey60")
  
  box(bty = "l")
  title(main = cultivar_name, font.main = 2, cex.main = 1.2)
}

## ---- 8. Open PDF device and draw both panels side by side ----
pdf(output_pdf, width = 9, height = 5)

par(mfrow = c(1, 2), mar = c(5.5, 4.5, 3, 1.5), oma = c(0, 0, 2, 0))

plot_cultivar_panel("Enterprise")
plot_cultivar_panel("Gala")

## legend shared for both panels
legend("topright", legend = c("Mock", "ASM"), fill = c(mock_col, asm_col),
       bty = "n", cex = 0.9)

mtext("PR2 relative expression by tissue: Enterprise vs Gala",
      outer = TRUE, cex = 1.2, font = 2)

dev.off()

## ---- 9. Report test results in console ----
print(pvals)
cat("\nPDF saved to:", output_pdf, "\n")