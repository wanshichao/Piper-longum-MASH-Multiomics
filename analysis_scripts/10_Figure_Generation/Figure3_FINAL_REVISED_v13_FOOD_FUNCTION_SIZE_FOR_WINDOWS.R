# ================================================================
# Figure 3 - FINAL SUBMISSION LAYOUT REVISION
#
# Locked scientific content:
#   A  Biba-target activity across hepatocytes
#   B  Biba activity differs among hepatocyte states [TRUE REDRAW]
#   C  Clean-state trajectory
#   D  Formal pseudotime ordering
#   E  Biba activity along the trajectory
#   F  Dynamic gene modules across pseudotime
#   G  Module trajectories + functional enrichment
#   H  TF-regulatory programs across pseudotime
#
# Design changes:
#   - B: half-violin/raincloud + box summary + patient means +
#        compact Biba-high lollipop.
#   - G: receives a taller mechanism sidebar so labels are readable.
#   - H: use the full-width regulon heatmap as the main regulatory
#        summary; the many tiny TF curves are not forced into the main
#        figure and can remain supplementary.
#   - Header strips and white space are minimized.
#
# Interpretation boundaries:
#   - Biba score is a transcriptomic signature, not treatment response.
#   - Pseudotime is relative state ordering, not elapsed biological time.
#   - No monotonic-response or causal differentiation claim is made.
# ================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(magick)
})

if (!requireNamespace("pdftools", quietly = TRUE)) {
  stop("Install once: install.packages('pdftools')")
}

PROJECT <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
RESULTS <- file.path(PROJECT, "results")
OUT <- file.path(
  RESULTS, "_FINAL_SUBMISSION_REVISED",
  "Figure3_FINAL_V13_FOOD_FUNCTION_SIZE"
)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

norm_path <- function(x) gsub("\\\\", "/", x)

COL_TEXT <- "#26323C"
COL_SUB  <- "#6D7780"
COL_LOW  <- "#7892A6"
COL_MID  <- "#E7D1A4"
COL_HIGH <- "#C36F4B"

theme_pub <- function(base_size = 8.2) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.title = element_text(
        size = base_size + 0.6, face = "bold",
        colour = COL_TEXT, margin = margin(b = 2)
      ),
      plot.subtitle = element_text(
        size = base_size - 1.0, colour = COL_SUB,
        margin = margin(b = 2)
      ),
      axis.title = element_text(size = base_size - 0.1, colour = COL_TEXT),
      axis.text = element_text(size = base_size - 0.8, colour = COL_TEXT),
      legend.title = element_text(size = base_size - 0.9, face = "bold"),
      legend.text = element_text(size = base_size - 1.0),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.5, face = "bold"),
      plot.margin = margin(1.5, 2.5, 1.5, 2.5)
    )
}

# ------------------------------------------------
# Historical-panel helpers
# ------------------------------------------------
all_figs <- list.files(
  RESULTS,
  recursive = TRUE,
  full.names = TRUE,
  pattern = "\\.(pdf|png|tif|tiff)$",
  ignore.case = TRUE
)
all_figs <- all_figs[file.exists(all_figs)]

find_panel <- function(filenames, prefer = NULL, reject = NULL) {
  hits <- all_figs[tolower(basename(all_figs)) %in% tolower(filenames)]

  if (!is.null(reject) && length(hits)) {
    hits <- hits[!grepl(reject, norm_path(hits), ignore.case = TRUE)]
  }
  if (!length(hits)) {
    stop("Panel not found: ", paste(filenames, collapse = " | "))
  }

  score <- rep(0, length(hits))
  if (!is.null(prefer)) {
    for (i in seq_along(prefer)) {
      score <- score +
        grepl(prefer[i], norm_path(hits), ignore.case = TRUE) *
        (1000 - i * 25)
    }
  }

  score <- score +
    grepl(
      "formal_pseudotime_main_figure_lock|ADVANCED_SC_REPAIR_RERUN_V2|FINAL_TIER1_MECHANISTIC_UPDATE|AUTHORITATIVE|v12_final_polish|v2_polished",
      norm_path(hits), ignore.case = TRUE
    ) * 40 -
    grepl(
      "old|backup|draft|failed|superseded|qc|audit",
      norm_path(hits), ignore.case = TRUE
    ) * 500

  hits[order(-score, norm_path(hits))][1]
}

crop_fraction <- function(img, left=0, right=0, top=0, bottom=0) {
  info <- image_info(img)[1, ]
  x <- round(info$width * left)
  y <- round(info$height * top)
  w <- round(info$width * (1 - left - right))
  h <- round(info$height * (1 - top - bottom))
  if (w <= 20 || h <= 20) return(img)

  image_crop(
    img,
    geometry_area(width = w, height = h, x_off = x, y_off = y)
  )
}

render_panel <- function(
  path,
  density = 720,
  crop = c(left=0,right=0,top=0,bottom=0),
  border = 1
) {
  ext <- tolower(tools::file_ext(path))

  if (ext == "pdf") {
    tmp <- paste0(tempfile("fig3v31_"), "_%d.%s")
    conv <- suppressMessages(
      pdftools::pdf_convert(
        path,
        format = "png",
        pages = 1,
        dpi = density,
        filenames = tmp,
        verbose = FALSE
      )
    )
    img <- image_read(conv[1])[1]
    unlink(conv)
  } else {
    img <- image_read(path)[1]
  }

  img <- image_background(img, "white", flatten = TRUE)
  img <- image_trim(img, fuzz = 8)

  cf <- c(left=0,right=0,top=0,bottom=0)
  cf[names(crop)] <- crop
  img <- crop_fraction(
    img,
    cf["left"], cf["right"], cf["top"], cf["bottom"]
  )

  if (border > 0) {
    img <- image_border(img, "white", paste0(border, "x", border))
  }

  rasterGrob(as.raster(img), interpolate = TRUE)
}

as_panel <- function(path, crop = c(left=0,right=0,top=0,bottom=0)) {
  wrap_elements(
    full = render_panel(path, crop = crop)
  ) &
    theme(
      plot.margin = margin(0,0,0,0),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

mini_header <- function(tag, title, size = 8.8, left_mm = 1) {
  # Wrap titles for the narrow C/D/E three-column panels.
  full_label <- if (nzchar(tag)) paste0(tag, "   ", title) else title
  wrap_width <- if (tag %in% c("C", "D", "E")) 22 else if (tag == "F") 30 else 54
  label_text <- paste(strwrap(full_label, width = wrap_width), collapse = "\\n")
  ggplot() +
    annotate(
      "text", x = 0, y = 0.50, label = label_text,
      hjust = 0, vjust = 0.5, lineheight = 0.92,
      family = "Arial", fontface = "bold",
      size = size / 2.845, colour = COL_TEXT
    ) +
    xlim(0,1) + ylim(0,1) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0,1,1,left_mm))
}

compact_block <- function(body, tag, title, frac = 0.035) {
  wrap_plots(
    list(mini_header(tag, title), body),
    ncol = 1,
    heights = c(frac, 1 - frac)
  )
}

# ================================================================
# SOURCE LOCK
# ================================================================

srcA <- find_panel(
  c(
    "PanelC_Biba_target_activity_UMAP_v12.pdf",
    "PanelC_Biba_target_activity_UMAP_v12.png"
  ),
  prefer = c(
    "Figure2_scRNA_Biba_mapping_NatureStyle_v12_final_polish",
    "v12_final_polish"
  )
)

srcC <- find_panel(
  c(
    "Fig18E_A_clean_Monocle3_trajectory_by_clean_state.pdf",
    "Fig18E_A_clean_Monocle3_trajectory_by_clean_state.png",
    "Fig18D_A_Monocle3_trajectory_by_clean_state.pdf",
    "Fig18D_A_Monocle3_trajectory_by_clean_state.png"
  ),
  prefer = c(
    "result18E_formal_pseudotime_main_figure_lock",
    "result18D_formal_Monocle3_hepatocyte_pseudotime"
  )
)

srcD <- find_panel(
  c(
    "Fig18E_B_clean_Monocle3_trajectory_by_pseudotime.pdf",
    "Fig18E_B_clean_Monocle3_trajectory_by_pseudotime.png",
    "Fig18D_B_Monocle3_trajectory_by_pseudotime.pdf",
    "Fig18D_B_Monocle3_trajectory_by_pseudotime.png"
  ),
  prefer = c(
    "result18E_formal_pseudotime_main_figure_lock",
    "result18D_formal_Monocle3_hepatocyte_pseudotime"
  )
)

srcE <- find_panel(
  c(
    "Fig18E_C_clean_Monocle3_trajectory_by_Biba_score.pdf",
    "Fig18E_C_clean_Monocle3_trajectory_by_Biba_score.png",
    "Fig18D_C_Monocle3_trajectory_by_Biba_score.pdf",
    "Fig18D_C_Monocle3_trajectory_by_Biba_score.png"
  ),
  prefer = c(
    "result18E_formal_pseudotime_main_figure_lock",
    "result18D_formal_Monocle3_hepatocyte_pseudotime"
  )
)

# ================================================================
# TRUE-REPLOT DATA SOURCES (locked by v10c source audit)
# ================================================================

F_TABLE <- file.path(
  RESULTS,
  "scRNA",
  "result18F_pseudotime_mechanism_module_dynamics",
  "tables",
  "Step18F_pseudotime_decile_mechanism_module_dynamics_long.csv"
)

G_TABLE <- file.path(
  RESULTS,
  "_ADVANCED_SC_REPAIR_RERUN_V2",
  "02_Pseudotime_Modules",
  "pseudotime_selected_module_enrichment.csv"
)

G_TREND_TABLE <- file.path(
  RESULTS,
  "_ADVANCED_SC_REPAIR_RERUN_V2",
  "02_Pseudotime_Modules",
  "pseudotime_module_temporal_scores.csv"
)

G_AXIS_MAP <- file.path(
  RESULTS,
  "_ADVANCED_SC_REPAIR_RERUN_V2",
  "02_Pseudotime_Modules",
  "pseudotime_selected_module_axis_map.csv"
)

H_TABLE <- file.path(
  RESULTS,
  "scRNA",
  "result18I_TF_regulon_activity_along_Monocle3_pseudotime",
  "tables",
  "Step18I_TF_regulon_activity_by_pseudotime_decile.csv"
)

H_META <- file.path(
  RESULTS,
  "scRNA",
  "result18I_TF_regulon_activity_along_Monocle3_pseudotime",
  "tables",
  "Step18I_selected_TFs_for_manuscript_interpretation.csv"
)

for (f in c(F_TABLE, G_TABLE, G_TREND_TABLE, G_AXIS_MAP, H_TABLE, H_META)) {
  if (!file.exists(f)) stop("Required audited source missing: ", f)
}

read_tab <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    data.table::fread(path, data.table = FALSE, showProgress = FALSE)
  } else {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
}

# ================================================================
# A - LOCKED BIBA UMAP
# ================================================================
pA <- compact_block(
  as_panel(
    srcA,
    crop = c(left=.025, right=.07, top=.10, bottom=.035)
  ),
  "A",
  "Biba-target activity across hepatocytes",
  frac = .090
)

# ================================================================
# B - NATURE-STYLE PATIENT-LEVEL DISTRIBUTION
#
# Cleaner than the previous colored boxes:
#   - neutral patient-level boxplots
#   - faint individual sample points
#   - colored mean diamond as the visual summary
#   - compact Biba-high lollipop at right
# ================================================================

state_file <- file.path(
  RESULTS,
  "scRNA",
  "result18E_formal_pseudotime_main_figure_lock",
  "tables",
  "Step18E_state_level_pseudotime_Biba_lock_table.csv"
)

long_file <- file.path(
  RESULTS,
  "scRNA",
  "result5_step4_clean_subcluster_score_tables",
  "Clean_subcluster_Biba_score_long.csv"
)

if (!file.exists(state_file)) stop("Missing: ", state_file)
if (!file.exists(long_file)) stop("Missing: ", long_file)

state <- read.csv(state_file, stringsAsFactors = FALSE, check.names = FALSE)

if (requireNamespace("data.table", quietly = TRUE)) {
  long <- data.table::fread(
    long_file,
    select = c(
      "Sample_for_analysis","subcluster_state",
      "ScoreType","Score","CellType"
    ),
    data.table = FALSE
  )
} else {
  long <- read.csv(long_file, stringsAsFactors = FALSE, check.names = FALSE)
  long <- long[, c(
    "Sample_for_analysis","subcluster_state",
    "ScoreType","Score","CellType"
  )]
}

score_type <- if ("Biba_total_score1" %in% unique(long$ScoreType)) {
  "Biba_total_score1"
} else if ("Biba_total_UCell" %in% unique(long$ScoreType)) {
  "Biba_total_UCell"
} else {
  stop("No total Biba score found.")
}

long <- long[
  long$CellType == "Hepatocyte" &
    long$ScoreType == score_type &
    long$subcluster_state %in% state$clean_state,
  , drop = FALSE
]
long$Biba_score_z <- as.numeric(scale(long$Score))

pat <- aggregate(
  Biba_score_z ~ Sample_for_analysis + subcluster_state,
  long, mean
)

pretty_map <- c(
  "Core hepatocytes" = "Core",
  "Lipid/xenobiotic metabolism hepatocytes" = "Lipid/xeno",
  "Lipid metabolism hepatocytes" = "Lipid",
  "Stress/inflammatory hepatocytes" = "Stress/inflam.",
  "Acute-phase stress hepatocytes" = "Acute stress",
  "Acute-phase inflammatory hepatocytes" = "Acute inflam.",
  "Acute-phase hepatocytes" = "Acute phase",
  "Stress/hypoxia hepatocytes" = "Stress/hypoxia",
  "Cycling hepatocytes" = "Cycling"
)

state$state_label <- unname(pretty_map[state$clean_state])
if ("clean_state_short" %in% names(state)) {
  state$state_label[is.na(state$state_label)] <-
    state$clean_state_short[is.na(state$state_label)]
}
state$state_label[is.na(state$state_label)] <-
  state$clean_state[is.na(state$state_label)]

if (!("Biba_high_fraction_percent" %in% names(state))) {
  state$Biba_high_fraction_percent <- 100 * state$Biba_high_fraction
}

# Sort by the locked state-level mean Biba score.
state <- state[order(state$mean_Biba_score_z, decreasing = TRUE), ]
label_order <- state$state_label

pat <- merge(
  pat,
  state[, c(
    "clean_state","state_label",
    "mean_Biba_score_z","Biba_high_fraction_percent"
  )],
  by.x = "subcluster_state",
  by.y = "clean_state",
  all.x = TRUE
)

pat$state_label <- factor(pat$state_label, levels = rev(label_order))
state$state_label <- factor(state$state_label, levels = rev(label_order))

score_lim <- max(abs(state$mean_Biba_score_z), na.rm = TRUE)
if (!is.finite(score_lim) || score_lim <= 0) score_lim <- 1

# Mean summary for a single colored marker per state.
mean_df <- unique(
  state[, c("state_label","mean_Biba_score_z")]
)

pB_box <- ggplot(
  pat,
  aes(x = Biba_score_z, y = state_label)
) +
  geom_boxplot(
    width = .48,
    outlier.shape = NA,
    linewidth = .45,
    fill = "#F3F4F4",
    colour = "#53606A"
  ) +
  geom_jitter(
    width = 0,
    height = .085,
    size = .78,
    alpha = .42,
    colour = "#42505A"
  ) +
  geom_point(
    data = mean_df,
    aes(
      x = mean_Biba_score_z,
      y = state_label,
      fill = mean_Biba_score_z
    ),
    inherit.aes = FALSE,
    shape = 23,
    size = 3.4,
    colour = "white",
    stroke = .55
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = .30,
    colour = "#A5ADB2"
  ) +
  scale_fill_gradient2(
    low = COL_LOW,
    mid = "#F5F2EC",
    high = COL_HIGH,
    midpoint = 0,
    limits = c(-score_lim, score_lim),
    guide = "none"
  ) +
  labs(
    x = "Patient-level mean Biba score z",
    y = NULL
  ) +
  theme_pub(8.0) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 7.0),
    plot.margin = margin(1, 3, 1, 3)
  )

pB_frac <- ggplot(
  state,
  aes(
    x = Biba_high_fraction_percent,
    y = state_label
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = Biba_high_fraction_percent,
      yend = state_label
    ),
    linewidth = 1.05,
    colour = "#D6DBDE",
    lineend = "round"
  ) +
  geom_point(
    aes(fill = mean_Biba_score_z),
    shape = 21,
    size = 3.8,
    colour = "white",
    stroke = .5
  ) +
  geom_text(
    aes(label = sprintf("%.0f%%", Biba_high_fraction_percent)),
    hjust = -.20,
    size = 2.0,
    family = "Arial",
    colour = COL_TEXT
  ) +
  scale_fill_gradient2(
    low = COL_LOW,
    mid = "#F5F2EC",
    high = COL_HIGH,
    midpoint = 0,
    limits = c(-score_lim, score_lim),
    name = "Mean\nscore z"
  ) +
  scale_x_continuous(
    limits = c(
      0,
      max(50, max(state$Biba_high_fraction_percent, na.rm = TRUE) + 8)
    ),
    breaks = c(0, 20, 40),
    expand = c(0,0)
  ) +
  labs(x = "Biba-high (%)", y = NULL) +
  theme_pub(8.0) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    legend.position = "right",
    legend.key.height = unit(6.5, "mm"),
    plot.margin = margin(1, 4, 1, 0)
  )

pA <- compact_block(
  as_panel(
    srcA,
    crop = c(left = .015, right = .025, top = .08, bottom = .025)
  ),
  "A",
  "Biba-target activity",
  frac = .090
)

pB <- compact_block(
  wrap_plots(
    list(pB_box, pB_frac),
    nrow = 1,
    widths = c(.80, .20)
  ),
  "B",
  "State-specific Biba activity",
  frac = .090
)

# ================================================================
# C-D-E TRAJECTORY BAND
# ================================================================
pC <- compact_block(
  as_panel(
    srcC,
    crop = c(left=.02,right=.22,top=.12,bottom=.02)
  ),
  "C",
  "Hepatocyte-state trajectory",
  frac = .145
)

pD <- compact_block(
  as_panel(
    srcD,
    crop = c(left=.02,right=.03,top=.12,bottom=.02)
  ),
  "D",
  "Formal pseudotime",
  frac = .145
)

pE <- compact_block(
  as_panel(
    srcE,
    crop = c(left=.02,right=.03,top=.12,bottom=.02)
  ),
  "E",
  "Biba activity on trajectory",
  frac = .145
)

trajectory_band <- wrap_plots(
  list(pC,pD,pE),
  nrow = 1,
  widths = c(1.02,1,1.05)
)

# ================================================================
# RICH BIOINFORMATICS SOURCE PANELS
#
# Reviewer-driven decision:
# The simplified F/G in v17 lost too much biological information and
# created large white space.  Restore the richer, previously validated
# module-level results that the user preferred:
#   F = selected dynamic-gene-module heatmap
#   G1 = representative module trajectories
#   G2 = functional identity / enrichment of dynamic modules
#
# These are existing vector results from the advanced scRNA repair run;
# no new pseudotime inference is performed.
# ================================================================

srcF_rich <- find_panel(
  c(
    "Pseudotime_Module_H_selected_module_heatmap.pdf",
    "Pseudotime_Module_H_selected_module_heatmap.png"
  ),
  prefer = "ADVANCED_SC_REPAIR_RERUN_V2"
)

srcGtrend_rich <- find_panel(
  c(
    "Pseudotime_Module_G_selected_module_trends.pdf",
    "Pseudotime_Module_G_selected_module_trends.png"
  ),
  prefer = "ADVANCED_SC_REPAIR_RERUN_V2"
)

srcGenrich_rich <- find_panel(
  c(
    "Pseudotime_Module_I_selected_module_enrichment.pdf",
    "Pseudotime_Module_I_selected_module_enrichment.png"
  ),
  prefer = "ADVANCED_SC_REPAIR_RERUN_V2"
)

# ================================================================
# F - DYNAMIC GENE MODULES ACROSS PSEUDOTIME
#
# Restore the information-rich heatmap that directly shows:
#   gene-level dynamic patterns,
#   selected modules,
#   pseudotime-bin structure.
#
# This is substantially more appropriate than giving four mechanism
# curves an entire manuscript row.
# ================================================================

pF_body <- as_panel(
  srcF_rich,
  crop = c(left=.010, right=.012, top=.090, bottom=.025)
) & theme(
  aspect.ratio = 1,
  plot.margin = margin(1, 2, 1, 7)
)

pF_header <- mini_header(
  "F",
  "Dynamic gene modules across pseudotime",
  size = 8.8,
  left_mm = 1
)

# Keep the F title aligned with A/C/H, but inset ONLY the square heatmap body.
# This creates a small visual gutter without shifting the title or the whole F panel.
pF_body_inset <- wrap_plots(
  list(plot_spacer(), pF_body),
  nrow = 1,
  widths = c(.055, .945)
)

pF <- wrap_plots(
  list(pF_header, pF_body_inset),
  ncol = 1,
  heights = c(.12, .88)
)

# ================================================================
# G - PROGRAM CARDS: TRAJECTORY + FUNCTION IN THE SAME SUBPANEL
#
# v25 failure:
#   - top trajectories and bottom enrichment were separated into two
#     wide blocks, producing empty left space and a stretched visual axis;
#   - the scientific link "trajectory -> function" was visually broken.
#
# v26 correction:
#   - each biological program is one self-contained card;
#   - trajectory is shown above its own top enrichment terms;
#   - four cards are arranged 2 x 2;
#   - all trajectory cards share one y scale for direct comparison;
#   - enrichment legends are collected once for the whole G panel.
# ================================================================

gtrend <- read_tab(G_TREND_TABLE)
genr   <- read_tab(G_TABLE)

needed_trend <- c("module","bin","score","n_genes")
miss <- setdiff(needed_trend, names(gtrend))
if (length(miss)) stop("G trend table missing: ", paste(miss, collapse=", "))

needed_enr <- c(
  "Description","RichFactor","p.adjust","Count",
  "module","axis"
)
miss <- setdiff(needed_enr, names(genr))
if (length(miss)) stop("G enrichment table missing: ", paste(miss, collapse=", "))

gtrend$module <- as.numeric(gtrend$module)
gtrend$bin    <- as.numeric(gtrend$bin)
gtrend$score  <- as.numeric(gtrend$score)

genr$module     <- as.numeric(genr$module)
genr$RichFactor <- as.numeric(genr$RichFactor)
genr$p.adjust   <- as.numeric(genr$p.adjust)
genr$Count      <- as.numeric(genr$Count)

selected_modules <- c(2,4,6,11,17)
gtrend <- gtrend[gtrend$module %in% selected_modules, , drop=FALSE]
genr   <- genr[genr$module %in% selected_modules, , drop=FALSE]

if (!nrow(gtrend)) stop("No selected-module temporal scores found for G.")
if (!nrow(genr)) stop("No selected-module enrichment rows found for G.")

program_from_module <- function(m) {
  ifelse(
    m %in% c(2,4), "Metabolic/homeostatic",
    ifelse(
      m == 6, "Inflammation/stress",
      ifelse(
        m == 11, "ECM/fibrosis + immune",
        ifelse(m == 17, "ECM/fibrosis", NA_character_)
      )
    )
  )
}

program_suffix <- c(
  "Metabolic/homeostatic" = "M2 + M4",
  "Inflammation/stress" = "M6",
  "ECM/fibrosis + immune" = "M11",
  "ECM/fibrosis" = "M17"
)

program_levels <- c(
  "Metabolic/homeostatic",
  "Inflammation/stress",
  "ECM/fibrosis + immune",
  "ECM/fibrosis"
)

program_cols <- c(
  "Metabolic/homeostatic" = "#5D829D",
  "Inflammation/stress" = "#B76559",
  "ECM/fibrosis + immune" = "#9B7662",
  "ECM/fibrosis" = "#8E7596"
)

# ----- combine M2 and M4 only for the presentation-level metabolic card -----
gtrend$program <- program_from_module(gtrend$module)
gtrend <- gtrend[!is.na(gtrend$program), , drop=FALSE]

gprog <- aggregate(
  score ~ program + bin,
  gtrend,
  mean,
  na.rm=TRUE
)
gprog$program <- factor(gprog$program, levels=program_levels)

# Shared y scale across all four cards.
yr <- range(gprog$score, na.rm=TRUE)
ypad <- max(diff(yr) * .10, .20)
shared_y <- c(
  floor((yr[1] - ypad) * 2) / 2,
  ceiling((yr[2] + ypad) * 2) / 2
)

# ----- enrichment preparation -----
genr <- genr[
  is.finite(genr$RichFactor) &
    is.finite(genr$p.adjust) &
    is.finite(genr$Count) &
    !is.na(genr$Description),
  ,
  drop=FALSE
]
genr$program <- program_from_module(genr$module)
genr <- genr[!is.na(genr$program), , drop=FALSE]
genr$logFDR <- -log10(pmax(genr$p.adjust, 1e-12))

short_term <- function(x) {
  z <- as.character(x)
  z <- gsub("^HALLMARK_", "", z)
  z <- gsub("^REACTOME_", "", z)
  z <- gsub("^GOBP_", "", z)
  z <- gsub("_", " ", z)
  z <- gsub(
    "TNFA SIGNALING VIA NFKB",
    "TNF-alpha / NF-kB signaling",
    z, ignore.case=TRUE
  )
  z <- gsub(
    "PLASMA LIPOPROTEIN ASSEMBLY",
    "Plasma lipoprotein assembly",
    z, ignore.case=TRUE
  )
  z <- gsub(
    "microtubule cytoskeleton organization involved in mitosis",
    "Mitotic microtubule organization",
    z, ignore.case=TRUE
  )
  z <- gsub(
    "microtubule cytoskeleton organization",
    "Microtubule organization",
    z, ignore.case=TRUE
  )
  z <- gsub(
    "regulation of immune response",
    "Immune-response regulation",
    z, ignore.case=TRUE
  )
  z <- gsub("\\s+", " ", z)
  trimws(z)
}

# Top two unique terms per program for the main figure.
g_enr_top <- do.call(
  rbind,
  lapply(split(genr, genr$program), function(dd) {
    dd <- dd[order(dd$p.adjust, -dd$RichFactor), , drop=FALSE]
    dd <- dd[!duplicated(dd$Description), , drop=FALSE]
    head(dd, 2)
  })
)

g_enr_top$term <- vapply(
  g_enr_top$Description,
  short_term,
  character(1)
)
g_enr_top$term <- vapply(
  g_enr_top$term,
  function(z) paste(strwrap(z, width=14), collapse="\n"),
  character(1)
)

count_range <- range(g_enr_top$Count, na.rm=TRUE)
fdr_range   <- range(g_enr_top$logFDR, na.rm=TRUE)

size_breaks <- pretty(count_range, n=3)
size_breaks <- size_breaks[
  size_breaks >= count_range[1] &
  size_breaks <= count_range[2] &
  size_breaks > 0
]
if (length(size_breaks) < 2) {
  size_breaks <- unique(round(
    quantile(g_enr_top$Count, probs=c(.25,.5,.75), na.rm=TRUE)
  ))
}

make_program_card <- function(program_name) {

  dd_tr <- gprog[
    as.character(gprog$program) == program_name,
    ,
    drop=FALSE
  ]

  dd_en <- g_enr_top[
    g_enr_top$program == program_name,
    ,
    drop=FALSE
  ]
  dd_en$term <- factor(dd_en$term, levels=rev(dd_en$term))

  p_tr <- ggplot(
    dd_tr,
    aes(x=bin, y=score)
  ) +
    geom_hline(
      yintercept=0,
      colour="#B9C0C4",
      linewidth=.28
    ) +
    geom_line(
      colour=program_cols[[program_name]],
      linewidth=.50,
      alpha=.55
    ) +
    geom_smooth(
      method="loess",
      span=.60,
      se=FALSE,
      colour=program_cols[[program_name]],
      linewidth=1.00
    ) +
    geom_point(
      colour=program_cols[[program_name]],
      size=1.15,
      alpha=.72
    ) +
    scale_x_continuous(
      breaks=c(1,10,20,30),
      expand=expansion(mult=c(.02,.02))
    ) +
    scale_y_continuous(
      limits=shared_y,
      breaks=pretty(shared_y, n=4),
      expand=expansion(mult=c(.02,.02))
    ) +
    labs(
      x=NULL,
      y=NULL
    ) +
    theme_pub(6.9) +
    theme(
      axis.text=element_text(size=5.4),
      axis.title=element_blank(),
      plot.margin=margin(0,1,0,1)
    )

  p_en <- ggplot(
    dd_en,
    aes(
      x=RichFactor,
      y=term,
      size=Count,
      fill=logFDR
    )
  ) +
    geom_segment(
      aes(x=0, xend=RichFactor, yend=term),
      colour="#D7DCDF",
      linewidth=.65,
      lineend="round"
    ) +
    geom_point(
      shape=21,
      colour="#39464F",
      stroke=.38
    ) +
    scale_x_continuous(
      limits=c(0, max(g_enr_top$RichFactor, na.rm=TRUE) * 1.04),
      breaks=pretty(c(0, max(g_enr_top$RichFactor, na.rm=TRUE)), n=3),
      expand=c(0,0)
    ) +
    scale_size_continuous(
      limits=count_range,
      range=c(2.4,5.2),
      breaks=size_breaks,
      name="Genes"
    ) +
    scale_fill_gradient(
      limits=fdr_range,
      low="#E9EAE9",
      high=COL_HIGH,
      name="-log10 FDR"
    ) +
    labs(
      x=NULL,
      y=NULL
    ) +
    theme_pub(6.7) +
    theme(
      axis.line.y=element_blank(),
      axis.ticks.y=element_blank(),
      axis.text.y=element_text(
        size=4.15,
        lineheight=.92,
        margin=margin(r=2.0)
      ),
      axis.text.x=element_text(size=4.6),
      legend.position="bottom",
      legend.box="horizontal",
      legend.title=element_text(size=4.9, face="bold"),
      legend.text=element_text(size=4.7),
      plot.margin=margin(0,1,0,1)
    )

  card_title <- paste0(
    program_name,
    "  (", program_suffix[[program_name]], ")"
  )

  wrap_plots(
    list(
      mini_header("", card_title, size=6.7),
      p_tr,
      p_en
    ),
    ncol=1,
    heights=c(.10,.52,.38)
  )
}

cards <- lapply(program_levels, make_program_card)

G_GRID <- wrap_plots(
  cards,
  ncol=2,
  guides="collect"
) &
  theme(
    legend.position="bottom",
    plot.margin=margin(0,0,0,0)
  )

pG <- compact_block(
  G_GRID,
  "G",
  "Program trajectories and functional identity",
  frac=.060
)

# ================================================================
# H - MATRIX + REPRESENTATIVE TRAJECTORIES + TREND SUMMARY
#
# v28 layout bug fixed:
# The previous H_OVERVIEW used design "AB/CD" for FIVE plots, so the
# actual heatmap was not placed correctly; the left overview therefore
# collapsed into large class-color blocks.
#
# v29 uses a nested layout with explicit rows/columns:
#   left top  : Early/Mid/Late phase annotation
#   left main : class strip + complete 13-TF activity heatmap
#   right     : one representative TF trajectory per regulatory class
#   bottom    : full-TF trend-strength + peak-phase summary
# ================================================================

hdat <- read_tab(H_TABLE)
hmeta <- read_tab(H_META)

neededH <- c(
  "TF","pseudotime_decile","activity_score",
  "p_value","decile_index","TF_class","activity_z"
)
missH <- setdiff(neededH, names(hdat))
if (length(missH)) {
  stop("H table missing: ", paste(missH, collapse = ", "))
}

priority_tfs <- c(
  "CEBPB","STAT3","NFKB1","RELA",
  "RXRA","PPARA","FOXA2","HNF4A",
  "XBP1","ATF4","JUNB","FOS","JUN"
)

hdat$TF <- toupper(as.character(hdat$TF))
hdat <- hdat[hdat$TF %in% priority_tfs, , drop = FALSE]
hdat$activity_z <- as.numeric(hdat$activity_z)
hdat$decile_index <- as.numeric(hdat$decile_index)
hdat$TF_class <- as.character(hdat$TF_class)

norm_class <- function(x) {
  z <- tolower(x)
  if (grepl("inflam", z)) return("Inflammatory")
  if (grepl("metab|homeo", z)) return("Metabolic/homeostatic")
  if (grepl("stress|ap-1|er", z)) return("Stress/AP-1/ER-stress")
  x
}
hdat$TF_class_pretty <- vapply(
  hdat$TF_class, norm_class, character(1)
)

hm <- hmeta
hm$TF <- toupper(as.character(hm$TF))
hm <- hm[hm$TF %in% priority_tfs, , drop = FALSE]

if ("TF_class" %in% names(hm)) {
  hm$TF_class_pretty <- vapply(hm$TF_class, norm_class, character(1))
} else {
  hm <- merge(
    hm,
    unique(hdat[,c("TF","TF_class_pretty")]),
    by = "TF",
    all.x = TRUE
  )
}

hm$spearman_rho <- suppressWarnings(as.numeric(hm$spearman_rho))
hm$peak_simple <- ifelse(
  grepl("early",tolower(hm$peak_phase)),"Early",
  ifelse(
    grepl("mid",tolower(hm$peak_phase)),"Mid",
    ifelse(grepl("late",tolower(hm$peak_phase)),"Late","Other")
  )
)

class_order <- c(
  "Inflammatory",
  "Metabolic/homeostatic",
  "Stress/AP-1/ER-stress"
)

phase_rank <- function(x) {
  z <- tolower(as.character(x))
  ifelse(
    grepl("early",z),1,
    ifelse(grepl("mid",z),2,
           ifelse(grepl("late",z),3,4))
  )
}

hm$class_rank <- match(hm$TF_class_pretty, class_order)
hm$peak_rank <- phase_rank(hm$peak_simple)

# Group TFs by class and sort within each class by trend strength.
hm <- hm[
  order(hm$class_rank, -hm$spearman_rho, hm$peak_rank, hm$TF),
  ,
  drop = FALSE
]

# Heatmap order: class blocks from top to bottom.
tf_order_top_to_bottom <- hm$TF
tf_levels <- rev(tf_order_top_to_bottom)

class_cols <- c(
  "Inflammatory" = "#B85F57",
  "Metabolic/homeostatic" = "#6B8DA8",
  "Stress/AP-1/ER-stress" = "#9A7898"
)

peak_cols <- c(
  "Early" = "#6B8DA8",
  "Mid" = "#D7B97A",
  "Late" = "#B85F57",
  "Other" = "#C8CED2"
)

hdat$TF <- factor(hdat$TF, levels = tf_levels)
hdat$decile_label <- factor(
  paste0("D", hdat$decile_index),
  levels = paste0("D",1:10)
)

h_lim <- max(
  1.5,
  min(
    3.0,
    as.numeric(quantile(abs(hdat$activity_z), .99, na.rm = TRUE))
  )
)

# ------------------------------------------------
# H1: phase annotation + full 13-TF overview heatmap
# ------------------------------------------------
phase_band <- data.frame(
  decile_label = factor(paste0("D",1:10), levels = paste0("D",1:10)),
  phase = c(rep("Early",3), rep("Mid",4), rep("Late",3)),
  y = "Phase"
)

pH_phase <- ggplot(
  phase_band,
  aes(x = decile_label, y = y, fill = phase)
) +
  geom_tile(colour = "white", linewidth = .35) +
  geom_text(
    data = data.frame(
      decile_label = factor(c("D2","D5","D9"), levels = paste0("D",1:10)),
      y = "Phase",
      phase = c("Early","Mid","Late")
    ),
    aes(label = phase),
    size = 1.95,
    family = "Arial",
    colour = COL_TEXT,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = peak_cols[c("Early","Mid","Late")],
    guide = "none"
  ) +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(0,0,0,0))

# thin left class strip
h_class <- unique(hdat[,c("TF","TF_class_pretty")])
h_class$TF <- factor(as.character(h_class$TF), levels = tf_levels)

pH_class <- ggplot(
  h_class,
  aes(x = 1, y = TF, fill = TF_class_pretty)
) +
  geom_tile() +
  scale_fill_manual(values = class_cols, name = "TF class") +
  theme_void(base_family = "Arial") +
  theme(
    legend.position = "none",
    plot.margin = margin(0,0,0,0)
  )

# horizontal separators between regulatory classes
class_counts <- table(
  factor(hm$TF_class_pretty, levels = class_order)
)
class_counts <- as.integer(class_counts)
# discrete y coordinates start at 1 from bottom; because levels are reversed,
# the separator positions are derived from cumulative bottom-up class sizes.
bottom_up_counts <- rev(class_counts)
sep_pos <- cumsum(bottom_up_counts)[1:2] + .5

pH_heat <- ggplot(
  hdat,
  aes(x = decile_label, y = TF, fill = activity_z)
) +
  geom_tile(colour = "white", linewidth = .30) +
  geom_vline(
    xintercept = c(3.5,7.5),
    colour = "white",
    linewidth = .65
  ) +
  geom_hline(
    yintercept = sep_pos,
    colour = "white",
    linewidth = 1.05
  ) +
  scale_fill_gradient2(
    low = COL_LOW,
    mid = "#F7F5F1",
    high = COL_HIGH,
    midpoint = 0,
    limits = c(-h_lim,h_lim),
    oob = scales::squish,
    name = "Activity z",
    guide = guide_colorbar(
      direction = "horizontal",
      title.position = "top",
      barwidth = unit(22, "mm"),
      barheight = unit(2.2, "mm")
    )
  ) +
  labs(
    x = "Pseudotime decile",
    y = NULL
  ) +
  theme_minimal(base_family = "Arial", base_size = 7.5) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 6.35),
    axis.text.y = element_text(
      size = 5.35,
      colour = COL_TEXT,
      face = "bold"
    ),
    axis.title.x = element_text(size = 6.55),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(size = 5.8, face = "bold"),
    legend.text = element_text(size = 5.4),
    legend.key.height = unit(2.2,"mm"),
    legend.margin = margin(0,0,0,0),
    legend.spacing.x = unit(2,"mm"),
    plot.margin = margin(0,1,0,0)
  )

# Explicit nested layout: no missing heatmap.
H_OVERVIEW_TOP <- wrap_plots(
  list(plot_spacer(), pH_phase),
  nrow = 1,
  widths = c(.035,.965)
)

H_OVERVIEW_MAIN <- wrap_plots(
  list(pH_class, pH_heat),
  nrow = 1,
  widths = c(.035,.965)
)

H_OVERVIEW <- wrap_plots(
  list(H_OVERVIEW_TOP, H_OVERVIEW_MAIN),
  ncol = 1,
  heights = c(.075,.925)
)

# ------------------------------------------------
# H2: one representative TF trajectory per class
# ------------------------------------------------
pick_one <- function(class_name) {
  dd <- hm[hm$TF_class_pretty == class_name, , drop = FALSE]
  dd <- dd[order(-abs(dd$spearman_rho), dd$TF), , drop = FALSE]
  dd$TF[1]
}

rep_tfs <- c(
  pick_one("Inflammatory"),
  pick_one("Metabolic/homeostatic"),
  pick_one("Stress/AP-1/ER-stress")
)

traj_y <- range(hdat$activity_z, na.rm = TRUE)
traj_pad <- max(diff(traj_y) * .08, .20)
traj_limits <- c(
  floor((traj_y[1] - traj_pad) * 2) / 2,
  ceiling((traj_y[2] + traj_pad) * 2) / 2
)

make_rep_tf <- function(tf_name) {
  dd <- hdat[as.character(hdat$TF) == tf_name, , drop = FALSE]
  cl <- as.character(unique(dd$TF_class_pretty))[1]
  mrow <- hm[hm$TF == tf_name, , drop = FALSE]
  rho <- mrow$spearman_rho[1]
  peak <- mrow$peak_simple[1]

  ggplot(dd, aes(x = decile_index, y = activity_z)) +
    annotate(
      "rect", xmin = .5, xmax = 3.5, ymin = -Inf, ymax = Inf,
      fill = "#EEF3F6", alpha = .55
    ) +
    annotate(
      "rect", xmin = 3.5, xmax = 7.5, ymin = -Inf, ymax = Inf,
      fill = "#F5F1E5", alpha = .55
    ) +
    annotate(
      "rect", xmin = 7.5, xmax = 10.5, ymin = -Inf, ymax = Inf,
      fill = "#F4E8E6", alpha = .55
    ) +
    geom_hline(
      yintercept = 0,
      linewidth = .28,
      colour = "#BAC1C5"
    ) +
    geom_line(
      colour = class_cols[[cl]],
      linewidth = .48,
      alpha = .58
    ) +
    geom_smooth(
      method = "loess",
      span = .75,
      se = FALSE,
      linewidth = 1.10,
      colour = class_cols[[cl]]
    ) +
    geom_point(
      colour = class_cols[[cl]],
      size = 1.15,
      alpha = .82
    ) +
    scale_x_continuous(
      breaks = c(1,5,10),
      labels = c("D1","D5","D10"),
      limits = c(.5,10.5),
      expand = c(0,0)
    ) +
    scale_y_continuous(
      limits = traj_limits,
      breaks = pretty(traj_limits, n = 3),
      expand = expansion(mult = c(.02,.02))
    ) +
    labs(
      title = tf_name,
      subtitle = paste0(
        cl, "   rho=", sprintf("%.2f",rho),
        "   peak=", peak
      ),
      x = NULL,
      y = NULL
    ) +
    theme_pub(6.8) +
    theme(
      plot.title = element_text(
        size = 7.20,
        face = "bold",
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 5.35,
        colour = "#68757D",
        hjust = 0,
        margin = margin(b = 1)
      ),
      axis.text.x = element_text(size = 5.30),
      axis.text.y = element_text(size = 5.10),
      panel.grid = element_blank(),
      plot.margin = margin(1,1,1,1)
    )
}

rep_plots <- lapply(rep_tfs, make_rep_tf)

H_REP <- wrap_plots(
  rep_plots,
  ncol = 1
)

# ------------------------------------------------
# H3: all-TF trend summary
# ------------------------------------------------
hm$TF_plot <- factor(hm$TF, levels = rev(tf_order_top_to_bottom))

pH_summary <- ggplot(
  hm,
  aes(x = spearman_rho, y = TF_plot)
) +
  geom_vline(
    xintercept = 0,
    linewidth = .32,
    linetype = "dashed",
    colour = "#AAB3B8"
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = spearman_rho,
      yend = TF_plot,
      colour = TF_class_pretty
    ),
    linewidth = .88,
    alpha = .82,
    lineend = "round"
  ) +
  geom_point(
    aes(
      fill = peak_simple,
      colour = TF_class_pretty
    ),
    shape = 21,
    size = 2.65,
    stroke = .45
  ) +
  scale_colour_manual(
    values = class_cols,
    name = "TF class"
  ) +
  scale_fill_manual(
    values = peak_cols,
    name = "Peak"
  ) +
  scale_x_continuous(
    limits = c(-1.02,1.02),
    breaks = c(-1,-.5,0,.5,1)
  ) +
  labs(
    x = "Monotonic trend across pseudotime (Spearman rho)",
    y = NULL
  ) +
  guides(
    colour = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(shape = 15, size = 3)
    ),
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  ) +
  theme_pub(6.8) +
  theme(
    axis.text.x = element_text(size = 5.90),
    axis.text.y = element_text(size = 4.25, lineheight = .90),
    axis.title.x = element_text(size = 6.35),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(size = 5.75, face = "bold"),
    legend.text = element_text(size = 5.45),
    legend.key.width = unit(3.0,"mm"),
    plot.margin = margin(1,5,1,7)
  )

# ------------------------------------------------
# H composite
# ------------------------------------------------
H_LEFT <- wrap_plots(
  list(
    mini_header("", "Regulon activity overview", size = 7.25),
    H_OVERVIEW
  ),
  ncol = 1,
  heights = c(.075,.925)
)

H_RIGHT <- wrap_plots(
  list(
    mini_header("", "Representative trajectories", size = 7.25),
    H_REP
  ),
  ncol = 1,
  heights = c(.075,.925)
)

H_TOP <- wrap_plots(
  list(H_LEFT, H_RIGHT),
  nrow = 1,
  widths = c(.61,.39)
)

H_BOTTOM <- wrap_plots(
  list(
    mini_header("", "Regulatory trend summary", size = 7.25),
    pH_summary
  ),
  ncol = 1,
  heights = c(.08,.92)
)

H_BODY <- wrap_plots(
  list(H_TOP, H_BOTTOM),
  ncol = 1,
  heights = c(.60,.40)
)

pH <- compact_block(
  H_BODY,
  "H",
  "TF-regulatory remodeling along pseudotime",
  frac = .070
)

# ================================================================
# FINAL FOUR-ROW JOURNAL PAGE - F/G SIDE-BY-SIDE (LOCKED USER CHOICE)
#
# Row 1: A + B
# Row 2: C + D + E
# Row 3: F (44%) + G (56%); NO outer spacer before F.
# F title starts at the same left alignment as the A/C/H panel headings.
# Only the square heatmap body has a 7-mm internal inset; this does not move the title.
# Row 4: H full-width.
#
# F title is flush-left with the A/C/H panel headings. The square heatmap body alone
# has a 7-mm internal inset and retains its aspect ratio.
# G remains a 2x2 set of program cards; only the available panel width changes.
# ================================================================

row1 <- wrap_plots(
  list(pA,pB),
  nrow=1,
  widths=c(.36,.64)
)

row2 <- wrap_plots(
  list(plot_spacer(), trajectory_band),
  ncol = 1,
  heights = c(.025,.975)
)

# Keep the heatmap compact and square-ish on the left; give the denser
# trajectory/enrichment panel the larger share of the row.
row3 <- wrap_plots(
  list(pF, pG),
  nrow=1,
  widths=c(.44,.56),
  guides="collect"
) & theme(
  plot.margin=margin(1.5,2,1.5,2),
  legend.position="bottom"
)

row4 <- wrap_plots(
  list(plot_spacer(), pH),
  ncol = 1,
  heights = c(.012,.988)
)

fig <- wrap_plots(
  list(row1,row2,row3,row4),
  ncol=1,
  heights=c(.78,.86,1.25,1.96)
) &
  theme(
    plot.background=element_rect(fill="white",colour=NA),
    plot.margin=margin(3,3,4,3)
  )

# ================================================================
# FOOD & FUNCTION ARTWORK TARGET
# Double-column width: 17.0 cm (journal maximum 17.1 cm).
# Figure height: 23.0 cm (journal maximum 23.3 cm).
# TIFF output: 600 dpi, LZW; PDF retained as vector master.
# The plot is re-rendered at the new page size; no post-hoc stretching.
#
# SAVE - F/G SIDE-BY-SIDE LAYOUT
# F title aligns with A/C/H headings and stays at the F panel's left edge.
# F receives 44%, G receives 56%; a 5.5% inner spacer shifts ONLY the square heatmap body right.
# ================================================================

FINAL_W_IN <- 6.69  # 17.0 cm: Food & Function double-column target
FINAL_H_IN <- 9.05  # 23.0 cm: below Food & Function 23.3 cm maximum

# Vector PDF for journal submission.
ggsave(
  file.path(OUT,"Figure3_FINAL.pdf"),
  fig,
  width=FINAL_W_IN,
  height=FINAL_H_IN,
  device=cairo_pdf,
  bg="white",
  limitsize=FALSE
)

# 600-dpi TIFF (LZW compression; lossless).
ggsave(
  file.path(OUT,"Figure3_FINAL_600dpi.tiff"),
  fig,
  width=FINAL_W_IN,
  height=FINAL_H_IN,
  dpi=600,
  device="tiff",
  compression="lzw",
  bg="white",
  limitsize=FALSE
)

# Large review image only; not a submission deliverable.
ggsave(
  file.path(OUT,"Figure3_FINAL_review.png"),
  fig,
  width=10.0,
  height=13.55,
  dpi=300,
  bg="white",
  limitsize=FALSE
)

# Keep individual outer-panel PDFs for focused QC if required.
ggsave(file.path(OUT,"PanelF_FINAL_QC.pdf"), pF,
       width=2.45, height=2.55, device=cairo_pdf, bg="white")
ggsave(file.path(OUT,"PanelG_FINAL_QC.pdf"), pG,
       width=3.85, height=2.55, device=cairo_pdf, bg="white")
ggsave(file.path(OUT,"PanelH_FINAL_QC.pdf"), pH,
       width=6.3, height=3.6, device=cairo_pdf, bg="white")

writeLines(
  c(
    "Figure 3 - final submission layout revision",
    "Source: Figure3_v31_FINAL_LOCK_POLISH.R and its locked project source panels/tables.",
    "",
    "Layout-only changes:",
    "- All A-H panels retained.",
    "- C/D/E titles are explicitly wrapped to prevent horizontal clipping.",
    "- F and G share one row; the outer 7% spacer before F is removed.
- F title starts at the same left alignment as A/C/H panel headings.
- F receives 44% and G receives 56%.
- A 5.5% inner spacer shifts only the square heatmap body slightly right; it does not move or center the F title.",
    "- G retains its 2x2 program-card structure and a single collected legend area.",
    "- H retains its full-width structure and complete TF trend summary.",
    "- Export dimensions: 6.65 x 9.35 inches; verify Word placement after QC.",
    "- Added lossless 600-dpi TIFF export.",
    "",
    "Scientific content is locked:",
    "- no Biba score recalculation;",
    "- no patient-level statistic changes;",
    "- no trajectory or pseudotime recomputation;",
    "- no dynamic module or enrichment recomputation;",
    "- no TF selection or regulon statistic changes;",
    "- no biological conclusion changes.",
    "",
    "QC requirement: inspect Figure3_FINAL_review.png before replacing the manuscript figure."
  ),
  file.path(OUT,"FIGURE3_REVISION_NOTE.txt")
)

message("\nFIGURE 3 REVISION EXPORT COMPLETE")
message("PDF : ", file.path(OUT,"Figure3_FINAL.pdf"))
message("TIFF: ", file.path(OUT,"Figure3_FINAL_600dpi.tiff"))
message("QC  : ", file.path(OUT,"Figure3_FINAL_review.png"))
