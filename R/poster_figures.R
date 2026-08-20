## ===========================================================================
##  poster_figures.R  --  the six poster figures, in ggplot, from your numbers
##
##  Every value here came out of your own runs. Nothing is illustrative.
##
##  Deliberately NOT one palette. Each figure encodes a different kind of
##  thing, so each gets a scheme that fits what it encodes -- which is also
##  what stops a poster looking like it was generated in one pass:
##
##      identifiability (forest, pi)  crimson on grey   -- a warning family
##      transfer (slope)              teal vs amber     -- two categories
##      dimension (bars)              slate vs sand     -- paired measures
##      equivalence (bars)            single-hue ramp   -- one continuous value
##
##      source("tb_pipeline_v3_2.R")   # RUN flags FALSE, for fonts/theme only
##      source("poster_figures.R")
##      make_all()                     # writes figures/poster_*.svg and .png
## ===========================================================================

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
FIGDIR <- "figures"; dir.create(FIGDIR, showWarnings = FALSE)

## Vector where possible: sharp at A0, and a fraction of the file size of a
## 300 dpi raster at 373 mm wide.
HAVE_SVG <- requireNamespace("svglite", quietly = TRUE)
if (!HAVE_SVG) message("svglite not installed -- writing PNG only. install.packages('svglite') for vector output.")

save2 <- function(p, name, w, h) {
  if (HAVE_SVG) ggsave(file.path(FIGDIR, paste0(name, ".svg")), p,
                       width = w, height = h, units = "mm", device = svglite::svglite)
  ggsave(file.path(FIGDIR, paste0(name, ".png")), p,
         width = w, height = h, units = "mm", dpi = 300, bg = "white")
  message("  wrote ", name)
}

## A poster theme: larger type than screen defaults, no chartjunk, and a real
## axis line so it reads as a plot rather than as an infographic.
theme_poster <- function(base = 15) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey88", linewidth = .35),
          axis.line.x = element_line(colour = "grey35", linewidth = .5),
          axis.ticks.x = element_line(colour = "grey35", linewidth = .4),
          axis.title = element_text(colour = "grey25"),
          axis.text = element_text(colour = "grey30"),
          plot.title = element_text(face = "bold", size = base * 1.15, colour = "grey15"),
          plot.subtitle = element_text(colour = "grey40", size = base * .9),
          plot.caption = element_text(colour = "grey45", size = base * .75, hjust = 0),
          legend.position = "top", legend.title = element_blank(),
          plot.margin = margin(6, 10, 4, 6))
}


## === 1. identifiability: the paired size comparisons ========================

fig_forest <- function() {
  d <- tibble::tribble(
    ~pair,            ~est,   ~lo,    ~hi,   ~n,
    "k = 3 vs k = 5", -0.152, -0.424,  0.003, "34,231",
    "k = 5 vs k = 7",  0.011, -0.091,  0.121,  "8,437",
    "k = 5 vs k = 10",-0.010, -0.112,  0.061,  "5,599",
    "k = 7 vs k = 15", 0.078, -0.109,  0.346, "38,766") |>
    mutate(pair = factor(pair, levels = rev(pair)))

  ggplot(d, aes(est, pair)) +
    annotate("rect", xmin = -0.02, xmax = 0.02, ymin = -Inf, ymax = Inf,
             fill = "#D8DEE4", colour = "#9AA7B2", linewidth = .4) +
    ## label anchored to the top discrete level rather than a numeric y --
    ## the numeric form errors on a discrete axis
    annotate("text", x = 0, y = "k = 3 vs k = 5", label = "a 0.02 difference",
             vjust = -0.8, size = 3.9, colour = "grey35") +
    geom_vline(xintercept = 0, colour = "grey30", linewidth = .6) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = .16,
                   colour = "#B5322C", linewidth = 1.1) +
    geom_point(size = 4.2, colour = "#7A1F1A") +
    geom_text(aes(x = 0.47, label = n), hjust = 1, size = 4.6,
              colour = "grey30", family = "mono") +
    coord_cartesian(clip = "off") +
    scale_x_continuous(limits = c(-0.47, 0.49), breaks = seq(-0.4, 0.4, .2),
                       labels = function(v) sprintf("%+.1f", v)) +
    labs(title = "No two panel sizes can be told apart",
         subtitle = "paired bootstrap over subjects; grey band is a 0.02 difference",
         x = "difference in worst-case sensitivity", y = NULL,
         caption = "right-hand column: subjects required to resolve a 0.02 difference") +
    theme_poster(16) + theme(panel.grid.major.y = element_blank())
}


## === 2. worst-case sensitivity by panel size ================================

fig_pi <- function() {
  d <- tibble::tribble(
    ~k, ~med,  ~lo,   ~hi,
    1, .667, .485, .827,   2, .636, .333, .812,   3, .727, .394, .885,
    4, .758, .515, .897,   5, .879, .727, .952,   6, .848, .739, .924,
    7, .848, .727, .939,   8, .909, .818, .967,   9, .879, .727, .964,
    10, .879, .758, .942, 11, .885, .758, .945,  12, .903, .697, .958,
    13, .900, .727, .958, 14, .879, .273, .958,  15, .788, .485, .936)

  ggplot(d, aes(k, med)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#B5322C", alpha = .13) +
    geom_hline(yintercept = .90, colour = "#B5322C", linetype = "22", linewidth = .9) +
    annotate("text", x = 15, y = .915, label = "WHO target 0.90", hjust = 1,
             colour = "#B5322C", fontface = "bold", size = 4.4) +
    geom_line(colour = "grey25", linewidth = .9) +
    geom_point(size = 2.6, colour = "grey15") +
    scale_x_continuous(breaks = 1:15) +
    scale_y_continuous(limits = c(.25, 1), breaks = seq(.4, 1, .2)) +
    labs(title = "The 95% band never clears the target, at any size",
         subtitle = "bootstrap over subjects, not fold assignments",
         x = "panel size k (genes)", y = "worst-case sensitivity") +
    theme_poster(15)
}


## === 3. seed instability ====================================================

fig_seeds <- function() {
  ks <- c(11, 9, 11, 14, 11, 12, 6, 12)
  d <- tibble::tibble(k = ks) |> count(k) |>
    tidyr::uncount(n, .id = "stack")

  ggplot(d, aes(k, stack)) +
    geom_point(size = 7, colour = "#C77A1E", alpha = .9) +
    scale_x_continuous(breaks = 1:15, limits = c(1, 15)) +
    scale_y_continuous(limits = c(.4, 3.6), breaks = NULL) +
    labs(title = "Eight seeds, same data, same code",
         x = "panel size the rule selected", y = NULL) +
    theme_poster(15) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = .3))
}


## === 4. transfer: the crossover =============================================

fig_transfer <- function() {
  d <- tibble::tribble(
    ~panel,     ~cohort,               ~auc,
    "Core-5",   "India\nn = 44",        0.879,
    "Core-5",   "Malawi / S. Africa\nn = 180", 0.917,
    "Stable-7", "India\nn = 44",        0.902,
    "Stable-7", "Malawi / S. Africa\nn = 180", 0.903) |>
    mutate(cohort = factor(cohort, levels = c("India\nn = 44",
                                              "Malawi / S. Africa\nn = 180")))

  ggplot(d, aes(cohort, auc, group = panel, colour = panel)) +
    geom_line(linewidth = 1.5) +
    geom_point(size = 5) +
    geom_text(aes(label = sprintf("%.3f", auc)), vjust = -1.4,
              size = 4.6, show.legend = FALSE, family = "mono") +
    annotate("text", x = 1, y = .862, label = "p = 0.10", size = 4.3, colour = "grey40") +
    annotate("text", x = 2, y = .862, label = "p = 0.006", size = 4.3,
             colour = "#B5322C", fontface = "bold") +
    scale_colour_manual(values = c("Core-5" = "#1B6B6B", "Stable-7" = "#D98A2B")) +
    scale_y_continuous(limits = c(.855, .935)) +
    labs(title = "The less reproducible panel transfers better",
         subtitle = "five genes against seven; paired DeLong",
         x = NULL, y = "AUROC") +
    theme_poster(15)
}


## === 5. effective dimension =================================================

fig_effdim <- function() {
  d <- tibble::tribble(
    ~panel,             ~metric,      ~val,
    "Core-5\n5 genes",   "unweighted", 1.43,
    "Core-5\n5 genes",   "weighted",   1.42,
    "Stable-7\n7 genes", "unweighted", 1.25,
    "Stable-7\n7 genes", "weighted",   1.26) |>
    mutate(metric = factor(metric, levels = c("unweighted", "weighted")))

  ggplot(d, aes(panel, val, fill = metric)) +
    geom_col(position = position_dodge(.72), width = .62) +
    geom_text(aes(label = sprintf("%.2f", val)),
              position = position_dodge(.72), vjust = -.5, size = 4.6, family = "mono") +
    scale_fill_manual(values = c(unweighted = "#4A5A6A", weighted = "#C4A882")) +
    scale_y_continuous(limits = c(0, 1.75), expand = c(0, 0)) +
    labs(title = "Core-5 spans more directions with fewer genes",
         subtitle = "and the advantage survives weighting by each gene's contribution",
         x = NULL, y = "independent directions") +
    theme_poster(15) + theme(axis.line.x = element_line(colour = "grey35"))
}


## === 6. the equivalence set =================================================

fig_equiv <- function() {
  d <- tibble::tribble(
    ~gene, ~share,
    "EPSTI1", .91, "STAT2", .91, "RTP4", .49, "GBP6", .46, "GBP5", .39,
    "FCGR1A", .30, "ANKRD22", .27, "STAT1", .22, "SERPING1", .21, "GBP1", .11) |>
    mutate(gene = factor(gene, levels = rev(gene)))

  ggplot(d, aes(share, gene, fill = share)) +
    geom_col(width = .72) +
    geom_vline(xintercept = .5, colour = "grey35", linetype = "22") +
    geom_text(aes(label = sprintf("%.2f", share)), hjust = -.25,
              size = 4.4, colour = "grey30", family = "mono") +
    scale_fill_gradient(low = "#CBD8DF", high = "#1F4E5F", guide = "none") +
    scale_x_continuous(limits = c(0, 1.06), breaks = seq(0, 1, .25), expand = c(0, 0)) +
    labs(title = "Only two genes appear in more than half",
         subtitle = "293 panels statistically indistinguishable from the best",
         x = "share of equivalent panels containing the gene", y = NULL) +
    theme_poster(15) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey92", linewidth = .3))
}


## === 7. the irreducible ceiling =============================================
## Regenerated at poster type sizes with stronger point contrast. Needs the
## s11 checkpoint; if that section has not been run, keep the existing PNG.

fig_missed <- function() {
  s11 <- tryCatch(load_ckpt("s11_missed_cases"), error = function(e) NULL)
  if (is.null(s11)) { message("  s11_missed_cases absent -- skipping"); return(NULL) }

  d <- s11$data |>
    dplyr::mutate(mean_z = panel_mean, missed = misclassified)

  ## s11$data holds all 44 India samples. The 16 latent controls sit at P ~ 0
  ## with low expression and are coloured as "detected", which buries the five
  ## red points in a grey cloud. The caption says 5 of 28 -- so plot 28.
  grp <- intersect(c("group", "class", "label", "truth", "status", "y"), names(s11$data))
  if (length(grp)) {
    g <- as.character(s11$data[[grp[1]]])
    d <- d[g %in% c("ATB", "active", "Active", "TB"), ]
  } else {
    stop("no group column in s11$data. Columns are: ",
         paste(names(s11$data), collapse = ", "),
         "\n  Filter to confirmed active cases before plotting -- otherwise the\n",
         "  latent controls are drawn as 'detected' and the caption is wrong.")
  }
  message(sprintf("  plotting %d cases, %d missed", nrow(d), sum(d$missed)))
  if (nrow(d) != 28)
    warning("expected 28 confirmed cases, got ", nrow(d), call. = FALSE)

  ggplot(d, aes(mean_z, prob, colour = missed, shape = missed)) +
    geom_hline(yintercept = 0.10, linetype = "22", colour = "grey45", linewidth = .8) +
    annotate("text", x = max(d$mean_z), y = .14, hjust = 1, size = 4.4,
             colour = "grey45", label = "confidently missed below this line") +
    geom_point(size = 7, stroke = 1.5) +
    ## two lines, not one: on a single line this label runs into the detected
    ## cluster on the right at around x = 0.6
    annotate("text", x = min(d$mean_z), y = .97, hjust = 0, vjust = 1,
             label = sprintf("%d of %d confirmed\nactive TB cases",
                             sum(d$missed), nrow(d)),
             colour = "#B5322C", fontface = "bold", size = 5.6, lineheight = .95) +
    ## shape as well as colour, so the groups separate in greyscale and for
    ## colour-blind readers viewing from an angle
    scale_colour_manual(values = c("FALSE" = "#4A5A6A", "TRUE" = "#B5322C"),
                        labels = c("detected", "missed by the panel")) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                       labels = c("detected", "missed by the panel")) +
    scale_y_continuous(limits = c(-0.02, 1.02), breaks = seq(0, 1, .25)) +
    labs(title = "Missed cases simply do not express the panel",
         subtitle = "confirmed active TB only; latent controls excluded",
         x = "mean panel expression (z within India)",
         y = "predicted P(active TB)") +
    theme_poster(17) + theme(legend.text = element_text(size = 15))
}


## === run ====================================================================

make_all <- function() {
  message("writing to ", normalizePath(FIGDIR))
  save2(fig_forest(),   "poster_forest",   w = 330, h = 105)
  save2(fig_pi(),       "poster_pi",       w = 185, h = 115)
  save2(fig_seeds(),    "poster_seeds",    w = 185,  h = 72)
  save2(fig_transfer(), "poster_transfer", w = 185, h = 120)
  save2(fig_effdim(),   "poster_effdim",   w = 185,  h = 95)
  save2(fig_equiv(),    "poster_equiv",    w = 185, h = 118)
  m <- fig_missed(); if (!is.null(m)) save2(m, "poster_missed_v2", w = 185, h = 108)
  message("\nSend me the .svg files and I will inline them. If only PNG was\n",
          "written, install svglite first -- raster at A0 needs ~4400 px per\n",
          "column and the embedded poster becomes unwieldy.")
}
