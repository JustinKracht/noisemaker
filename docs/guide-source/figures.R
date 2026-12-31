library(ggplot2)
paths <- commandArgs(trailingOnly = TRUE)
studies <- paths[1]
release <- paths[2]
out <- paths[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

navy <- "#174A58"
teal <- "#087C76"
orange <- "#A8432C"
steel <- "#52687D"
paper <- "#FFFFFF"
text <- "#20343B"
theme_set(
  theme_minimal(base_size = 13) +
    theme(
      text = element_text(colour = text),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#E1E9E7"),
      legend.position = "top",
      legend.justification = "left",
      plot.margin = margin(10, 16, 8, 8),
      strip.text = element_text(face = "bold", colour = navy, size = 12)
    )
)
save_figure <- function(name, x, w = 8.5, h = 4.1) {
  ggsave(
    file.path(out, paste0(name, ".png")),
    x,
    width = w,
    height = h,
    dpi = 175,
    bg = paper
  )
}
pct <- function(x) paste0(round(100 * x), "%")
dec <- function(x) formatC(x, digits = 2, format = "f")

s <- data.frame(t = seq(0, 1.96, length.out = 300))
s$F <- -log1p(-(s$t / 2)^2)
hit <- 2 * sqrt(1 - exp(-.5))
save_figure(
  "root",
  ggplot(s, aes(t, .data$F)) +
    geom_hline(yintercept = .5, colour = orange, linetype = "dashed") +
    geom_vline(xintercept = 2, colour = steel, linetype = "dotted") +
    annotate(
      "segment",
      x = hit,
      xend = hit,
      y = 0,
      yend = .5,
      colour = teal,
      linetype = "dashed"
    ) +
    geom_line(colour = navy, linewidth = 1.15) +
    annotate("point", x = hit, y = .5, colour = orange, size = 3.4) +
    annotate(
      "text",
      x = .12,
      y = .74,
      label = "Target discrepancy = 0.50",
      hjust = 0,
      colour = orange,
      size = 4
    ) +
    annotate(
      "text",
      x = 1.96,
      y = 3.65,
      label = "Boundary  t = 2",
      hjust = 1.05,
      colour = steel,
      size = 4
    ) +
    scale_x_continuous(breaks = c(0, .5, 1, 1.5, 2)) +
    coord_cartesian(xlim = c(0, 2.03), ylim = c(0, 3.9)) +
    labs(x = "Scale t", y = "Population discrepancy"),
  h = 3.45
)

a <- readRDS(file.path(studies, "projection.rds"))
a$miss <- !is.na(a$refit) & abs(a$refit - a$target) > 1e-6
a$failed <- is.na(a$refit)
agg <- aggregate(cbind(miss, failed) ~ model + target + eps, a, sum)
agg$eps <- factor(agg$eps)
agg$target <- factor(formatC(agg$target, format = "f", digits = 2))
agg$label <- ifelse(agg$failed > 0, paste0(agg$miss, "*"), agg$miss)
save_figure(
  "refit",
  ggplot(agg, aes(eps, target, fill = miss)) +
    geom_tile(width = .94, height = .9) +
    geom_text(
      aes(label = label, colour = miss >= 50),
      size = 4.3,
      fontface = "bold"
    ) +
    facet_wrap(~model) +
    scale_colour_manual(
      values = c("TRUE" = "white", "FALSE" = text),
      guide = "none"
    ) +
    scale_fill_gradient(
      low = "#EDF6F5",
      high = navy,
      limits = c(0, 100),
      name = "Misses / 100"
    ) +
    theme(
      panel.grid = element_blank(),
      panel.spacing.x = grid::unit(16, "pt")
    ) +
    labs(x = "Minor-factor concentration (epsilon)", y = "Target RMSEA"),
  h = 3.5
)

b <- readRDS(file.path(studies, "boundaries.rds"))$coverage
b$model <- factor(
  b$model,
  c("Equal", "Correlated", "Weak"),
  c("8 equal loadings", "15 correlated-factor items", "50 weak-loading items")
)
save_figure(
  "bounds",
  ggplot(b, aes(rmsea)) +
    geom_ribbon(aes(ymin = cfi_min, ymax = cfi_max), fill = "#CCE8E4") +
    geom_hline(
      yintercept = .95,
      colour = orange,
      linetype = "dotted",
      linewidth = .6
    ) +
    geom_linerange(
      aes(ymin = min_seen, ymax = max_seen),
      colour = steel,
      linewidth = 1.1
    ) +
    geom_line(aes(y = projected_cfi), linewidth = .95, colour = navy) +
    geom_point(aes(y = projected_cfi), size = 1.45, colour = navy) +
    facet_wrap(~model) +
    scale_x_continuous(
      breaks = c(.025, .050, .075, .100),
      labels = c(".025", ".05", ".075", ".10")
    ) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), labels = dec) +
    coord_cartesian(ylim = c(0, 1)) +
    theme(panel.spacing.x = grid::unit(13, "pt")) +
    labs(x = "Fixed population RMSEA", y = "Fixed population CFI"),
  h = 3.35
)

u <- readRDS(file.path(studies, "cutoffs.rds"))
u$series <- factor(
  ifelse(is.na(u$eps), "Approximation", paste0("Epsilon ", u$eps)),
  c("Epsilon 0", "Epsilon 0.2", "Epsilon 0.5", "Approximation")
)
u$loading <- paste("Loading", u$loading)
save_figure(
  "power",
  ggplot(u, aes(n, power, colour = series, shape = series, linetype = series)) +
    geom_hline(yintercept = .5, linetype = "dotted", colour = steel) +
    geom_line(linewidth = .9) +
    geom_point(size = 2.25) +
    facet_grid(index ~ loading) +
    scale_colour_manual(values = c(navy, teal, orange, "#644880")) +
    scale_linetype_manual(values = c("solid", "solid", "solid", "dashed")) +
    scale_y_continuous(breaks = c(.25, .50, .75, 1), labels = pct) +
    scale_x_continuous(breaks = c(200, 500, 1000)) +
    labs(
      x = "Sample size",
      y = "Estimated power",
      colour = NULL,
      shape = NULL,
      linetype = NULL
    ),
  h = 4.5
)

w <- read.csv(release)
w$case <- with(w, sprintf("%d items · %.02f · %s", p, target, fit))
w$case <- factor(w$case, levels = rev(w$case))
w$median_rel <- 100 * (w$median / w$target - 1)
w$lower_rel <- 100 * (w$low / w$target - 1)
w$upper_rel <- 100 * (w$high / w$target - 1)
save_figure(
  "wb",
  ggplot(w, aes(median_rel, case)) +
    annotate(
      "rect",
      xmin = -2,
      xmax = 2,
      ymin = -Inf,
      ymax = Inf,
      fill = "#E1F1EE"
    ) +
    geom_vline(xintercept = 0, colour = steel, linetype = "dotted") +
    geom_errorbar(
      aes(xmin = lower_rel, xmax = upper_rel),
      width = .32,
      colour = navy,
      linewidth = .62
    ) +
    geom_point(colour = navy, size = 2.1) +
    scale_x_continuous(breaks = -2:2, labels = function(x) paste0(x, "%")) +
    coord_cartesian(xlim = c(-2.3, 2.3)) +
    labs(x = "Relative difference from target RMSEA", y = NULL),
  h = 4.6
)
