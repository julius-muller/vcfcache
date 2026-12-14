#!/usr/bin/env Rscript
# Rscript benchmarks/ggplot2/render.R  (or source from this directory)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(grid)
})
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(arg)) setwd(dirname(normalizePath(sub("^--file=", "", arg[1]))))
source("data.R")

# Colours encode interventions, never annotator identity.
ink <- "#162E42"
muted <- "#4F6373"
rule <- "#DCE4E9"
direct_col <- "#AABAC6"
teal <- "#00796E"
blue_col <- "#3357A3"
rust <- "#BD4A1A"
family <- "Lato"
theme_set(theme_minimal(base_size = 8.5, base_family = family) +
  theme(text = element_text(colour = ink), axis.title = element_text(size = 8.4),
        axis.title.x = element_text(margin = margin(t = 5)),
        axis.title.y = element_text(margin = margin(r = 5)),
        axis.text = element_text(size = 7.8, colour = muted),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = rule, linewidth = .27),
        panel.spacing = unit(3, "mm"), strip.text = element_text(size = 8.5, face = "bold"),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 8),
        legend.key.width = unit(6, "mm"), legend.key.height = unit(4, "mm"),
        legend.margin = margin(4, 0, 0, 0), legend.box.spacing = unit(0, "mm"),
        plot.tag = element_text(size = 11, face = "bold", colour = ink),
        plot.tag.position = "topleft", plot.margin = margin(5, 9, 5, 4)))
blank <- function(x, y) {
  ggplot() + coord_cartesian(xlim = x, ylim = y, expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme(axis.text = element_blank(), panel.grid.major = element_blank(),
          plot.margin = margin(5, 9, 5, 4))
}
txt <- function(x, y, label, size = 8, colour = ink, face = "plain", h = .5, ...) {
  annotate("text", x, y, label = label, size = size / .pt, colour = colour, fontface = face,
           family = family, hjust = h, ...)
}
line <- function(x, y, xend, yend, col = muted, width = .45, ...) {
  annotate("segment", x, y, xend = xend, yend = yend, colour = col, linewidth = width, ...)
}
arrow_to <- function(...) line(..., arrow = arrow(type = "closed", length = unit(1.7, "mm")))
fold <- function(x) sprintf("%.2f×", x)
interval <- function(x) sprintf("%.1f", x)
# grid only lays out finished ggplots. One physical width for proofs and final art.
figures <- list()
register <- function(name, panels, heights) {
  stopifnot(length(panels) == length(heights))
  figures[[name]] <<- list(panels = panels, heights = heights)
}

#### 1  Follow the records; then read the measured times ####
# The same record positions appear before and after the split. Empty squares
# become solid only once an annotation has been attached.
tiles <- function(center, y, indices = 1:10, filled = TRUE) {
  colours <- ifelse(indices == 7, rust, teal)
  annotate("point", x = center + (indices - 5.5) * 2.45, y = y, shape = 22, size = 2.5,
           stroke = .65, colour = colours, fill = if (filled) colours else "white")
}
workflow <- blank(c(0, 100), c(0, 30)) +
  txt(1, 26.4, "Cache setup", 8.7, ink, "bold", 0) +
  txt(21, 26.4, "Variant blueprint", 8.4, ink, "bold") +
  txt(21, 23.3, "e.g. gnomAD AF ≥ 1%", 7.6, muted) +
  arrow_to(31, 25.2, 36, 25.2) +
  txt(48, 26.4, "Annotation recipe", 8.4, ink, "bold") +
  txt(48, 23.3, "Tool, settings and sources", 7.6, muted) +
  arrow_to(60, 25.2, 65, 25.2) +
  txt(80, 26.4, "Recipe-specific cache", 8.4, teal, "bold") +
  txt(80, 23.3, "Build once or download", 7.6, muted) +
  line(1, 20.2, 99, 20.2, rule, .4) +
  txt(14, 14.8, "New sample", 8.8, ink, "bold") +
  tiles(14, 10.5, filled = FALSE) +
  txt(14, 6.4, "Indexed VCF or BCF", 7.7, muted) +
  arrow_to(28, 11, 35, 15, teal) + arrow_to(28, 10, 35, 6, rust) +
  txt(50, 17.7, "Copy cached annotations", 8.5, teal, "bold") +
  tiles(50, 14, (1:10)[-7]) +
  tiles(50, 6.5, 7) +
  txt(50, 2.6, "Annotate misses with the same recipe", 8.3, rust, "bold") +
  arrow_to(65, 15, 72, 11, teal) + arrow_to(65, 6, 72, 10, rust) +
  txt(86, 14.8, "Annotated sample", 8.8, ink, "bold") +
  tiles(86, 10.5) + txt(86, 6.4, "Original record order", 7.7, muted)

# Aligned columns avoid having to read the short runtimes off a four-hour axis.
xpos <- function(minutes) 18 + minutes * .182
clock <- blank(c(0, 100), c(.02, 6.5)) +
  line(xpos(seq(0, 240, 60)), .56, xpos(seq(0, 240, 60)), 5.44, rule, .27) +
  txt(xpos(seq(0, 240, 60)), .28, seq(0, 240, 60), 7.5, muted) +
  txt(c(0, 18, 68, 77.5, 87, 95.7), 6.06,
      c("Pipeline", "Time per genome (min)", "Direct", "Cached", "Saved", "Speed-up"),
      8.2, c(ink, ink, muted, teal, ink, ink), "bold", c(0, 0, .5, .5, .5, .5)) +
  line(0, 5.62, 100, 5.62, rule, .35) +
  txt(0, wgs$y, as.character(wgs$row), 8, ink, "bold", 0) +
  line(18, wgs$y + .13, xpos(wgs$D), wgs$y + .13, direct_col, 2.25) +
  line(18, wgs$y - .13, xpos(wgs$C), wgs$y - .13, teal, 2.25) +
  txt(68, wgs$y, interval(wgs$D), 8.6, muted) +
  txt(77.5, wgs$y, interval(wgs$C), 8.6, teal, "bold") +
  txt(87, wgs$y, interval(wgs$saved_min), 8.6) +
  txt(96, wgs$y, fold(wgs$gain), 8.9, ink, "bold")
register("Fig1_workflow", list(workflow, clock), c(50, 57))

#### 2  The cost of misses and the incremental value of six training genomes ####
# Plot equal axes, not a different logarithmic range for each pipeline. All-hit
# reruns inform the reference curves but do not represent unseen samples.
ref <- blue |> filter(row != rows[5]) |>
  group_by(tool) |>
  summarise(base = median(rerun) / median(direct), .groups = "drop") |>
  crossing(m = seq(.03, .22, .001))
miss_plot <- ggplot(filter(new, row != rows[5]), aes(100 * miss, speed)) +
  geom_line(data = ref, aes(100 * m, 1 / (base + m), linetype = "Proportional cost"),
            colour = muted, linewidth = .48) +
  geom_point(aes(colour = cache, shape = cache), alpha = .78, size = 1.65, stroke = .45) +
  facet_wrap(~tool, nrow = 1, labeller = as_labeller(c("fastVEP" = "fastVEP · 1 kb",
    "SnpEff" = "SnpEff", "Ensembl VEP" = "Ensembl VEP", "vep-rs" = "vep-rs"))) +
  scale_x_continuous(breaks = c(5, 10, 15, 20), limits = c(2, 23), expand = expansion()) +
  scale_y_log10(breaks = c(1, 2, 4, 8, 16, 32), labels = function(x) paste0(x, "×"),
                limits = c(1, 32), expand = expansion(mult = .02)) +
  scale_colour_manual(values = c(Blueprint = teal, Extended = blue_col),
                      labels = c("gnomAD AF ≥ 1%", "Plus six genomes")) +
  scale_shape_manual(values = c(Blueprint = 1, Extended = 15),
                     labels = c("gnomAD AF ≥ 1%", "Plus six genomes")) +
  scale_linetype_manual(values = "dashed") +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2.4, alpha = 1)),
         shape = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  labs(x = "Variants absent from the cache (%)", y = "Speed-up over direct") +
  theme(panel.grid.major.x = element_blank(), legend.key.width = unit(9, "mm"))

# Directly compare the two cached runs for each genome. Separate the widths,
# and show the denominator so the apparent gain is not confused with D/C.
diff_stats <- changes |>
  group_by(row) |>
  summarise(md = median(reduction), n = sum(reduction > 0),
            lo = q1(reduction), hi = q3(reduction), .groups = "drop") |>
  mutate(y = 6 - as.integer(row))
shift <- ggplot() +
  geom_vline(xintercept = 0, linewidth = .48, colour = muted, linetype = "dashed") +
  geom_point(data = changes,
             aes(reduction, 6 - as.integer(row), colour = reduction > 0),
             position = position_jitter(width = 0, height = .19, seed = 12),
             size = 1.6, alpha = .53) +
  scale_colour_manual(values = c("TRUE" = teal, "FALSE" = rust), guide = "none") +
  geom_segment(data = diff_stats, aes(x = lo, xend = hi, y = y, yend = y),
               linewidth = .85, colour = ink) +
  geom_point(data = diff_stats, aes(md, y), shape = 23, size = 2.7, fill = "white",
             colour = ink, stroke = .8) +
  txt(38, diff_stats$y, sprintf("%+.1f%%", diff_stats$md), 8.5, ink, "bold") +
  txt(48, diff_stats$y, sprintf("%d / 40", diff_stats$n), 8.5) +
  txt(c(38, 48), 5.85, c("Median", "Faster"), 8.2, muted, "bold") +
  scale_x_continuous(breaks = seq(-30, 30, 10), limits = c(-32, 53), expand = expansion()) +
  scale_y_continuous(breaks = 1:5, labels = rev(rows), limits = c(.5, 6.1), expand = expansion()) +
  labs(x = "Reduction in cached time after adding six genomes (%)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink))
register("Fig2_misses", list(miss_plot, shift), c(72, 60))

#### 3  Source complexity and input size ####
# Distinguish the median paired difference from the difference of medians.
scenario <- summary_rows |>
  filter(assay == "wgs", startsWith(arm, "af001")) |>
  mutate(x = match(scenario, c("vanilla", "light", "full")),
         method = ifelse(arm == "af001_n10", "Narrow", "Standard"))
# Show each source set as one span of wall time; do not imply that changing
# source count is a continuous dose or that the four tools compute the same output.
span <- scenario |> filter(method == "Standard")
narrow <- scenario |> filter(method == "Narrow")
marks <- bind_rows(mutate(span, label = "Direct", minutes = D),
                   mutate(span, label = "Cached", minutes = C),
                   mutate(narrow, label = "Narrow", minutes = C))
times <- ggplot(span, aes(x = x)) +
  geom_segment(aes(xend = x, y = C, yend = D), colour = direct_col, linewidth = 1.15) +
  geom_segment(data = narrow, aes(xend = x, y = C, yend = D), colour = direct_col, linewidth = 1.15) +
  geom_point(data = marks, aes(y = minutes, shape = label, colour = label), size = 2.5) +
  facet_wrap(~tool, nrow = 1) +
  scale_y_log10(breaks = c(.5, 1, 2, 5, 10, 20, 50, 100, 250),
                labels = c("0.5", "1", "2", "5", "10", "20", "50", "100", "250"),
                limits = c(.4, 360)) +
  scale_x_continuous(breaks = 1:3, labels = c("Base", "Light", "Full"), limits = c(.52, 3.48)) +
  scale_colour_manual(name = NULL, values = c(Direct = muted, Cached = teal, Narrow = blue_col),
                      breaks = c("Direct", "Cached", "Narrow"),
                      labels = c("Direct", "Cached (fastVEP: 65 kb)", "Cached (fastVEP: 1 kb)")) +
  scale_shape_manual(name = NULL, values = c(Direct = 16, Cached = 15, Narrow = 17),
                     breaks = c("Direct", "Cached", "Narrow"),
                     labels = c("Direct", "Cached (fastVEP: 65 kb)", "Cached (fastVEP: 1 kb)")) +
  labs(y = "Time per genome (min)", x = NULL) +
  theme(panel.grid.major.x = element_blank())
# Both matrices have one common diverging, log2 colour scale centred on parity.
matrix_data <- bind_rows(
  scenario |> transmute(row, gain, x, family = "Whole genome by recipe"),
  summary_rows |> filter(scenario == "full", startsWith(arm, "af001")) |>
    transmute(row, gain, x = match(assay, c("panel", "wes", "wgs")), family = "Full recipe by assay")
) |> mutate(y = 6 - as.integer(row), x = x + ifelse(family == "Full recipe by assay", 3.32, 0))
matrix_plot <- ggplot(matrix_data, aes(x, y)) +
  geom_tile(aes(fill = log2(gain)), height = .95, width = .983) +
  geom_text(aes(label = fold(gain), colour = gain > 5 | gain < .55), family = family,
            fontface = "bold", size = 8.6 / .pt) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = ink), guide = "none") +
  scale_fill_gradientn(colours = c("#A83B14", "#F2F5F6", "#004F47"),
                       limits = c(-1.25, 4), values = scales::rescale(c(-1.25, 0, 4)),
                       guide = "none") +
  txt(1, 2, "—", 9, muted) +
  txt(c(2, 5.32), 6.7, c("Whole genome by recipe", "Full recipe by assay"), 8.6, ink, "bold") +
  txt(c(1:3, 1:3 + 3.32), 5.98, c("Base", "Light", "Full", "Panel", "Exome", "Genome"), 8, muted) +
  scale_y_continuous(breaks = 1:5, labels = rev(rows), limits = c(.44, 7.1), expand = expansion()) +
  scale_x_continuous(breaks = NULL, expand = expansion()) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid.major = element_blank(), axis.text.y = element_text(colour = ink))
register("Fig3_recipes", list(times, matrix_plot), c(73, 56))

#### 4  When does a local build pay for itself? ####
# Sum exclusive-node time across parts. Exclude source preparation, transfer
# and scheduling; these estimates are not elapsed time on a parallel cluster.
build <- read_tsv("data/builds.tsv") |>
  filter(scenario == "full", set == "bp") |> group_by(annotator) |>
  summarise(cost = sum(wall_s), sites = sum(records), .groups = "drop")
economics <- wgs |> left_join(build, by = "annotator", relationship = "many-to-one") |>
  mutate(even = cost / (saved_min * 60), days = (1000 * saved_min * 60 - cost) / 86400)
published <- read_tsv("results/builds_table.tsv") |>
  filter(scenario == "full", startsWith(cache, "gnomAD")) |>
  mutate(row = series(names(tools)[match(sub(" [0-9].*$", "", annotator), tools)],
                      ifelse(miss_width == "1 kb", "af001_n10", "af001"))) |> arrange(row)
stopifnot(all(economics$sites == 18869857), all(economics$row == published$row),
          all(economics$cost == published$build_s),
          all(abs(economics$even - published$break_even_genomes) < .00501),
          all(abs(economics$days - published$node_days_net_1000) < .051))
# Report the threshold as a continuous estimate and also show integer decisions.
payback <- blank(c(0, 100), c(.25, 6.9)) +
  txt(c(.4, 24, 47, 74, 91), 6.47,
      c("Pipeline", "Build (h)", "Genomes to break even", "Estimate", "First net gain"),
      8.3, ink, "bold", c(0, .5, .5, .5, .5)) +
  line(.4, 6, 99.5, 6, rule, .4) +
  txt(.4, economics$y+.45, as.character(economics$row), 8, ink, "bold", 0) +
  txt(24, economics$y+.45, sprintf("%.2f", economics$cost/3600), 8.5, muted) +
  line(32+4.4*(0:7), 1, 32+4.4*(0:7), 5.85, rule, .28) +
  txt(32+4.4*(0:7), .65, 0:7, 7.8, muted) +
  line(32, economics$y+.45, 32+4.4*economics$even, economics$y+.45, teal, 1) +
  annotate("point", 32+4.4*economics$even, economics$y+.45, size = 2.4, colour = teal) +
  txt(74, economics$y+.45, sprintf("%.2f", economics$even), 8.6) +
  txt(91, economics$y+.45, paste(floor(economics$even) + 1, "genomes"), 8.5, teal, "bold")

# Label selected cohort sizes directly and use a signed scale around zero.
sizes <- c(1, 5, 10, 100, 1000)
selected <- economics |> crossing(N = sizes) |>
  mutate(k = match(N, sizes), hours = (N * saved_min * 60 - cost) / 3600)
net_plot <- ggplot(selected, aes(k, y)) +
  geom_tile(aes(fill = asinh(hours)), height = .94, width = .985) +
  geom_text(aes(label = ifelse(abs(hours) >= 100, sprintf("%+.0f", hours), sprintf("%+.1f", hours)),
                colour = hours > 45 | hours < -5), family = family, fontface = "bold", size = 8.5/.pt) +
  scale_fill_gradientn(colours = c("#A83B14", "#FBF6F0", "#F2F6F6", "#004F47", "#003D39"),
                       values = scales::rescale(asinh(c(-10, -1, 0, 500, 4000))),
                       limits = asinh(c(-10, 4000)), guide = "none") +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = ink), guide = "none") +
  scale_y_continuous(breaks = 1:5, labels = rev(rows), expand = expansion()) +
  scale_x_continuous(breaks = 1:5, labels = c("1", "5", "10", "100", "1,000"), expand = expansion(),
                     position = "top") +
  labs(x = "Net node-hours saved by number of genomes", y = NULL) +
  theme(panel.grid.major = element_blank(), axis.text.y = element_text(colour = ink),
        axis.title.x = element_text(face = "bold", margin = margin(b = 4)))
register("Fig4_payback", list(payback, net_plot), c(57, 55))

#### S1  Same genomes in the same order across pipelines ####
ordering <- blue |> filter(annotator == "vep116") |> arrange(cohort, miss) |>
  transmute(sample, idx = row_number(), rate = miss)
individual <- blue |> left_join(ordering, by = "sample", relationship = "many-to-one")
stopifnot(all(individual$miss == individual$rate))
profile <- ggplot(individual, aes(idx, speed)) +
  geom_vline(xintercept = 20.5, colour = rule, linewidth = .5) +
  geom_segment(aes(xend = idx, y = 1, yend = speed, colour = miss), linewidth = .52) +
  geom_point(aes(colour = miss), size = 1.65) +
  facet_grid(row ~ ., switch = "y") +
  scale_colour_gradientn(colours = c("#00796E", "#447493", "#8465A0", "#B0401F"),
                         values = scales::rescale(c(.05, .08, .12, .215)), limits = c(.05, .215),
                         breaks = c(.05, .10, .15, .20), labels = c("5%", "10%", "15%", "20%"),
                         name = "Miss rate", guide = guide_colourbar(barwidth = unit(52, "mm"),
                         barheight = unit(2, "mm"), title.position = "left", title.vjust = .5)) +
  scale_y_log10(breaks = c(1, 4, 16), labels = c("1×", "4×", "16×"), limits = c(1, 20)) +
  scale_x_continuous(position = "top", breaks = c(10.5, 30.5), labels = c("KPGP", "SGDP"),
                     expand = expansion(add = .6)) +
  labs(x = NULL, y = "Speed-up over direct") +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 0, size = 8),
        axis.text.x = element_text(colour = ink, face = "bold", size = 8.5),
        panel.grid.major.x = element_blank(), legend.title = element_text(size = 8, margin = margin(r = 10)))

allhits <- full |> filter(arm == "rerun") |> mutate(y = 5 - as.integer(tool))
allhits_med <- allhits |> group_by(y) |> summarise(md = median(speed), .groups = "drop")
again <- ggplot(allhits, aes(speed, y)) +
  geom_point(position = position_jitter(height = .21, width = 0, seed = 41),
             size = 1.45, colour = blue_col, alpha = .45) +
  geom_point(data = allhits_med, aes(md, y), shape = 23, colour = ink, fill = "white", stroke = .75, size = 2.3) +
  txt(410, allhits_med$y, fold(allhits_med$md), 8.3, ink, "bold") +
  scale_y_continuous(breaks = 1:4, labels = rev(tools), limits = c(.5, 4.5)) +
  scale_x_log10(breaks = c(8, 16, 32, 64, 128, 256), limits = c(7, 500)) +
  labs(y = NULL, x = "Speed-up over direct when every variant is cached (×)") +
  theme(panel.grid.major.y = element_blank())
register("FigS1_genomes", list(profile, again), c(102, 47))

#### S2  Matched hardware and core limits ####
cal <- runs |> filter(experiment == "calibration") |>
  group_by(annotator, sample) |> mutate(speed = wall_s[arm == "uncached"] / wall_s) |>
  ungroup() |> filter(startsWith(arm, "af001")) |>
  mutate(row = series(annotator, arm)) |>
  inner_join(select(blue, sample, row, prod = speed), by = c("sample", "row"), relationship = "one-to-one")
stopifnot(nrow(cal) == 30, all(cal$status == "ok"), all(cal$threads == 8))
hardware <- ggplot(cal, aes(y = speed, x = prod)) +
  geom_abline(slope = 1, intercept = 0, colour = muted, linetype = "dashed", linewidth = .4) +
  geom_point(aes(colour = row, shape = row), size = 2.1, alpha = .88) +
  scale_x_log10(breaks = c(1, 2, 4, 8, 16), limits = c(1, 18)) +
  scale_y_log10(breaks = c(1, 2, 4, 8, 16), limits = c(1, 18)) +
  scale_shape_manual(values = c(16, 15, 17, 18, 1)) +
  scale_colour_manual(values = c(ink, "#975315", "#6357A5", teal, teal)) +
  labs(x = "Xeon Broadwell speed-up (×)", y = "EPYC Rome speed-up (×)") +
  theme(legend.position = "right", legend.key.height = unit(7, "mm"), legend.margin = margin(l = 12))
scaling <- runs |> filter(experiment == "scaling", is.na(mem_gb))
stopifnot(all(scaling$status == "ok"))
cores <- scaling |> group_by(annotator, sample, arm, cores) |>
  summarise(sec = mean(wall_s), .groups = "drop") |>
  group_by(annotator, sample, cores) |> mutate(gain = sec[arm == "uncached"] / sec) |>
  ungroup() |> filter(startsWith(arm, "af001")) |> mutate(row = series(annotator, arm))
scale_check <- read_tsv("results/scaling_table.tsv") |> filter(is.na(mem_gb), startsWith(arm, "af001"))
stopifnot(nrow(cores) == 44, all(abs(inner_join(cores, scale_check,
  by = c("sample", "annotator", "cores", "arm"), relationship = "one-to-one",
  unmatched = "error") |> with(gain - speedup)) < .00501))
processor <- ggplot(cores, aes(cores, gain, colour = sample, shape = sample)) +
  geom_line(linewidth = .54) + geom_point(size = 1.9) +
  facet_wrap(~row, nrow = 1) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 8, 16), limits = c(1, 16)) +
  scale_y_log10(breaks = c(1, 2, 4, 8, 16), limits = c(.95, 16)) +
  scale_colour_manual(values = c(teal, rust), labels = c("KPGP-00128 · 8.2% misses", "LP6005592-DNA_C05 · 21.0% misses")) +
  scale_shape_manual(values = c(16, 17), labels = c("KPGP-00128 · 8.2% misses", "LP6005592-DNA_C05 · 21.0% misses")) +
  labs(x = "Allocated cores", y = "Speed-up over direct (×)") +
  theme(panel.grid.major.x = element_blank(), strip.text.x = element_text(size = 8))
register("FigS2_hardware", list(hardware, processor), c(72, 64))
source("export.R")
