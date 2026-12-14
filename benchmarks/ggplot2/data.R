# Read the v0.6 snapshot only. Never fetch results or regenerate the published tables.
read_tsv <- function(file) read.delim(file.path("..", file), quote = "", check.names = FALSE)
runs <- read_tsv("data/runs.tsv")
samples <- read_tsv("data/genomes.tsv") |>
  filter(role == "evaluation", assembly == "GRCh38")
stopifnot(nrow(samples) == 40, all(table(samples$cohort) == 20))
tools <- c(vep116 = "Ensembl VEP", snpeff = "SnpEff", veprs = "vep-rs", fastvep = "fastVEP")
rows <- c("Ensembl VEP", "SnpEff", "vep-rs", "fastVEP   1 kb", "fastVEP   65 kb")
series <- function(an, arm) {
  label <- ifelse(an == "fastvep", ifelse(grepl("_n10$", arm), rows[4], rows[5]), tools[an])
  factor(label, levels = rows)
}

# Pair within a job. Panels have three repeats: use the per-arm median BEFORE dividing.
raw <- runs |> filter(experiment == "campaign")
stopifnot(all(raw$status == "ok"), all(raw$threads == 8), all(raw$cluster == "itccprod"),
          setequal(raw$sample, samples$sample))
jobs <- raw |>
  group_by(scenario, assay, annotator, sample, `repeat`) |>
  summarise(ok = n_distinct(host) == 1 && n_distinct(arm) == n() &&
              n_distinct(records) == 1 && all(c("uncached", "rerun", "af001", "cohort") %in% arm),
            .groups = "drop")
stopifnot(all(jobs$ok))
timed <- raw |>
  group_by(scenario, assay, annotator, sample, arm) |>
  summarise(time = median(wall_s), miss = first(misses) / first(records),
            count = first(records), reps = n(), stable = n_distinct(misses) == 1 &&
              n_distinct(records) == 1, .groups = "drop")
stopifnot(all(timed$stable), all(timed$reps == ifelse(timed$assay == "panel", 3, 1)))
pairs <- timed |>
  group_by(scenario, assay, annotator, sample) |>
  mutate(direct = time[arm == "uncached"], rerun = time[arm == "rerun"]) |>
  ungroup() |> filter(arm != "uncached") |>
  left_join(select(samples, sample, cohort), by = "sample", relationship = "many-to-one") |>
  mutate(speed = direct / time, saved = (direct - time) / 60,
         tool = factor(tools[annotator], levels = tools), row = series(annotator, arm),
         cache = ifelse(startsWith(arm, "af001"), "Blueprint", "Extended"))

# Check against all scenario and assay tables. Type 6 matches statistics.quantiles (exclusive).
q1 <- function(x) quantile(x, .25, type = 6, names = FALSE)
q3 <- function(x) quantile(x, .75, type = 6, names = FALSE)
summary_rows <- pairs |>
  group_by(scenario, assay, annotator, tool, row, arm) |>
  summarise(n = n(), D = median(direct) / 60, C = median(time) / 60,
            gain = median(speed), low = q1(speed), high = q3(speed),
            saved_min = median(saved), .groups = "drop")
check_table <- function(file, key, observed) {
  tab <- read_tsv(file)
  tab$annotator <- names(tools)[match(sub(" [0-9].*$", "", tab$annotator), tools)]
  tab$arm <- paste0(ifelse(tab$cache == "cohort", "cohort",
                           ifelse(startsWith(tab$cache, "rerun"), "rerun", "af001")),
                    ifelse(tab$miss_width == "1 kb", "_n10", ""))
  test <- inner_join(observed, tab, by = c(key, "annotator", "arm"), relationship = "one-to-one")
  stopifnot(nrow(test) == nrow(tab), nrow(test) == nrow(observed), all(test$n == 40),
            all(abs(test$gain - test$speedup) <= .00501),
            all(abs(test$low - test$speedup_q1) <= .00501),
            all(abs(test$high - test$speedup_q3) <= .00501),
            all(abs(test$D * 60 - test$direct_s) <= if (key == "scenario") .501 else .051),
            all(abs(test$C * 60 - test$cached_s) <= .051),
            all(abs(test$saved_min * 60 - test$saved_s) <= if (key == "scenario") .501 else .051))
}
check_table("results/scenarios_table.tsv", "scenario", filter(summary_rows, assay == "wgs"))
check_table("results/assays_table.tsv", "assay", filter(summary_rows, scenario == "full"))

full <- pairs |> filter(assay == "wgs", scenario == "full")
new <- full |> filter(arm != "rerun")
blue <- new |> filter(cache == "Blueprint")
wgs <- summary_rows |>
  filter(scenario == "full", assay == "wgs", startsWith(arm, "af001")) |>
  arrange(row) |> mutate(y = 6 - as.integer(row))
# Hold source width fixed when extending the cache; never pool the two fastVEP settings.
changes <- new |>
  select(row, sample, cache, time, miss) |>
  pivot_wider(names_from = cache, values_from = c(time, miss)) |>
  mutate(reduction = 100 * (1 - time_Extended / time_Blueprint))
stopifnot(nrow(changes) == 200, all(changes$miss_Extended <= changes$miss_Blueprint))
print(changes |> group_by(row) |> summarise(faster = sum(reduction > 0),
                                           median_pct = median(reduction)))
print(select(wgs, row, D, C, gain, saved_min))
