library(brms)
library(isdbayes)
library(tidyverse)
library(tidybayes)

dat <- readRDS("full-tasr-isd/paired_data/paired_dw_data.RDS")

dat <- dat |>
  mutate(time = factor(time, levels = c("start", "end")),
         sample = interaction(Stream, time, drop = TRUE))

dat <- dat |>
  group_by(sample) |>
  mutate(counts = 1,
         xmin = min(dw),
         xmax = max(dw))

fit <- brm(
  dw | vreal(counts, xmin, xmax) ~ time * source + (1 | Stream) + (1 | sample),
  data = dat,
  family = paretocounts(),
  stanvars = stanvars,
  prior = c(
    prior(normal(-1.5, 0.5), class = Intercept),
    prior(normal(0, 0.3), class = b),
    prior(exponential(3), class = sd)
  ),
  chains = 1,
  cores = 1,
  seed = 1,
  iter = 100
)

fit <- update(fit,
               cores = 4,
               chains = 4, 
               iter = 1000)
saveRDS(fit, "full-tasr-isd/paired_fit_brms.RDS")

summary(fit)

# change in lambda (end - start) for each category
change <- dat |>
  ungroup() |>
  distinct(source, time) |>
  mutate(counts = 1, xmin = min(dat$dw), xmax = max(dat$dw)) |>
  add_epred_draws(fit, re_formula = NA) |>
  ungroup() |>
  select(source, time, .draw, .epred) |>
  tidyr::pivot_wider(names_from = time, values_from = .epred) |>
  mutate(diff = end - start)

change |> group_by(source) |> median_qi(diff)

change |>
  ggplot(aes(y = diff,
             x = source,
             fill = after_stat(y > 0))) +
  stat_halfeye()


# change in lambda for each stream
stream_change <- dat |>
  ungroup() |>
  distinct(Stream, source, time, sample, xmin, xmax) |>
  mutate(counts = 1) |>
  add_epred_draws(fit, re_formula = NULL) |>
  ungroup() |>
  select(Stream, source, time, .draw, .epred) |>
  tidyr::pivot_wider(names_from = time, values_from = .epred) |>
  mutate(diff = end - start)

stream_summary <- stream_change |>
  group_by(Stream, source) |>
  median_qi(diff)

ggplot(stream_summary, aes(diff, reorder(Stream, diff), color = source)) +
  geom_pointrange(aes(xmin = .lower, xmax = .upper)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Change in λ (end - start)", y = "Stream", color = "Source")

ggplot(stream_summary,
       aes(y = diff,
           x = reorder(Stream, diff),
           color = source,
           ymin = .lower,
           ymax = .upper)) +
  geom_pointrange() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Change in λ (end - start)", y = "Stream", color = "Source")

stream_change |>
  ggplot(aes(y = diff,
             x = Stream,
             fill = after_stat(y > 0))) +
  stat_halfeye()


dat |>
  ungroup() |>
  distinct(Stream, source, time, sample, xmin, xmax) |>
  mutate(counts = 1) |>
  add_epred_draws(fit, re_formula = NULL) |>
  ungroup() |>
  select(Stream, source, time, .draw, .epred) |>
  ggplot(aes(y = .epred,
             x = time,
             fill = source)) +
  stat_halfeye() +
  facet_grid( ~ Stream, scales = "free_x")


dat |>
  ungroup() |>
  distinct(Stream, source, time, sample, xmin, xmax) |>
  mutate(counts = 1) |>
  add_epred_draws(fit, re_formula = NULL) |>
  filter(.draw<100)|>
  ungroup() |>
  select(Stream, source, time, .draw, .epred) |>
  ggplot(aes(y = .epred,
             x = time,
             color = source)) +
  geom_line(aes(group = .draw), alpha = 0.5, linewidth = 0.01) +
  facet_grid( ~ Stream, scales = "free_x")
