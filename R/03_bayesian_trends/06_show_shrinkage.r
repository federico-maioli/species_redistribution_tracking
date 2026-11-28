# plot shrinkage ---------------------------------------------------------
library(here)
library(broom)
library(purrr)
library(tidyverse)

data <- readRDS(here("R/data/processed/derived_quantities_sdm.rds"))


data <- data |> mutate(species = str_replace_all(species, " ", "_"), # clean species names
                       sp_region = paste(species, region, sep = "_")
)

# center data

data <- data |> group_by(region) |> mutate(
  year_c = (year - mean(year, na.rm = TRUE))/10 # center year
)  |> ungroup() |>
  group_by(sp_region) |> # calculate species-specific anomalies
  mutate(across(
    c(cog_y, cog_x, depth_niche, thermal_niche),
    ~ .x - mean(.x, na.rm = TRUE),
    .names = "{.col}_c"
  )) |>  # calculated anomalies
  ungroup()

regions <- c("EBS", "GOA", "BC", "USWC", "NEUS-SS", "GOM", "BS", "NS", "CBS", "BAL", "NIC")

# independent linear fits (latitude) ---------------------------------------
lm_slopes <- data %>%
  group_by(sp_region, region) %>%
  do(broom::tidy(lm(cog_y_c ~ 0 + year_c, data = .))) %>%
  ungroup() %>%
  transmute(sp_region, region,
            lm = estimate,
            lm_lo = estimate - 1.96 * std.error,
            lm_hi = estimate + 1.96 * std.error)

# hierarchical model slopes --------------------------------------------------
bayes_slopes <- readRDS(here('R/data/processed/bayesian_species_trends.rds')) %>%
  filter(outcome == "lat_shift") %>%
  mutate(sp_region = paste(species, region, sep = "_")) %>%
  select(sp_region, bayes = median_slope, b_lo = lower_95, b_hi = upper_95)

# regional slope (global + region deviation), posterior median
fit <- readRDS(here("R/03_bayesian_trends/fitted/m_stud.rds"))
draws <- posterior::as_draws_df(fit, variable = c("b_cogyc_year_c", "r_region__cogyc"), regex = TRUE)
reg_slopes <- tibble(region = regions) %>%
  mutate(m = map_dbl(region, ~ median(draws$b_cogyc_year_c + draws[[paste0("r_region__cogyc[", .x, ",year_c]")]])),
         region = factor(region, levels = regions))

# order populations within region by independent estimate
slopes <- inner_join(lm_slopes, bayes_slopes, by = "sp_region") %>%
  mutate(region = factor(region, levels = regions)) %>%
  arrange(region, desc(lm)) %>%
  group_by(region) %>%
  mutate(y = -row_number()) %>%
  ungroup()

model_colors <- c("Independent linear fit" = "#2c7fb8", "Hierarchical model" = "#f03b20")
off <- 0.17 # vertical offset between the two estimates

ggplot(slopes) +
  geom_rect(data = filter(slopes, y %% 2 == 0), aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
            fill = "grey90", alpha = 0.5, inherit.aes = FALSE) +
  geom_vline(data = reg_slopes, aes(xintercept = m, linetype = "Regional slope\n(hierarchical model)"),
             colour = "black", linewidth = 0.5, key_glyph = "path") +
  geom_linerange(aes(xmin = lm_lo, xmax = lm_hi, y = y + off, colour = "Independent linear fit"), linewidth = 0.3) +
  geom_linerange(aes(xmin = b_lo, xmax = b_hi, y = y - off, colour = "Hierarchical model"), linewidth = 0.3) +
  geom_point(aes(x = lm, y = y + off, colour = "Independent linear fit"), shape = 21, fill = "white", size = 0.9, stroke = 0.4) +
  geom_point(aes(x = bayes, y = y - off, colour = "Hierarchical model"), size = 0.8) +
  facet_wrap(~region, scales = "free", ncol = 4) +
  scale_y_continuous(expand = expansion(add = 0.33)) +
  scale_colour_manual(values = model_colors, breaks = names(model_colors)) +
  scale_linetype_manual(values = c("Regional slope\n(hierarchical model)" = "dashed"), name = NULL) +
  labs(x = "Latitudinal shift (km decade<sup>-1</sup>)", y = "Populations, ordered by independent estimate", colour = NULL) +
  theme_bw(base_size = 8, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 7),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = ggtext::element_markdown(),
    legend.position = c(0.88, 0.15),
    legend.key.width = unit(0.8, "cm")
  )

# save plot
ggsave(
  here('output/figures/supp/shrinkage_supp.png'),
  width = 178,
  height = 210,
  dpi = 600,
  units = "mm",
  bg = "white"
)
