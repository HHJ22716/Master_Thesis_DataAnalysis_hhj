library(readxl)
library(dplyr)
library(stringr)
library(tidyr)
library(vegan)
library(ggplot2)
library(tibble)
library(purrr)
library(scales)
library(car)
library(grid)

############################################################
# SECTION 0. OPTIONAL: CREATE OUTPUT FOLDERS
############################################################

dir.create("tables", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

############################################################
# SECTION 1. READ DATA AND STANDARDIZE IDENTIFIERS
#
# Goal:
# Prepare arthropod data, landscape metrics, and LUI data.
#
# Outputs from this section:
#   none directly, but creates the core merged datasets
############################################################

hej <- read_excel("Hejing_subset_pitfall.xlsx")
land <- read_excel("landscape_metrics_250m_500m.xlsx", sheet = "plot_level_landscape")
plot_meta <- read_excel("Plotfile_2026.xlsx")

fix_plot_id <- function(x) {
  x <- str_trim(as.character(x))
  prefix <- str_extract(x, "^[A-Za-z]+")
  number <- str_extract(x, "[0-9]+$")
  paste0(prefix, str_pad(number, width = 2, side = "left", pad = "0"))
}

hej <- hej %>%
  mutate(Plot_ID = fix_plot_id(Plot_ID))

land_heg <- land %>%
  rename(Plot_ID = plotID) %>%
  mutate(Plot_ID = fix_plot_id(Plot_ID)) %>%
  filter(str_detect(Plot_ID, "^HEG"))

# Join LUI by Exploratories plot code
plot_lui <- plot_meta %>%
  transmute(
    Plot_ID = fix_plot_id(epplotid),
    G_STD_2024 = as.numeric(G_STD_2024),
    M_STD_2024 = as.numeric(M_STD_2024),
    F_STD_2024 = as.numeric(F_STD_2024),
    LUI_2024 = as.numeric(LUI_2024)
  ) %>%
  filter(str_detect(Plot_ID, "^HEG")) %>%
  distinct()

land_heg <- land_heg %>%
  left_join(plot_lui, by = "Plot_ID") %>%
  mutate(
    LUI = LUI_2024,
    LUI_z = as.numeric(scale(LUI_2024)),
    LUI_01 = (LUI_2024 - min(LUI_2024, na.rm = TRUE)) /
      (max(LUI_2024, na.rm = TRUE) - min(LUI_2024, na.rm = TRUE))
  )

############################################################
# SECTION 2. DESCRIPTION OF BIODIVERSITY FOUND OVERALL
#
# Goal:
# Describe taxonomic coverage and data resolution before filtering.
#
# Outputs from this section:
#   Table 1: overall dataset overview
#   Table S1: taxonomic resolution by plot
#   Table S2: order-only records summary
#   Table S3: unresolved family labels summary
############################################################

hej_full <- hej %>%
  filter(!is.na(Plot_ID)) %>%
  mutate(
    Family = as.character(Family),
    Order = as.character(Order),
    unresolved_family_label = !is.na(Family) & str_detect(str_to_lower(Family), "unknown|mix"),
    resolved_family = !is.na(Family) & !unresolved_family_label,
    order_only = is.na(Family) & !is.na(Order),
    no_order_no_family = is.na(Family) & is.na(Order)
  )

dataset_overview <- hej_full %>%
  summarise(
    n_plots = n_distinct(Plot_ID),
    n_records = n(),
    total_individuals = sum(Count, na.rm = TRUE),
    resolved_family_individuals = sum(Count[resolved_family], na.rm = TRUE),
    order_only_individuals = sum(Count[order_only], na.rm = TRUE),
    unresolved_family_label_individuals = sum(Count[unresolved_family_label], na.rm = TRUE),
    no_order_no_family_individuals = sum(Count[no_order_no_family], na.rm = TRUE),
    prop_resolved_family = resolved_family_individuals / total_individuals,
    prop_order_only = order_only_individuals / total_individuals,
    prop_unresolved_family_label = unresolved_family_label_individuals / total_individuals,
    prop_no_order_no_family = no_order_no_family_individuals / total_individuals,
    resolved_families = n_distinct(Family[resolved_family]),
    unresolved_family_labels = n_distinct(Family[unresolved_family_label]),
    orders_in_order_only_records = n_distinct(Order[order_only])
  )

taxonomic_resolution_by_plot <- hej_full %>%
  group_by(Plot_ID) %>%
  summarise(
    total_individuals = sum(Count, na.rm = TRUE),
    resolved_family_individuals = sum(Count[resolved_family], na.rm = TRUE),
    order_only_individuals = sum(Count[order_only], na.rm = TRUE),
    unresolved_family_label_individuals = sum(Count[unresolved_family_label], na.rm = TRUE),
    no_order_no_family_individuals = sum(Count[no_order_no_family], na.rm = TRUE),
    prop_resolved_family = resolved_family_individuals / total_individuals,
    prop_order_only = order_only_individuals / total_individuals,
    prop_unresolved_family_label = unresolved_family_label_individuals / total_individuals,
    prop_no_order_no_family = no_order_no_family_individuals / total_individuals,
    .groups = "drop"
  )

order_only_summary <- hej_full %>%
  filter(order_only) %>%
  group_by(Order) %>%
  summarise(
    total_individuals = sum(Count, na.rm = TRUE),
    n_records = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(total_individuals))

unresolved_family_summary <- hej_full %>%
  filter(unresolved_family_label) %>%
  group_by(Family) %>%
  summarise(
    total_individuals = sum(Count, na.rm = TRUE),
    n_records = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(total_individuals))

write.csv(dataset_overview, "tables/Table1_dataset_overview.csv", row.names = FALSE)
write.csv(taxonomic_resolution_by_plot, "tables/TableS1_taxonomic_resolution_by_plot.csv", row.names = FALSE)
write.csv(order_only_summary, "tables/TableS2_order_only_summary.csv", row.names = FALSE)
write.csv(unresolved_family_summary, "tables/TableS3_unresolved_family_summary.csv", row.names = FALSE)

############################################################
# SECTION 3. DESCRIPTION OF FAMILY-LEVEL BIODIVERSITY BY PLOT
#
# Goal:
# Build resolved family-level community data and describe
# richness, diversity, evenness, and dominance by plot.
#
# Outputs from this section:
#   Table 2: family-level biodiversity indices by plot
#   Table S4: resolved family totals
#   Table S5: top resolved families
#   Figure 1: taxonomic resolution by plot
#   Figure 2: resolved family rank-abundance curves
############################################################

hej_resolved <- hej_full %>%
  filter(resolved_family)

fam_plot <- hej_resolved %>%
  group_by(Plot_ID, Family) %>%
  summarise(
    abundance = sum(Count, na.rm = TRUE),
    .groups = "drop"
  )

bio_plot <- fam_plot %>%
  group_by(Plot_ID) %>%
  summarise(
    family_richness = n_distinct(Family),
    total_abundance = sum(abundance, na.rm = TRUE),
    shannon_family = diversity(abundance, index = "shannon"),
    simpson_family = diversity(abundance, index = "simpson"),
    .groups = "drop"
  )

comm_family <- fam_plot %>%
  pivot_wider(
    names_from = Family,
    values_from = abundance,
    values_fill = 0
  )

comm_mat <- comm_family %>%
  column_to_rownames("Plot_ID") %>%
  as.matrix()

calc_pielou <- function(x) {
  x <- x[x > 0]
  if (length(x) <= 1) return(NA_real_)
  H <- vegan::diversity(x, index = "shannon")
  H / log(length(x))
}

calc_top_share <- function(x, top_n = 1) {
  if (sum(x, na.rm = TRUE) == 0) return(NA_real_)
  sum(sort(x, decreasing = TRUE)[1:min(top_n, length(x))], na.rm = TRUE) / sum(x, na.rm = TRUE)
}

even_dom_metrics <- tibble(
  Plot_ID = rownames(comm_mat),
  pielou_family = apply(comm_mat, 1, calc_pielou),
  top_family_share = apply(comm_mat, 1, calc_top_share, top_n = 1),
  top3_family_share = apply(comm_mat, 1, calc_top_share, top_n = 3),
  top5_family_share = apply(comm_mat, 1, calc_top_share, top_n = 5)
)

sample_info <- hej_resolved %>%
  group_by(Plot_ID) %>%
  summarise(
    n_records = n(),
    n_dates = n_distinct(Collection_date),
    .groups = "drop"
  )

bio_plot <- bio_plot %>%
  left_join(sample_info, by = "Plot_ID") %>%
  left_join(even_dom_metrics, by = "Plot_ID")

fam_totals_resolved <- hej_resolved %>%
  group_by(Family) %>%
  summarise(
    total_abundance = sum(Count, na.rm = TRUE),
    n_plots = n_distinct(Plot_ID),
    .groups = "drop"
  ) %>%
  arrange(desc(total_abundance))

top_families <- fam_totals_resolved %>%
  slice_head(n = 8)

write.csv(bio_plot, "tables/Table2_family_level_indices_by_plot.csv", row.names = FALSE)
write.csv(fam_totals_resolved, "tables/TableS4_resolved_family_totals.csv", row.names = FALSE)
write.csv(top_families, "tables/TableS5_top_resolved_families.csv", row.names = FALSE)

# Figure 1: taxonomic resolution by plot
taxonomic_resolution_plot_long <- taxonomic_resolution_by_plot %>%
  select(
    Plot_ID,
    prop_resolved_family,
    prop_order_only,
    prop_unresolved_family_label,
    prop_no_order_no_family
  ) %>%
  pivot_longer(
    cols = c(
      prop_resolved_family,
      prop_order_only,
      prop_unresolved_family_label,
      prop_no_order_no_family
    ),
    names_to = "Resolution_class",
    values_to = "Proportion"
  ) %>%
  mutate(
    Resolution_class = dplyr::recode(
      Resolution_class,
      prop_resolved_family = "Resolved family",
      prop_order_only = "Order only",
      prop_unresolved_family_label = "Unresolved mix",
      prop_no_order_no_family = "No order / no family"
    ),
    Resolution_class = factor(
      Resolution_class,
      levels = c("No order / no family", "Order only", "Resolved family", "Unresolved mix")
    )
  )

p_tax_resolution <- ggplot(
  taxonomic_resolution_plot_long,
  aes(x = Plot_ID, y = Proportion, fill = Resolution_class)
) +
  geom_col() +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Plot",
    y = "Proportion of individuals",
    fill = "Taxonomic resolution"
  ) +
  theme_bw()


#print(p_tax_resolution)

ggsave(
  "figures/Figure1_taxonomic_resolution_by_plot.png",
  p_tax_resolution,
  width = 8,
  height = 5,
  dpi = 300
)

dev.new()
print(p_tax_resolution)


# Figure 2: rank-abundance curves
rank_abund_resolved <- fam_plot %>%
  group_by(Plot_ID) %>%
  arrange(desc(abundance), .by_group = TRUE) %>%
  mutate(
    rank = row_number(),
    rel_abundance = abundance / sum(abundance, na.rm = TRUE)
  ) %>%
  ungroup()

p_rank_abund <- ggplot(rank_abund_resolved, aes(x = rank, y = rel_abundance, group = Plot_ID)) +
  geom_line() +
  geom_point(size = 1.3) +
  facet_wrap(~ Plot_ID, scales = "free_y") +
  labs(
    x = "Family rank within plot",
    y = "Relative abundance"
  ) +
  theme_bw()

ggsave(
  "figures/Figure2_resolved_family_rank_abundance_curves.png",
  p_rank_abund,
  width = 10,
  height = 8,
  dpi = 300
)
dev.new()
print(p_rank_abund)
############################################################
# SECTION 4. DESCRIPTION OF PLOT LANDSCAPE STRUCTURE
# AND LAND-USE INTENSITY
#
# Goal:
# Summarize LUI, fragmentation, and heterogeneity before
# fitting ecological models.
#
# Outputs from this section:
#   Table 3: predictor summary by plot
#   Table S6: predictor correlations for 250 m model set
#   Table S7: predictor correlations for 500 m model set
############################################################

predictor_table <- land_heg %>%
  select(
    Plot_ID,
    G_STD_2024, M_STD_2024, F_STD_2024, LUI_2024, LUI, LUI_z, LUI_01,
    shannon_class1_250m, shannon_class1_500m,
    total_fragments_250m, total_fragments_500m,
    landuse_richness_class1_250m, landuse_richness_class1_500m,
    simpson_class1_250m, simpson_class1_500m,
    pielou_evenness_class1_250m, pielou_evenness_class1_500m,
    largest_class_share_250m, largest_class_share_500m,
    starts_with("prop_250m_c1_"),
    starts_with("prop_500m_c1_")
  )

dat_family <- bio_plot %>%
  inner_join(predictor_table, by = "Plot_ID") %>%
  mutate(
    log_total_abundance = log1p(total_abundance)
  )

plot_predictor_summary <- dat_family %>%
  select(
    Plot_ID,
    LUI,
    shannon_class1_250m, shannon_class1_500m,
    total_fragments_250m, total_fragments_500m,
    landuse_richness_class1_250m, landuse_richness_class1_500m
  )

write.csv(plot_predictor_summary, "tables/Table3_plot_level_predictor_summary.csv", row.names = FALSE)

predictors_250 <- dat_family %>%
  select(LUI_z, shannon_class1_250m, total_fragments_250m)

predictors_500 <- dat_family %>%
  select(LUI_z, shannon_class1_500m, total_fragments_500m)

cor_250 <- round(cor(predictors_250, use = "pairwise.complete.obs"), 2)
cor_500 <- round(cor(predictors_500, use = "pairwise.complete.obs"), 2)

write.csv(cor_250, "tables/TableS6_combined_predictor_correlations_250m.csv")
write.csv(cor_500, "tables/TableS7_combined_predictor_correlations_500m.csv")

############################################################
# SECTION 5. COMBINED MODELS FOR FAMILY-LEVEL INDICES
#
# Goal:
# Fit combined models with LUI, heterogeneity, and fragmentation.
#
# Main model sets:
#   250 m: response ~ LUI_z + shannon_class1_250m + total_fragments_250m
#   500 m: response ~ LUI_z + shannon_class1_500m + total_fragments_500m
#
# Outputs from this section:
#   Table 4: combined model coefficients
#   Table 5: 250 m vs 500 m comparison
#   Table S8: VIF values
#   Figure 3: partial effects for focal responses
#   Figure S1: coefficient plot for all combined models
############################################################

responses_main <- c(
  "family_richness",
  "shannon_family",
  "simpson_family",
  "log_total_abundance",
  "pielou_family",
  "top_family_share",
  "top3_family_share",
  "top5_family_share"
)

nice_response_names <- c(
  family_richness = "Family richness",
  shannon_family = "Shannon family diversity",
  simpson_family = "Simpson family diversity",
  log_total_abundance = "Log total abundance",
  pielou_family = "Pielou family evenness",
  top_family_share = "Top family share",
  top3_family_share = "Top 3 family share",
  top5_family_share = "Top 5 family share"
)

fit_combined_model <- function(response, radius = c("250m", "500m"), data) {
  radius <- match.arg(radius)
  
  if (radius == "250m") {
    form <- as.formula(
      paste(response, "~ LUI_z + shannon_class1_250m + total_fragments_250m")
    )
  } else {
    form <- as.formula(
      paste(response, "~ LUI_z + shannon_class1_500m + total_fragments_500m")
    )
  }
  
  lm(form, data = data)
}

models_250 <- setNames(
  lapply(responses_main, fit_combined_model, radius = "250m", data = dat_family),
  responses_main
)

models_500 <- setNames(
  lapply(responses_main, fit_combined_model, radius = "500m", data = dat_family),
  responses_main
)

extract_combined_results <- function(mod, response_label, radius_label) {
  s <- summary(mod)
  coefs <- as.data.frame(s$coefficients)
  coefs$Term <- rownames(coefs)
  
  coefs %>%
    filter(Term != "(Intercept)") %>%
    transmute(
      Response = response_label,
      Radius = radius_label,
      Term = Term,
      Estimate = Estimate,
      SE = `Std. Error`,
      t = `t value`,
      P = `Pr(>|t|)`,
      Adj_R2 = s$adj.r.squared,
      R2 = s$r.squared,
      AIC = AIC(mod)
    )
}

combined_results_250 <- map2_dfr(
  models_250,
  names(models_250),
  ~ extract_combined_results(.x, nice_response_names[[.y]], "250 m")
)

combined_results_500 <- map2_dfr(
  models_500,
  names(models_500),
  ~ extract_combined_results(.x, nice_response_names[[.y]], "500 m")
)

combined_results <- bind_rows(combined_results_250, combined_results_500) %>%
  mutate(
    Term = dplyr::recode(
      Term,
      LUI_z = "Land-use intensity",
      shannon_class1_250m = "Landscape heterogeneity",
      shannon_class1_500m = "Landscape heterogeneity",
      total_fragments_250m = "Fragmentation",
      total_fragments_500m = "Fragmentation"
    ),
    across(c(Estimate, SE, t, P, Adj_R2, R2, AIC), ~ round(.x, 3))
  ) %>%
  arrange(Response, Radius, P)

write.csv(combined_results, "tables/Table4_combined_family_level_models.csv", row.names = FALSE)

model_comparison <- bind_rows(
  tibble(
    Response = unname(nice_response_names[names(models_250)]),
    Radius = "250 m",
    Adj_R2 = map_dbl(models_250, ~ summary(.x)$adj.r.squared),
    R2 = map_dbl(models_250, ~ summary(.x)$r.squared),
    AIC = map_dbl(models_250, AIC)
  ),
  tibble(
    Response = unname(nice_response_names[names(models_500)]),
    Radius = "500 m",
    Adj_R2 = map_dbl(models_500, ~ summary(.x)$adj.r.squared),
    R2 = map_dbl(models_500, ~ summary(.x)$r.squared),
    AIC = map_dbl(models_500, AIC)
  )
) %>%
  mutate(across(c(Adj_R2, R2, AIC), ~ round(.x, 3))) %>%
  arrange(Response, AIC)

write.csv(model_comparison, "tables/Table5_combined_model_comparison_250m_vs_500m.csv", row.names = FALSE)

extract_vif_table <- function(mod, response_label, radius_label) {
  vif_vals <- car::vif(mod)
  tibble(
    Response = response_label,
    Radius = radius_label,
    Term = names(vif_vals),
    VIF = as.numeric(vif_vals)
  )
}

vif_table <- bind_rows(
  map2_dfr(models_250, names(models_250), ~ extract_vif_table(.x, nice_response_names[[.y]], "250 m")),
  map2_dfr(models_500, names(models_500), ~ extract_vif_table(.x, nice_response_names[[.y]], "500 m"))
) %>%
  mutate(
    Term = dplyr::recode(
      Term,
      LUI_z = "Land-use intensity",
      shannon_class1_250m = "Landscape heterogeneity",
      shannon_class1_500m = "Landscape heterogeneity",
      total_fragments_250m = "Fragmentation",
      total_fragments_500m = "Fragmentation"
    ),
    VIF = round(VIF, 3)
  )

write.csv(vif_table, "tables/TableS8_vif_combined_models.csv", row.names = FALSE)

best_radius_by_response <- model_comparison %>%
  group_by(Response) %>%
  slice_min(order_by = AIC, n = 1, with_ties = FALSE) %>%
  ungroup()

write.csv(best_radius_by_response, "tables/TableS9_best_radius_by_response.csv", row.names = FALSE)

# Figure 3: partial effects for focal responses only
make_partial_plot_data <- function(mod, focal_term, xseq = 100) {
  mf <- model.frame(mod)
  terms_all <- attr(terms(mod), "term.labels")
  
  newdat <- as.data.frame(lapply(mf[, terms_all, drop = FALSE], function(x) {
    if (is.numeric(x)) median(x, na.rm = TRUE) else levels(x)[1]
  }))
  
  xvals <- seq(
    min(mf[[focal_term]], na.rm = TRUE),
    max(mf[[focal_term]], na.rm = TRUE),
    length.out = xseq
  )
  
  newdat <- newdat[rep(1, xseq), , drop = FALSE]
  newdat[[focal_term]] <- xvals
  
  pred <- predict(mod, newdata = newdat, se.fit = TRUE)
  
  tibble(
    x = xvals,
    fit = pred$fit,
    se = pred$se.fit,
    lwr = pred$fit - 1.96 * pred$se.fit,
    upr = pred$fit + 1.96 * pred$se.fit
  )
}

best_models <- list()
for (i in seq_len(nrow(best_radius_by_response))) {
  resp_nice <- best_radius_by_response$Response[i]
  resp_code <- names(nice_response_names)[match(resp_nice, nice_response_names)]
  rad <- best_radius_by_response$Radius[i]
  best_models[[resp_code]] <- if (rad == "250 m") models_250[[resp_code]] else models_500[[resp_code]]
}

plot_terms_df <- bind_rows(lapply(names(best_models), function(resp_code) {
  mod <- best_models[[resp_code]]
  response_nice <- nice_response_names[[resp_code]]
  radius_nice <- best_radius_by_response$Radius[match(response_nice, best_radius_by_response$Response)]
  terms_here <- attr(terms(mod), "term.labels")
  
  bind_rows(lapply(terms_here, function(term_name) {
    pd <- make_partial_plot_data(mod, term_name)
    pd$Response <- response_nice
    pd$Radius <- radius_nice
    pd$Predictor <- dplyr::recode(
      term_name,
      LUI_z = "Land-use intensity",
      shannon_class1_250m = "Landscape heterogeneity",
      shannon_class1_500m = "Landscape heterogeneity",
      total_fragments_250m = "Fragmentation",
      total_fragments_500m = "Fragmentation"
    )
    pd
  }))
}))
raw_points_best <- bind_rows(lapply(names(best_models), function(resp_code) {
  mod <- best_models[[resp_code]]
  response_nice <- nice_response_names[[resp_code]]
  radius_nice <- best_radius_by_response$Radius[match(response_nice, best_radius_by_response$Response)]
  mf <- model.frame(mod)
  resp_var <- all.vars(formula(mod))[1]
  terms_here <- attr(terms(mod), "term.labels")
  
  bind_rows(lapply(terms_here, function(term_name) {
    tibble(
      Response = response_nice,
      Radius = radius_nice,
      Predictor = dplyr::recode(
        term_name,
        LUI_z = "Land-use intensity",
        shannon_class1_250m = "Landscape heterogeneity",
        shannon_class1_500m = "Landscape heterogeneity",
        total_fragments_250m = "Fragmentation",
        total_fragments_500m = "Fragmentation"
      ),
      x = mf[[term_name]],
      y = mf[[resp_var]]
    )
  }))
}))

responses_to_plot <- c(
  "Family richness",
  "Shannon family diversity",
  "Top family share",
  "Top 5 family share"
)

plot_terms_df_small <- plot_terms_df %>%
  filter(Response %in% responses_to_plot)

raw_points_best_small <- raw_points_best %>%
  filter(Response %in% responses_to_plot)

p_partial_best <- ggplot() +
  geom_point(
    data = raw_points_best_small,
    aes(x = x, y = y),
    size = 2.3
  ) +
  geom_ribbon(
    data = plot_terms_df_small,
    aes(x = x, ymin = lwr, ymax = upr),
    alpha = 0.15
  ) +
  geom_line(
    data = plot_terms_df_small,
    aes(x = x, y = fit),
    linewidth = 0.9
  ) +
  facet_grid(Response ~ Predictor + Radius, scales = "free") +
  labs(x = NULL, y = NULL) +
  theme_bw()

ggsave(
  "figures/Figure3_partial_effects_focal_combined_models.png",
  p_partial_best,
  width = 12,
  height = 8,
  dpi = 300
)

dev.new()
print(p_partial_best)

# Supplementary coefficient plot
coef_plot_df <- combined_results %>%
  mutate(
    Response = factor(Response, levels = unique(Response)),
    Term = factor(Term, levels = c("Land-use intensity", "Landscape heterogeneity", "Fragmentation"))
  )

p_coef <- ggplot(coef_plot_df, aes(x = Estimate, y = Response)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(size = 2.5) +
  geom_errorbarh(aes(xmin = Estimate - 1.96 * SE, xmax = Estimate + 1.96 * SE), height = 0.15) +
  facet_grid(Radius ~ Term, scales = "free_x") +
  labs(x = "Coefficient estimate ± 95% CI", y = NULL) +
  theme_bw()

ggsave(
  "figures/FigureS1_coefficients_all_combined_models.png",
  p_coef,
  width = 12,
  height = 8,
  dpi = 300
)
dev.new()
print(p_coef)
############################################################
# SECTION 6. FAMILY COMPOSITION ANALYSIS
#
# Goal:
# Describe variation in family composition among plots and test
# whether LUI, heterogeneity, and fragmentation explain it.
#
# Outputs from this section:
#   Table 6: combined PERMANOVA results
#   Figure 4: clean NMDS
#   Figure S2: NMDS with three focal vectors
############################################################

env_dat_250 <- dat_family %>%
  select(
    Plot_ID,
    LUI_z,
    shannon_class1_250m,
    total_fragments_250m
  ) %>%
  distinct() %>%
  filter(Plot_ID %in% rownames(comm_mat)) %>%
  arrange(match(Plot_ID, rownames(comm_mat))) %>%
  column_to_rownames("Plot_ID")

env_dat_500 <- dat_family %>%
  select(
    Plot_ID,
    LUI_z,
    shannon_class1_500m,
    total_fragments_500m
  ) %>%
  distinct() %>%
  filter(Plot_ID %in% rownames(comm_mat)) %>%
  arrange(match(Plot_ID, rownames(comm_mat))) %>%
  column_to_rownames("Plot_ID")

stopifnot(identical(rownames(comm_mat), rownames(env_dat_250)))
stopifnot(identical(rownames(comm_mat), rownames(env_dat_500)))

set.seed(123)
nmds_family <- metaMDS(comm_mat, distance = "bray", k = 2, trymax = 200)

nmds_scores <- as.data.frame(scores(nmds_family, display = "sites"))
nmds_scores$Plot_ID <- rownames(nmds_scores)

p_nmds_clean <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2)) +
  geom_point(size = 3) +
  geom_text(aes(label = Plot_ID), nudge_y = 0.03, check_overlap = TRUE) +
  theme_bw() +
  labs(
    title = "NMDS of resolved family composition",
    subtitle = paste("Stress =", round(nmds_family$stress, 3)),
    x = "NMDS1",
    y = "NMDS2"
  )

ggsave(
  "figures/Figure4_clean_nmds_family_composition.png",
  p_nmds_clean,
  width = 8,
  height = 6,
  dpi = 300
)

dev.new()
print(p_nmds_clean)

permanova_250 <- adonis2(
  comm_mat ~ LUI_z + shannon_class1_250m + total_fragments_250m,
  data = env_dat_250,
  method = "bray",
  permutations = 999,
  by = "margin"
)

permanova_500 <- adonis2(
  comm_mat ~ LUI_z + shannon_class1_500m + total_fragments_500m,
  data = env_dat_500,
  method = "bray",
  permutations = 999,
  by = "margin"
)

extract_permanova_terms <- function(x, radius_label) {
  tab <- as.data.frame(x)
  tab$Term <- rownames(tab)
  
  tab %>%
    filter(Term %in% c(
      "LUI_z",
      "shannon_class1_250m", "shannon_class1_500m",
      "total_fragments_250m", "total_fragments_500m"
    )) %>%
    transmute(
      Radius = radius_label,
      Term = dplyr::recode(
        Term,
        LUI_z = "Land-use intensity",
        shannon_class1_250m = "Landscape heterogeneity",
        shannon_class1_500m = "Landscape heterogeneity",
        total_fragments_250m = "Fragmentation",
        total_fragments_500m = "Fragmentation"
      ),
      R2 = R2,
      F = F,
      P = `Pr(>F)`
    )
}

permanova_table <- bind_rows(
  extract_permanova_terms(permanova_250, "250 m"),
  extract_permanova_terms(permanova_500, "500 m")
) %>%
  mutate(across(c(R2, F, P), ~ round(.x, 3)))

write.csv(permanova_table, "tables/Table6_combined_permanova_family_composition.csv", row.names = FALSE)

envfit_250_small <- envfit(
  nmds_family,
  env_dat_250,
  permutations = 999
)

site_scores <- as.data.frame(scores(nmds_family, display = "sites"))
site_scores$Plot_ID <- rownames(site_scores)

vec_scores <- as.data.frame(scores(envfit_250_small, display = "vectors"))
vec_scores$Variable <- rownames(vec_scores)

vec_scores <- vec_scores %>%
  mutate(
    Label = dplyr::recode(
      Variable,
      LUI_z = "LUI",
      shannon_class1_250m = "Heterogeneity",
      total_fragments_250m = "Fragmentation"
    ),
    NMDS1s = NMDS1 * 0.35,
    NMDS2s = NMDS2 * 0.35
  )

p_nmds_vectors <- ggplot(site_scores, aes(x = NMDS1, y = NMDS2)) +
  geom_point(size = 3) +
  geom_text(aes(label = Plot_ID), nudge_y = 0.03, check_overlap = TRUE) +
  geom_segment(
    data = vec_scores,
    aes(x = 0, y = 0, xend = NMDS1s, yend = NMDS2s),
    arrow = arrow(length = unit(0.18, "cm")),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = vec_scores,
    aes(x = NMDS1s, y = NMDS2s, label = Label),
    nudge_x = 0.02,
    inherit.aes = FALSE
  ) +
  theme_bw() +
  labs(
    title = "NMDS of resolved family composition",
    subtitle = paste("Stress =", round(nmds_family$stress, 3)),
    x = "NMDS1",
    y = "NMDS2"
  )

ggsave(
  "figures/FigureS2_nmds_family_composition_three_vectors.png",
  p_nmds_vectors,
  width = 8,
  height = 6,
  dpi = 300
)
dev.new()
print(p_nmds_vectors)
############################################################
# SECTION 7. COMBINED MODELS FOR DOMINANT FAMILIES
#
# Goal:
# Test whether dominant families respond independently to LUI,
# heterogeneity, and fragmentation.
#
# Outputs from this section:
#   Table 7: combined dominant-family models
#   Figure 5: coefficient plot for dominant families
############################################################

top_family_plot <- fam_plot %>%
  semi_join(top_families, by = "Family") %>%
  pivot_wider(
    names_from = Family,
    values_from = abundance,
    values_fill = 0
  )

dat_top_families <- dat_family %>%
  select(
    Plot_ID,
    LUI_z,
    shannon_class1_250m, shannon_class1_500m,
    total_fragments_250m, total_fragments_500m
  ) %>%
  inner_join(top_family_plot, by = "Plot_ID")

fit_top_family_combined <- function(family_name, radius = c("250m", "500m"), data) {
  radius <- match.arg(radius)
  
  if (radius == "250m") {
    form <- as.formula(
      paste0("log1p(`", family_name, "`) ~ LUI_z + shannon_class1_250m + total_fragments_250m")
    )
  } else {
    form <- as.formula(
      paste0("log1p(`", family_name, "`) ~ LUI_z + shannon_class1_500m + total_fragments_500m")
    )
  }
  
  lm(form, data = data)
}

top_models_250 <- setNames(
  lapply(top_families$Family, fit_top_family_combined, radius = "250m", data = dat_top_families),
  top_families$Family
)

top_models_500 <- setNames(
  lapply(top_families$Family, fit_top_family_combined, radius = "500m", data = dat_top_families),
  top_families$Family
)

extract_top_results <- function(mod, family_name, radius_label) {
  s <- summary(mod)
  as.data.frame(s$coefficients) %>%
    tibble::rownames_to_column("Term") %>%
    filter(Term != "(Intercept)") %>%
    transmute(
      Family = family_name,
      Radius = radius_label,
      Term = dplyr::recode(
        Term,
        LUI_z = "Land-use intensity",
        shannon_class1_250m = "Landscape heterogeneity",
        shannon_class1_500m = "Landscape heterogeneity",
        total_fragments_250m = "Fragmentation",
        total_fragments_500m = "Fragmentation"
      ),
      Estimate = Estimate,
      SE = `Std. Error`,
      P = `Pr(>|t|)`,
      Adj_R2 = summary(mod)$adj.r.squared,
      AIC = AIC(mod)
    )
}

top_family_results <- bind_rows(
  map2_dfr(top_models_250, names(top_models_250), ~ extract_top_results(.x, .y, "250 m")),
  map2_dfr(top_models_500, names(top_models_500), ~ extract_top_results(.x, .y, "500 m"))
) %>%
  mutate(across(c(Estimate, SE, P, Adj_R2, AIC), ~ round(.x, 3))) %>%
  arrange(Family, Radius, P)

write.csv(top_family_results, "tables/Table7_combined_top_family_models.csv", row.names = FALSE)

p_top_coef <- ggplot(top_family_results, aes(x = Estimate, y = Family)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(size = 2.4) +
  geom_errorbarh(aes(xmin = Estimate - 1.96 * SE, xmax = Estimate + 1.96 * SE), height = 0.15) +
  facet_grid(Radius ~ Term, scales = "free_x") +
  labs(x = "Coefficient estimate ± 95% CI", y = NULL) +
  theme_bw()

ggsave(
  "figures/Figure5_coefficients_top_family_combined_models.png",
  p_top_coef,
  width = 12,
  height = 10,
  dpi = 300
)
dev.new()
print(p_top_coef)
############################################################
# SECTION 8. EXPLORATORY LANDSCAPE-ELEMENT ANALYSIS
#
# Goal:
# Screen individual land-cover element proportions against
# family-level responses.
#
# Note:
# This remains exploratory. It is not the main inferential model.
#
# Outputs from this section:
#   Table 8: exploratory landscape-element screen
#   Table S10: best landscape element per response and radius
############################################################

class_lookup <- c(
  "11"  = "Residential areas",
  "12"  = "Industry and commercial areas",
  "13"  = "Mixed areas",
  "21"  = "Transportation areas",
  "212" = "Road side greenery",
  "31"  = "Crop land",
  "32"  = "Orchards in crop land",
  "33"  = "Hop cultures",
  "34"  = "Grassland",
  "35"  = "Orchards on meadow",
  "36"  = "Horticultural land and graveyards",
  "37"  = "Nursery",
  "38"  = "Vineyard",
  "39"  = "Fruit orchard",
  "41"  = "Broad-leaf forest",
  "42"  = "Coniferous forest",
  "43"  = "Mixed forest",
  "51"  = "Deciduous tree crowns and single trees",
  "52"  = "Coniferous tree crowns and single trees",
  "53"  = "Hedges",
  "61"  = "Heath",
  "71"  = "Mire or peatland",
  "72"  = "Swamp",
  "81"  = "Rocks",
  "82"  = "Gravel",
  "83"  = "Boulders",
  "84"  = "Sand",
  "85"  = "Other bare landscape",
  "86"  = "Succession areas",
  "87"  = "Mining areas",
  "91"  = "Flowing water",
  "92"  = "Non-permanent water",
  "93"  = "Lake",
  "94"  = "Pond",
  "95"  = "Reservoir",
  "96"  = "Excavator lake"
)

pretty_landscape_name <- function(x) {
  code <- stringr::str_extract(x, "(?<=c1_)\\d+$")
  out <- class_lookup[code]
  out[is.na(out)] <- x[is.na(out)]
  unname(out)
}

prop_cols_250 <- grep("^prop_250m_c1_", names(dat_family), value = TRUE)
prop_cols_500 <- grep("^prop_500m_c1_", names(dat_family), value = TRUE)

varying_prop_cols_250 <- prop_cols_250[sapply(dat_family[prop_cols_250], function(x) sd(x, na.rm = TRUE) > 0)]
varying_prop_cols_500 <- prop_cols_500[sapply(dat_family[prop_cols_500], function(x) sd(x, na.rm = TRUE) > 0)]

responses_element <- c(
  "family_richness",
  "shannon_family",
  "simpson_family",
  "log_total_abundance",
  "pielou_family",
  "top_family_share",
  "top3_family_share",
  "top5_family_share"
)

extract_element_lm <- function(mod, response, predictor, radius) {
  s <- summary(mod)
  tibble(
    Response = response,
    Radius = radius,
    Predictor = predictor,
    Estimate = coef(summary(mod))[2, 1],
    SE = coef(summary(mod))[2, 2],
    P = coef(summary(mod))[2, 4],
    Adj_R2 = s$adj.r.squared,
    AIC = AIC(mod)
  )
}

element_results <- bind_rows(
  bind_rows(lapply(responses_element, function(resp) {
    bind_rows(lapply(varying_prop_cols_250, function(pred) {
      mod <- lm(as.formula(paste0(resp, " ~ `", pred, "`")), data = dat_family)
      extract_element_lm(mod, resp, pred, "250 m")
    }))
  })),
  bind_rows(lapply(responses_element, function(resp) {
    bind_rows(lapply(varying_prop_cols_500, function(pred) {
      mod <- lm(as.formula(paste0(resp, " ~ `", pred, "`")), data = dat_family)
      extract_element_lm(mod, resp, pred, "500 m")
    }))
  }))
) %>%
  mutate(
    Response = dplyr::recode(
      Response,
      family_richness = "Family richness",
      shannon_family = "Shannon family diversity",
      simpson_family = "Simpson family diversity",
      log_total_abundance = "Log total abundance",
      pielou_family = "Pielou family evenness",
      top_family_share = "Top family share",
      top3_family_share = "Top 3 family share",
      top5_family_share = "Top 5 family share"
    ),
    Predictor_label = pretty_landscape_name(Predictor),
    across(c(Estimate, SE, P, Adj_R2, AIC), ~ round(.x, 3))
  ) %>%
  arrange(Response, Radius, P)

write.csv(element_results, "tables/Table8_exploratory_landscape_element_screen.csv", row.names = FALSE)

best_element_per_response <- element_results %>%
  group_by(Response, Radius) %>%
  slice_min(order_by = P, n = 1, with_ties = FALSE) %>%
  ungroup()

write.csv(best_element_per_response, "tables/TableS10_best_element_per_response.csv", row.names = FALSE)

############################################################
# SECTION 9. OPTIONAL DIAGNOSTICS
#
# Goal:
# Save diagnostics for one focal best model.
#
# Outputs from this section:
#   Figure S3: residual diagnostics for best Shannon model
############################################################

diagnostic_response <- "shannon_family"
best_diag_radius <- best_radius_by_response %>%
  filter(Response == nice_response_names[[diagnostic_response]]) %>%
  pull(Radius)

m_diag <- if (best_diag_radius == "250 m") models_250[[diagnostic_response]] else models_500[[diagnostic_response]]

png("figures/FigureS3_residual_diagnostics_best_shannon_model.png", width = 1800, height = 1800, res = 300)
par(mfrow = c(2, 2))
plot(m_diag)
dev.off()


dev.new()
par(mfrow = c(2, 2))
plot(m_diag)

############################################################
# SECTION 10. SAVE A SIMPLE TEXT SUMMARY OBJECT
#
# Optional helper object for the student to inspect quickly
############################################################

analysis_summary <- list(
  dataset_overview = dataset_overview,
  family_indices_by_plot = bio_plot,
  predictor_summary = plot_predictor_summary,
  combined_model_results = combined_results,
  model_comparison = model_comparison,
  vif_table = vif_table,
  permanova_table = permanova_table,
  top_family_results = top_family_results,
  best_element_per_response = best_element_per_response
)

saveRDS(analysis_summary, "tables/analysis_summary_object.rds")



############################################################
# REVISED SECTION 5 FIGURE: PARTIAL EFFECTS WITHOUT EMPTY PANELS
# This version plots only the best radius selected for each response
# and removes empty facet panels.
############################################################

make_partial_plot_data <- function(mod, focal_term, xseq = 100) {
  mf <- model.frame(mod)
  terms_all <- attr(terms(mod), "term.labels")
  
  newdat <- as.data.frame(lapply(mf[, terms_all, drop = FALSE], function(x) {
    if (is.numeric(x)) median(x, na.rm = TRUE) else levels(x)[1]
  }))
  
  xvals <- seq(
    min(mf[[focal_term]], na.rm = TRUE),
    max(mf[[focal_term]], na.rm = TRUE),
    length.out = xseq
  )
  
  newdat <- newdat[rep(1, xseq), , drop = FALSE]
  newdat[[focal_term]] <- xvals
  
  pred <- predict(mod, newdata = newdat, se.fit = TRUE)
  
  tibble(
    x = xvals,
    fit = pred$fit,
    se = pred$se.fit,
    lwr = pred$fit - 1.96 * pred$se.fit,
    upr = pred$fit + 1.96 * pred$se.fit
  )
}

# choose best model per response from Table S9 object
best_models <- list()

for (i in seq_len(nrow(best_radius_by_response))) {
  resp_nice <- best_radius_by_response$Response[i]
  resp_code <- names(nice_response_names)[match(resp_nice, nice_response_names)]
  rad <- best_radius_by_response$Radius[i]
  
  best_models[[resp_code]] <- if (rad == "250 m") models_250[[resp_code]] else models_500[[resp_code]]
}

# choose only the focal responses for the main text figure
responses_to_plot <- c(
  "Family richness",
  "Shannon family diversity",
  "Top family share",
  "Top 5 family share"
)

# plotting data for fitted partial effects
plot_terms_df_small <- bind_rows(lapply(names(best_models), function(resp_code) {
  mod <- best_models[[resp_code]]
  response_nice <- nice_response_names[[resp_code]]
  
  if (!(response_nice %in% responses_to_plot)) return(NULL)
  
  radius_nice <- best_radius_by_response$Radius[match(response_nice, best_radius_by_response$Response)]
  terms_here <- attr(terms(mod), "term.labels")
  
  bind_rows(lapply(terms_here, function(term_name) {
    pd <- make_partial_plot_data(mod, term_name)
    pd$Response <- response_nice
    pd$Radius <- radius_nice
    pd$Predictor <- dplyr::recode(
      term_name,
      LUI_z = "Land-use intensity",
      shannon_class1_250m = "Landscape heterogeneity",
      shannon_class1_500m = "Landscape heterogeneity",
      total_fragments_250m = "Fragmentation",
      total_fragments_500m = "Fragmentation"
    )
    pd
  }))
}))

# raw points for the same selected models
raw_points_best_small <- bind_rows(lapply(names(best_models), function(resp_code) {
  mod <- best_models[[resp_code]]
  response_nice <- nice_response_names[[resp_code]]
  
  if (!(response_nice %in% responses_to_plot)) return(NULL)
  
  radius_nice <- best_radius_by_response$Radius[match(response_nice, best_radius_by_response$Response)]
  mf <- model.frame(mod)
  resp_var <- all.vars(formula(mod))[1]
  terms_here <- attr(terms(mod), "term.labels")
  
  bind_rows(lapply(terms_here, function(term_name) {
    tibble(
      Response = response_nice,
      Radius = radius_nice,
      Predictor = dplyr::recode(
        term_name,
        LUI_z = "Land-use intensity",
        shannon_class1_250m = "Landscape heterogeneity",
        shannon_class1_500m = "Landscape heterogeneity",
        total_fragments_250m = "Fragmentation",
        total_fragments_500m = "Fragmentation"
      ),
      x = mf[[term_name]],
      y = mf[[resp_var]]
    )
  }))
}))

# optional: append the chosen radius into the response label
# so the reader can see which scale was retained
plot_terms_df_small <- plot_terms_df_small %>%
  mutate(Response_lab = paste0(Response, " (", Radius, ")"))

raw_points_best_small <- raw_points_best_small %>%
  mutate(Response_lab = paste0(Response, " (", Radius, ")"))

# final figure: no Radius facet, therefore no empty panels
p_partial_best <- ggplot() +
  geom_point(
    data = raw_points_best_small,
    aes(x = x, y = y),
    size = 2.3
  ) +
  geom_ribbon(
    data = plot_terms_df_small,
    aes(x = x, ymin = lwr, ymax = upr),
    alpha = 0.15
  ) +
  geom_line(
    data = plot_terms_df_small,
    aes(x = x, y = fit),
    linewidth = 0.9
  ) +
  facet_grid(Response_lab ~ Predictor, scales = "free") +
  labs(x = NULL, y = NULL) +
  theme_bw()

ggsave(
  "figures/Figure3_partial_effects_focal_combined_models.png",
  p_partial_best,
  width = 10,
  height = 8,
  dpi = 300
)  

dev.new()
print(p_partial_best)

