library(data.table)
library(tidyverse)
library(ggbreak)
library(patchwork)

gg_color_hue <- function(n) {
  hues <- seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

# Load data
sample_info <- fread("01-resources/aDNA_samples.tsv") |>
    select(sample_id, material, sample_age) |>
    distinct()
k2 <- fread("05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-aDNA_samples_shotgun.tsv") |>
    pivot_longer(-taxon, names_to = "sample", values_to = "count") |>
    left_join(sample_info, by = c("sample" = "sample_id"))

# Plot
## Panel A: overview of the kingdoms
panel_a_colours <- gg_color_hue(6)
panel_a <- k2 |>
  filter(taxon %in% c("unassigned", "bacteria", "archaea", "viruses",
                      "other eukaryota", "total fungi")) |>
  mutate(total = sum(count), .by = sample) |>
  mutate(frac = count / total,
         taxon = if_else(taxon == "total fungi", "fungi", taxon),
         taxon = factor(taxon, levels = c("fungi", "unassigned", "bacteria",
                                          "archaea", "viruses", "other eukaryota")),
         material = factor(material, levels = c("dental calculus", "palaeofaeces", "latrine"))) |>
  arrange(taxon, desc(sample)) |> 
  (\(x) mutate(x, sample = factor(sample, levels = unique(x$sample))))() |>
  ggplot(aes(x = sample, y = frac, group = sample)) +
  geom_col(aes(fill = taxon), position = position_stack(reverse = TRUE)) +
  facet_grid(material ~ ., scales = "free", space = "free_y") +
  labs(y = "fraction of sequences") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c(panel_a_colours[1], "grey80", panel_a_colours[3:6])) +
  coord_flip() +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text.y = element_text(size = 8),
    axis.text.y = element_text(size = 4),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y  = element_blank(),
    legend.key.size = unit(3, "mm"),
  )

## Panel B: overview of the fungal species
fungal_species <- k2 |>
  filter(taxon != "total fungi") |>
  mutate(total = sum(count), .by = sample) |>
  filter(!(taxon %in% c("unassigned", "bacteria", "archaea", "viruses",
                        "other eukaryota", "total fungi"))) |>
  mutate(rank = str_count(taxon, " "),
         rank = case_when(rank == 0 ~ "family or genus",
                          rank == 1 ~ "species",
                          rank > 1 ~ "strain")) |>
  filter(rank %in% c("species", "strain")) |>
  mutate(species = map_chr(taxon, function(n) str_c(str_split_1(n, " ")[1:2], collapse = " "))) |>
  summarise(count = sum(count),
            total = unique(total),
            material = unique(material),
            .by = c(sample, species)) |>
  mutate(frac = count / total,
         material = factor(material, levels = c("dental calculus", "palaeofaeces", "latrine")))

high_relab_fungi <- fungal_species |>
  filter(frac > 0.0001) |>
  summarise(n = n(), .by = species)

panel_b <- fungal_species |>
  mutate(species = if_else(species %in% high_relab_fungi$species,
                           str_replace(species, "[a-z]+", "."),
                           "other fungal species")) |>
  arrange(desc(count)) |>
  (\(x) mutate(x, species = factor(species, levels = unique(x$species))))() |>
  mutate(species = fct_relevel(species, "C. albicans", after = 0),
         species = fct_relevel(species, "other fungal species", after = Inf)) |>
  arrange(species, desc(sample)) |> 
  (\(x) mutate(x, sample = factor(sample, levels = unique(x$sample))))() |>
  ggplot(aes(x = sample, y = frac, group = sample)) +
  geom_col(aes(fill = species), position = position_stack(reverse = TRUE)) +
  facet_grid(material ~ ., scales = "free", space = "free_y") +
  labs(x = "fungal species",
       y = "fraction of sequences") +
  scale_y_break(c(0.025, 0.1)) +
  scale_y_continuous(labels = scales::percent_format(),
                     breaks = c(0.01, 0.02, 0.1, 0.15)) +
  coord_flip() +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "right",
    strip.background = element_blank(),
    strip.text.y = element_text(size = 8),
    axis.text.y = element_text(size = 4),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    legend.key.width = unit(3, "mm"),
    legend.key.height = unit(3, "mm"),
    legend.text = element_text(size = 6, face = "italic")
  )

## Panel C: time-line
age_bins <- k2 |>
  filter(taxon == "Candida albicans SC5314") |>
  mutate(calbicans_pos = count >= 10,
         age_bin = case_when(
           sample_age <= 2000 ~ sample_age,
           sample_age > 2000 & sample_age <= 10000 ~ cut(sample_age,
                                                         breaks = seq(2000, 10000, 500),
                                                         labels = FALSE),
           sample_age > 10000 ~ cut(sample_age,
                                    breaks = seq(10000, 105000, 2500),
                                    labels = FALSE)
         ),
         age_bin = case_when(
           sample_age <= 2000 ~ age_bin,
           sample_age > 2000 & sample_age <= 10000 ~ 2000 + age_bin * 500,
           sample_age > 10000 ~ 10000 + age_bin * 2500
         ),
        age_bin = age_bin * (-1),
        material = factor(material, levels = c("dental calculus", "palaeofaeces"))
  )

  arrange(material, desc(age_bin), desc(calbicans_pos)) |>
  mutate(y = rank(calbicans_pos), .by = c(material, age_bin))

age_bins_summary <- age_bins |>
  filter(calbicans_pos) |>
  summarise(, count = n(), .by = c(material, age_bin))

age_bins_dotmat <- data.frame(
    x = rep(age_bins_summary$age_bin, times = age_bins_summary$count),
    material = rep(age_bins_summary$material, times = age_bins_summary$count),
    y = unlist(map(age_bins_summary$count, function(x) seq(1, x, 1)))
  ) |>
  mutate(y = if_else(material == "palaeofaeces", y * (-1), y))

panel_c <- age_bins_dotmat |>
  ggplot(aes(x = x, y = y)) +
  geom_point(aes(colour = material), size = 3.5) +
  geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.5) +
  labs(x = "sample age [BP]",
       y = "number of individuals") +
  scale_x_continuous(limits = c(-10000, 0),
                     breaks = seq(-10000, 0, 2000),
                     labels = format(rev(seq(0, 10000, 2000)), big.mark = ",")) +
  scale_y_continuous(breaks = seq(-5, 5, 1),
                     labels = c(rev(seq(1, 5, 1)), seq(0, 5, 1))) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.5, 1),
    legend.title = element_blank(),
    legend.frame = element_blank(),
    legend.justification.inside = c("center", "top"),
    panel.grid.major = element_line(linewidth = 0.3,
                                    linetype = 3,
                                    colour = "grey50"),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  ) +
  guides(colour = guide_legend(nrow = 1))

# Stitch together
plot <- panel_a + panel_b + panel_c +
  plot_layout(widths = c(0.4, 0.6),
              heights = c(0.85, 0.15),
              design = c("AB
                          CC")) +
  plot_annotation(tag_levels = "a")

ggsave(snakemake@output[["pdf"]],
       plot = plot,
       width = 160,
       height = 240,
       unit = "mm",
       useDingbats = FALSE)

ggsave(snakemake@output[["png"]],
       plot = plot,
       width = 160,
       height = 240,
       unit = "mm",
       dpi = 300)
