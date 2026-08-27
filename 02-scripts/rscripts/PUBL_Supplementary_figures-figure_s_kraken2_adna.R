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
    select(sample_id, material) |>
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

# Stitch together
plot <- panel_a + panel_b +
  plot_layout(widths = c(0.4, 0.6)) +
  plot_annotation(tag_levels = "a")

ggsave(snakemake@output[["pdf"]],
       plot = plot,
       width = 160,
       height = 180,
       unit = "mm",
       useDingbats = FALSE)

ggsave(snakemake@output[["png"]],
       plot = plot,
       width = 160,
       height = 180,
       unit = "mm",
       dpi = 300)
