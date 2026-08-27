library(data.table)
library(tidyverse)
library(ggbreak)
library(patchwork)

gg_color_hue <- function(n) {
  hues <- seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

# Load data
k2 <- fread("05-results/TAXO_Kraken2_ar_bac_plas_vir_hum_fun_plant_uni_vert-HMP_samples.tsv") |>
  pivot_longer(-taxon, names_to = "sample", values_to = "count") |>
  mutate(subject_id = map_chr(sample, function(x) str_split_1(x, "-")[1]),
         tissue = map_chr(sample, function(x) str_split_1(x, "-")[2]))

# Plot
kingdom_overview <- k2 |>
  filter(taxon %in% c("unassigned", "bacteria", "archaea", "viruses",
                      "other eukaryota", "total fungi")) |>
  mutate(total = sum(count), .by = sample) |>
  mutate(frac = count / total,
         taxon = if_else(taxon == "total fungi", "fungi", taxon),
         taxon = factor(taxon, levels = c("fungi", "unassigned", "bacteria",
                                          "archaea", "viruses", "other eukaryota")),
         tissue = factor(tissue, levels = c("plaque", "tongue", "stool"))) |>
  arrange(taxon, desc(sample)) |> 
  (\(x) mutate(x, sample = factor(sample, levels = unique(x$sample))))()

plot_colours <- gg_color_hue(6)
plot <- kingdom_overview |>
  ggplot(aes(x = subject_id, y = frac, group = subject_id)) +
  geom_col(aes(fill = taxon), position = position_stack(reverse = TRUE)) +
  facet_grid(tissue ~ ., scales = "free", space = "free_y") +
  labs(y = "fraction of sequences") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c(plot_colours[1], "grey80", plot_colours[3:6])) +
  coord_flip() +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_blank(),
    strip.text.y = element_text(size = 8),
    axis.text.y = element_text(size = 6),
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
            tissue = unique(tissue),
            .by = c(sample, species)) |>
  mutate(frac = count / total,
         tissue = factor(tissue, levels = c("plaque", "tongue", "stool")))

ggsave(snakemake@output[["pdf"]],
       plot = plot,
       width = 160,
       height = 140,
       unit = "mm",
       useDingbats = FALSE)

ggsave(snakemake@output[["png"]],
       plot = plot,
       width = 160,
       height = 140,
       unit = "mm",
       dpi = 300)
