library(data.table)
library(tidyverse)
library(patchwork)

gg_color_hue <- function(n) {
  hues <- seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

# Load data
adna_samples <- fread(snakemake@params[["info"]])
adna_nreads <- fread(snakemake@params[["lca_results"]])
adna_total_reads <- fread(snakemake@params[["nreads"]])

# Prepare data for plotting
adna_cclades <- adna_nreads |>
  mutate(name = if_else(name != "Candida",
                        map_chr(name, function(n) str_c(str_split_1(n, " ")[1:2], collapse = " ")),
                        name)) |>
  select(-taxid) |>
  mutate(cluster = case_when(
      name %in% c("Candida albicans", "Candida dubliniensis", "Candida tropicalis") ~ "C. a/d/t",
      name %in% c("Candida jiufengensis", "Candida pseudojiufengensis") ~ "C. j/p",
      name %in% c("Candida margitis", "Candida orthopsilosis", "Candida parapsilosis", "Candida theae") ~ "C. m/o/p/t",
      name == "Candida oxycetoniae" ~ "C. o",
      name == "Candida" ~ "shared"
    ),
    cluster = factor(cluster, levels = c("C. a/d/t", "C. j/p", "C. m/o/p/t", "C. o", "shared"))
  ) |>
  pivot_longer(-c(name, cluster), names_to = "sample", values_to = "count") |>
  summarise(count = sum(count),
            .by = c(sample, cluster)) |>
  left_join(adna_total_reads, by = "sample") |>
  left_join(adna_samples |>
            select(sample_id, material) |>
            distinct(),
            by = c("sample" = "sample_id")) |>
  arrange(material, sample) |>
  (\(x) mutate(x, sample = factor(sample, levels = unique(x$sample))))() |>
  arrange(sample, cluster)

adna_calbicans <- adna_nreads |>
  mutate(name = if_else(name != "Candida",
                        map_chr(name, function(n) str_c(str_split_1(n, " ")[1:2], collapse = " ")),
                        name)) |>
  select(-taxid) |>
  mutate(cluster = case_when(
      name %in% c("Candida albicans", "Candida dubliniensis", "Candida tropicalis") ~ str_replace(name, "Candida", "C."),
      name %in% c("Candida jiufengensis", "Candida pseudojiufengensis",
                  "Candida margitis", "Candida orthopsilosis", "Candida parapsilosis", "Candida theae",
                  "Candida oxycetoniae") ~ "other Candida",
      name == "Candida" ~ "shared"
    ),
    cluster = factor(cluster, levels = c("C. albicans", "C. dubliniensis", "C. tropicalis",
                                         "other Candida", "shared"))
  ) |>
  pivot_longer(-c(name, cluster), names_to = "sample", values_to = "count") |>
  summarise(count = sum(count),
            .by = c(sample, cluster)) |>
  left_join(adna_total_reads, by = "sample") |>
  left_join(adna_samples |>
            select(sample_id, material) |>
            distinct(),
            by = c("sample" = "sample_id")) |>
  arrange(material, sample) |>
  (\(x) mutate(x, sample = factor(sample, levels = unique(x$sample))))() |>
  arrange(sample, cluster)

# Plot
## Panel A: overview of fraction of Candida reads in the ancient samples
panel_a <- adna_cclades |>
  mutate(frac = count / nReads) |>
  mutate(total_frac = sum(frac), .by = c(sample, material)) |>
  filter(total_frac > 0.00001) |>
  arrange(desc(total_frac)) |>
  (\(x) mutate(x, sample = factor(sample, levels = rev(unique(x$sample)))))() |>
  ggplot(aes(x = sample, y = frac, group = sample)) +
  geom_col(aes(fill = cluster)) +
  coord_flip() +
  facet_grid(material ~ ., scales = "free_y", space = "free") +
  labs(y = "fraction of total sequences",
       fill = "assigned to clade") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c(gg_color_hue(5)[1:4],
                               "grey80")) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "top",
    axis.title.y = element_blank(),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    legend.key.width = unit(3, "mm"),
    legend.key.height = unit(3, "mm"),
    panel.grid.major.x = element_line(colour = "grey50",
                                      linewidth = 0.5,
                                      linetype = 3)
  ) +
  guides(fill = guide_legend(nrow = 2))

## Panel B: overview of the samples with evidence for C. albicans 
calbicans_samples <- adna_calbicans |>
    mutate(total = sum(count), .by = sample) |>
    filter(total >= 100, cluster == "C. albicans") |>
    arrange(desc(count)) |>
    pull(sample)

panel_b <- adna_calbicans |>
  filter(sample %in% calbicans_samples) |>
  mutate(sample = factor(sample, levels = rev(calbicans_samples))) |>
  ggplot(aes(x = sample, y = count, group = sample)) +
  geom_col(aes(fill = cluster)) +
  facet_grid(material ~ ., scales = "free", space = "free") +
  coord_flip() +
  labs(y = "number of total sequences",
       fill = "assigned to") +
  scale_fill_manual(values = c(gg_color_hue(5)[1:4],
                               "grey80")) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "top",
    axis.title.y = element_blank(),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    legend.key.width = unit(3, "mm"),
    legend.key.height = unit(3, "mm"),
    panel.grid.major.x = element_line(colour = "grey50",
                                      linewidth = 0.5,
                                      linetype = 3)
  ) +
  guides(fill = guide_legend(nrow = 2))

## Stitch together
plot <- panel_a + panel_b +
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
