library(data.table)
library(tidyverse)
library(patchwork)

# Load data
breadth_depth <- fread(snakemake.params[["breadth_depth"]])
edit_distance <- fread(snakemake.params[["edit_distance"]])
misincorp <- fread(snakemake.params[["misincorporations"]])
rlengths <- fread(snakemake.params[["read_lengths"]])

# Plot
## Panel A: read length distribution
panel_a <- rlengths |>
  pivot_longer(-readlength_bp, names_to = "sample", values_to = "count") |>
  mutate(total = sum(count), .by = sample) |>
  mutate(frac = count / total) |>
  ggplot(aes(x = readlength_bp, y = frac, group = sample)) +
  geom_line(aes(colour = sample), linewidth = 0.5) +
  labs(x = "DNA molecule length [bp]",
       y = "fraction of sequences") +
  scale_x_continuous(breaks = seq(50, 250, 50)) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_classic(base_size = 8) +
  theme(
    axis.line = element_blank(),
    legend.title = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.05, 0.95),
    legend.justification = c("left", "top"),
  )

## Panel B: damage
damage_profile <- misincorp |>
  pivot_longer(-c(sample, end, pos), names_to = "substitution", values_to = "freq") |>
  mutate(substitution = case_when(
                          substitution %in% c("C>T", "G>A") ~ substitution,
                          substitution %in% c("T>C", "A>G") ~ "transitions",
                          T ~ "transversions"
                        ),
         substitution = factor(substitution, levels = c("C>T", "G>A",
                                                        "transitions", "transversions"))) |>
  summarise(freq = mean(freq), .by = c(sample, end, pos, substitution)) |>
  mutate(end = if_else(end == "3p", "3' end of the read", "5' end of the read"),
         end = factor(end, levels = c("5' end of the read", "3' end of the read")),
         pos = if_else(end == "3' end of the read",
                       (pos - 25) * (-1),
                       pos + 1)
  )

panel_b <- damage_profile %>%
  ggplot(aes(x = pos, y = freq, group = substitution)) +
  geom_line(aes(colour = substitution, alpha = substitution), size = 0.6) +
  facet_grid(sample ~ end) +
  labs(x = "position from the 5' end of the read",
       y = "frequency") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_colour_manual(values = c("#F44336", "#2196F3", "#CE93D8", "#A5D6A7")) +
  scale_alpha_manual(values = c(1, 1, 0.8, 0.8)) +
  theme_classic(base_size = 8) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 6),
        legend.title = element_blank(),
        strip.background = element_blank()) +
  guides(colour = guide_legend(nrow = 2, keyheight = unit(3, "mm")))

## Panel C: edit distance
panel_c <- edit_distance |>
  pivot_longer(-edit_distance, names_to = "sample", values_to = "count") |>
  filter(edit_distance < 10) |>
  mutate(total = sum(count), .by = sample) |>
  mutate(frac = count / total) |>
  ggplot(aes(x = edit_distance, y = frac)) +
  geom_col(aes(fill = sample)) +
  facet_wrap(~ sample, ncol = 2) +
  labs(x = "edit distance to the reference genome",
       y = "fraction of sequences") +
  scale_x_continuous(breaks = seq(0, 8, 2)) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_classic(base_size = 8) +
  theme(
    legend.position = "none",
    axis.line = element_blank(),
    strip.background = element_blank()
  )

## Panel D: breadth
panel_d <- breadth_depth |>
  filter(sample %in% c("BIT001", "Zape2")) |>
  mutate(chr = str_match(chr, "Ca22chr([A-Z0-9])A*_C_albicans_SC5314")[,2],
         chr = factor(chr, levels = c(seq(1, 7), "R", "M"))) |>
  ggplot(aes(x = chr, y = breadth, group = sample)) +
  geom_line(aes(colour = sample), linewidth = 0.5) +
  labs(x = "chromosomes of C. albicans SC5314",
       y = "genome breadth") +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_classic(base_size = 8) +
  theme(
    axis.line = element_blank(),
    legend.title = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.05, 0.53),
    legend.justification = c("left", "center"),
    panel.grid.major.y = element_line(color = "grey50",
                                      linewidth = 0.3,
                                      linetype = 3)
  ) +
  guides(colour = guide_legend(nrow = 1))

## Stitch together
plot <- panel_a + panel_b + panel_c + panel_d +
  plot_layout(design = "AB
                        CB
                        DB") +
  plot_annotation(tag_levels = "a")

ggsave(snakemake@output[["pdf"]],
       plot = plot,
       width = 160,
       height = 160,
       unit = "mm",
       useDingbats = FALSE)

ggsave(snakemake@output[["png"]],
       plot = plot,
       width = 160,
       height = 160,
       unit = "mm",
       dpi = 300)
