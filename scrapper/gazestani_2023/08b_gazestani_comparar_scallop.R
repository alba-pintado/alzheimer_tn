# =============================================================================
# 08b_gazestani_comparar_scallop.R
# Alba Pintado
#
# Compara el ruido Scallop propio (08a) con el del pipeline de referencia
# (tablas de Maxi) y los modelos ajustados con cada uno (04, con y sin
# RUIDO_PROPIO=1).
#   (1) Por núcleo: correlación de Spearman entre los dos ruidos, por tipo.
#   (2) Por subpoblación: correlación de los efectos del modelo A y qué pasa
#       con propio en los contrastes con FDR < 0,1 de Maxi.
#
# Entrada : data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv
#           data/maxi_2026-12-16/scallop_propio/<tipo>_ruido_propio.csv
#           results/05_ruido/Gazestani_NPH/{scallop,scallop_propio}/resumen_A_subpoblaciones.csv
# Salida  : results/05_ruido/Gazestani_NPH/comparacion_scallop/
#
# Referencia: Ibañez-Solé O et al. 2022, https://doi.org/10.7554/eLife.80380
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(ggplot2); library(patchwork) })
raiz <- path.expand("~/Documentos/proyectos/alzheimer_tn")
ent  <- file.path(raiz, "data/maxi_2026-12-16")
res  <- file.path(raiz, "results/05_ruido/Gazestani_NPH")
sal  <- file.path(res, "comparacion_scallop"); dir.create(sal, showWarnings = FALSE)

# (1) Por núcleo
tipos <- sub("_ruido_propio.csv", "", list.files(file.path(ent, "scallop_propio")))
nuc <- bind_rows(lapply(tipos, function(t) {
  m <- read_csv(file.path(ent, "05_scallop_noise", paste0(t, "_cells.csv")), show_col_types = FALSE,
                col_select = c(cell_id, scallop_noise), col_types = cols(cell_id = "c"))
  p <- read_csv(file.path(ent, "scallop_propio", paste0(t, "_ruido_propio.csv")), show_col_types = FALSE,
                col_types = cols(cell_id = "c"))
  inner_join(m, p, by = "cell_id", suffix = c("_maxi", "_propio")) |> mutate(tipo = t)
}))
por_tipo <- nuc |> group_by(tipo) |>
  summarise(nucleos = n(), rho = cor(scallop_noise_maxi, scallop_noise_propio, method = "spearman"),
            media_maxi = mean(scallop_noise_maxi), media_propio = mean(scallop_noise_propio))
write_csv(por_tipo, file.path(sal, "correlacion_por_nucleo.csv"))
cat("Correlación por núcleo (Spearman):\n"); print(por_tipo)

# (2) Por subpoblación
A <- function(d) read_csv(file.path(res, d, "resumen_A_subpoblaciones.csv"), show_col_types = FALSE)
cmp <- inner_join(A("scallop"), A("scallop_propio"), by = c("tipo", "contraste", "subpoblacion"),
                  suffix = c("_maxi", "_propio"))
write_csv(cmp, file.path(sal, "contrastes_maxi_vs_propio.csv"))
r_ef <- cor(cmp$estimate_maxi, cmp$estimate_propio)
cat("\nCorrelación de efectos por subpoblación: r =", round(r_ef, 3), "\n")
cat("\nContrastes con FDR < 0,1 en Maxi, y con ruido propio:\n")
print(cmp |> filter(fdr_maxi < 0.1) |>
        select(tipo, contraste, subpoblacion, estimate_maxi, fdr_maxi, estimate_propio, fdr_propio) |>
        mutate(mismo_signo = sign(estimate_maxi) == sign(estimate_propio),
               across(where(is.numeric), \(x) signif(x, 3))), n = Inf)
cat("\nFDR < 0,1 con ruido propio:", sum(cmp$fdr_propio < 0.1), "\n")

# Figura
g1 <- ggplot(por_tipo, aes(reorder(tipo, rho), rho)) + geom_col(fill = "#5B21B6") +
  geom_text(aes(label = sprintf("%.2f", rho)), hjust = -0.1, size = 3) + coord_flip(ylim = c(0, 1.05)) +
  labs(x = NULL, y = "Spearman (por núcleo)", title = "Ruido por núcleo") + theme_bw(base_size = 9)
g2 <- ggplot(cmp, aes(estimate_maxi, estimate_propio)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = fdr_maxi < 0.1), size = 1.8) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#C026D3"), labels = c("n.s.", "FDR < 0,1 (Maxi)")) +
  labs(x = "Efecto con el ruido de referencia (logit)", y = "Efecto con el ruido propio (logit)",
       colour = NULL, title = sprintf("Efectos por subpoblación (r = %.2f)", r_ef)) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(sal, "fig_scallop_propio_vs_maxi.png"), g1 + g2 + plot_layout(widths = c(1, 1.6)),
       width = 18, height = 8, units = "cm", dpi = 300)
sessionInfo()
