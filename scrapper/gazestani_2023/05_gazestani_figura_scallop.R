# =============================================================================
# 05_gazestani_figura_scallop.R
# Gazestani et al. (2023), NPH: figura de las subpoblaciones con cambio de ruido
# =============================================================================
#
# Qué hace
#   Dibuja un forest plot con las subpoblaciones en las que el ruido scallop
#   cambia frente a los controles (FDR < 0,1 en algún contraste, con o sin la
#   profundidad), a partir de las tablas del script 04:
#     - efecto del modelo de Maxi (A) con su intervalo del 95 % (Wald);
#     - en gris, el mismo efecto con la profundidad como covariable (B).
#   Paneles: Aβ+ frente a control y Aβ+Tau+ frente a control. Se muestran los
#   dos contrastes de cada subpoblación seleccionada, aunque solo uno sea
#   significativo, para ver si el cambio aparece en los dos estadios.
#
# Entrada
#   results/05_ruido/Gazestani_NPH/scallop/resumen_A_subpoblaciones.csv
#   results/05_ruido/Gazestani_NPH/scallop/resumen_B_subpoblaciones.csv
# Salida
#   results/05_ruido/Gazestani_NPH/scallop/fig_subpoblaciones_scallop.png
#   results/05_ruido/Gazestani_NPH/scallop/tabla_subpoblaciones_scallop.csv
#
# Uso
#   Rscript scrapper/gazestani_2023/05_gazestani_figura_scallop.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
carpeta  <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/scallop")
umbral   <- 0.1

leer <- function(m) read_csv(file.path(carpeta, paste0("resumen_", m, "_subpoblaciones.csv")),
                             show_col_types = FALSE) |> mutate(modelo = m)
d <- bind_rows(leer("A"), leer("B"))

# (1) Subpoblaciones con FDR < 0,1 en algún contraste y modelo
sel <- d |> filter(fdr < umbral) |> distinct(tipo, subpoblacion)
cat("Subpoblaciones seleccionadas:", nrow(sel), "\n")
f <- d |> semi_join(sel, by = c("tipo", "subpoblacion")) |>
  mutate(ic_inf = estimate - 1.96 * se, ic_sup = estimate + 1.96 * se,
         contraste = factor(contraste, levels = c("Abeta_vs_Ctrl", "AbetaTau_vs_Ctrl"),
                            labels = c("Aβ+ frente a control", "Aβ+Tau+ frente a control")),
         modelo = factor(modelo, levels = c("A", "B"),
                         labels = c("Modelo del pipeline de referencia", "Con la profundidad como covariable")),
         sig = ifelse(fdr < umbral, "FDR < 0,1", "FDR ≥ 0,1"))

# Orden: por tipo celular y, dentro de cada tipo, por el efecto con Aβ+
orden <- f |> filter(modelo == "Modelo del pipeline de referencia",
                     contraste == "Aβ+ frente a control") |>
  arrange(tipo, estimate) |> mutate(etq = paste0(tipo, " · ", subpoblacion)) |> pull(etq)
f <- f |> mutate(etq = factor(paste0(tipo, " · ", subpoblacion), levels = rev(orden)))
write_csv(f |> select(tipo, subpoblacion, contraste, modelo, nucleos, donantes_caso, donantes_ctrl,
                      estimate, se, ic_inf, ic_sup, p, fdr),
          file.path(carpeta, "tabla_subpoblaciones_scallop.csv"))

# (2) Figura
# Methods:
# 1. Ruido scallop por núcleo de Gazestani (tablas del pipeline de referencia, 51 donantes).
# 2. Modelo beta ordenado por tipo celular: ruido ~ condición × subpoblación + sexo + edad + (1|donante) + (1|donante:subpoblación).
# 3. Contraste de cada condición frente a control dentro de cada subpoblación (Wald), BH por contraste.
# 4. Se muestran las subpoblaciones con FDR < 0,1 en algún contraste, con IC 95 %; en gris, el mismo modelo con log10 UMIs del núcleo como covariable.
p <- ggplot(f, aes(estimate, etq)) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed") +
  geom_linerange(aes(xmin = ic_inf, xmax = ic_sup, colour = modelo),
                 position = position_dodge(width = 0.6), linewidth = 0.7) +
  geom_point(aes(colour = modelo, shape = sig), position = position_dodge(width = 0.6),
             size = 2.6, fill = "white", stroke = 0.9) +
  scale_colour_manual(values = c("Modelo del pipeline de referencia" = "#1B2A3A",
                                 "Con la profundidad como covariable" = "#A0A8B0"), name = NULL) +
  scale_shape_manual(values = c("FDR < 0,1" = 16, "FDR ≥ 0,1" = 21), name = NULL) +
  facet_wrap(~ contraste, nrow = 1) +
  labs(x = "Efecto sobre el ruido (escala logit; positivo = más ruido que en controles)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"))
ggsave(file.path(carpeta, "fig_subpoblaciones_scallop.png"), p,
       width = 10, height = 0.38 * length(orden) + 2, dpi = 300, bg = "white")
cat("Figura guardada en", file.path(carpeta, "fig_subpoblaciones_scallop.png"), "\n")
