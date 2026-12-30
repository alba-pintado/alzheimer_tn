# =============================================================================
# 09_gazestani_permutacion_scallop.R
# Alba Pintado
#
# ¿Cuántas subpoblaciones con FDR < 0,1 saldrían por azar? Test de permutación
# por donante sobre el ruido Scallop de Gazestani (tablas de Maxi).
#
# Para que sea rápido se trabaja a nivel de donante (la unidad de réplica):
#   - ruido medio por donante y subpoblación (mismas reglas de elegibilidad
#     que 04: >= 100 núcleos y >= 3 donantes por condición);
#   - por subpoblación, lm(ruido medio ~ condición + sexo + edad);
#   - contrastes Aβ+ y Aβ+Tau+ frente a control, FDR (BH) dentro de cada tipo
#     y contraste, como en 04;
#   - estadístico = número de contrastes con FDR < 0,1.
# Se barajan las condiciones entre donantes (cada donante conserva sexo, edad
# y todos sus núcleos) 1.000 veces y se compara.
# p = (1 + nº de permutaciones con al menos tantos contrastes) / (1 + 1.000).
#
# Es una aproximación por donante al modelo beta ordenado por núcleo de 04;
# lo que se valora es si el número observado es raro bajo el azar.
#
# Entrada : data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv, objects/noise_input/obs.csv
# Salida  : results/05_ruido/Gazestani_NPH/permutacion_scallop/
#
# Referencias: Phipson B, Smyth GK 2010, https://doi.org/10.2202/1544-6115.1585;
#   Benjamini Y, Hochberg Y 1995, J R Stat Soc B 57:289-300.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(ggplot2) })
set.seed(1234)
raiz <- path.expand("~/Documentos/proyectos/alzheimer_tn")
ent  <- file.path(raiz, "data/maxi_2026-12-16")
sal  <- file.path(raiz, "results/05_ruido/Gazestani_NPH/permutacion_scallop")
dir.create(sal, recursive = TRUE, showWarnings = FALSE)
B <- 1000; cond <- c("Ctrl", "Abeta", "AbetaTau")

obs <- read_csv(file.path(ent, "objects/noise_input/obs.csv"), show_col_types = FALSE,
                col_select = c(cell_id, donor, condition, subcluster, sex, age),
                col_types = cols(.default = "c", age = "d"))
tipos <- sub("_cells.csv", "", list.files(file.path(ent, "05_scallop_noise"), pattern = "_cells.csv$"))
d <- bind_rows(lapply(tipos, function(t)
  read_csv(file.path(ent, "05_scallop_noise", paste0(t, "_cells.csv")), show_col_types = FALSE,
           col_select = c(cell_id, scallop_noise), col_types = cols(cell_id = "c")) |>
    mutate(tipo = t))) |>
  inner_join(obs, by = "cell_id") |>
  filter(condition %in% cond, !is.na(subcluster), !is.na(sex), !is.na(age))

eleg <- d |> group_by(tipo, subcluster) |>
  filter(n() >= 100) |>
  summarise(ok = all(table(factor(condition[!duplicated(donor)], levels = cond)) >= 3), .groups = "drop") |>
  filter(ok)
m <- d |> semi_join(eleg, by = c("tipo", "subcluster")) |>
  group_by(tipo, subcluster, donor) |> summarise(ruido = mean(scallop_noise), .groups = "drop")
donantes <- d |> distinct(donor, condition, sex, age) |> mutate(age_z = as.numeric(scale(age)))
cat("Subpoblaciones:", nrow(eleg), "| donantes:", nrow(donantes), "\n")

contar <- function(etiquetas) {
  dd <- m |> left_join(mutate(donantes, condition = factor(etiquetas, levels = cond)), by = "donor")
  r <- dd |> group_by(tipo, subcluster) |> group_modify(function(x, k) {
    cf <- summary(lm(ruido ~ condition + sex + age_z, data = x))$coefficients
    data.frame(contraste = c("Abeta", "AbetaTau"),
               p = sapply(c("conditionAbeta", "conditionAbetaTau"),
                          function(n) if (n %in% rownames(cf)) cf[n, 4] else NA_real_))
  }) |> ungroup() |> group_by(tipo, contraste) |> mutate(fdr = p.adjust(p, "BH")) |> ungroup()
  r
}
obs_r <- contar(donantes$condition)
n_obs <- sum(obs_r$fdr < 0.1, na.rm = TRUE)
write_csv(obs_r, file.path(sal, "contrastes_por_donante.csv"))
cat("Contrastes con FDR < 0,1 (por donante):", n_obs, "\n")

nulo <- vapply(seq_len(B), function(b) {
  if (b %% 100 == 0) cat("  permutación", b, "\n")
  sum(contar(sample(donantes$condition))$fdr < 0.1, na.rm = TRUE)
}, numeric(1))
p_perm <- (1 + sum(nulo >= n_obs)) / (1 + B)
write_csv(data.frame(permutacion = seq_len(B), n_fdr = nulo), file.path(sal, "nulo.csv"))
write_csv(data.frame(observado = n_obs, media_nulo = mean(nulo), p95_nulo = quantile(nulo, 0.95),
                     p_permutacion = p_perm), file.path(sal, "resumen.csv"))
cat("Observado:", n_obs, "| media bajo el azar:", round(mean(nulo), 2),
    "| percentil 95:", quantile(nulo, 0.95), "| p =", signif(p_perm, 3), "\n")

g <- ggplot(data.frame(n = nulo), aes(n)) + geom_bar(fill = "#C4B5FD") +
  geom_vline(xintercept = n_obs, colour = "#C026D3", linewidth = 1) +
  annotate("text", x = n_obs, y = Inf, vjust = 1.5, hjust = -0.1, colour = "#C026D3", size = 3,
           label = sprintf("observado = %d\np = %.3f", n_obs, p_perm)) +
  labs(x = "Contrastes con FDR < 0,1 al barajar las condiciones entre donantes",
       y = "Permutaciones", caption = sprintf("%d permutaciones; ruido medio por donante y subpoblación", B)) +
  theme_bw(base_size = 9)
ggsave(file.path(sal, "fig_permutacion_scallop.png"), g, width = 14, height = 8, units = "cm", dpi = 300)
sessionInfo()
