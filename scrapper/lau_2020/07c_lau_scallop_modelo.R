# =============================================================================
# 07c_lau_scallop_modelo.R
# Alba Pintado
#
# Modelo del ruido Scallop por subpoblación en Lau 2020, el mismo que en
# Gazestani (regresión beta ordenada, Kubinec 2023, con glmmTMB):
#
#   ruido ~ condición x subpoblación + sexo + edad + PMI
#           + (1 | donante) + (1 | donante:subpoblación)
#   dispersión ~ condición
#
# Uno por tipo celular. Contrastes AD frente a control en cada subpoblación
# con emmeans (escala logit), FDR de Benjamini-Hochberg sobre todos, umbral 0,1.
# Sensibilidad: el mismo modelo con la profundidad (log lecturas) como covariable.
#
# Entrada : data/lau_scallop/salida/ruido_por_nucleo.csv (script 07b)
# Salida  : results/lau_2020/07_scallop/ (tablas y figuras)
#
# Referencias:
#   Ibañez-Solé O et al. 2022. Lack of evidence for increased transcriptional
#     noise in aged tissues. eLife 11:e80380. https://doi.org/10.7554/eLife.80380
#   Kubinec R. 2023. Ordered beta regression. Political Analysis 31(4).
#     https://doi.org/10.1017/pan.2022.20
#   Brooks ME et al. 2017. glmmTMB. The R Journal 9(2):378-400.
#     https://doi.org/10.32614/RJ-2017-066
#   emmeans: https://cran.r-project.org/package=emmeans
#   Benjamini Y, Hochberg Y. 1995. J R Stat Soc B 57:289-300.
#   OSCA: https://bioconductor.org/books/release/OSCA/
# =============================================================================

suppressPackageStartupMessages({
  library(glmmTMB)
  library(emmeans)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

raiz   <- path.expand("~/Documentos/proyectos/alzheimer_tn")
salida <- file.path(raiz, "results/lau_2020/07_scallop")
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
min_donantes <- 3    # por condición y subpoblación
min_nucleos  <- 10   # por donante y subpoblación
fdr_umbral   <- 0.1

d <- read_csv(file.path(raiz, "data/lau_scallop/salida/ruido_por_nucleo.csv"),
              show_col_types = FALSE)
niveles <- unique(d$condicion)
ref <- grep("ctrl|control|^nc", niveles, ignore.case = TRUE, value = TRUE)[1]
cat("Condiciones:", niveles, "| referencia:", ref, "\n")
d <- d |>
  mutate(condicion = relevel(factor(condicion), ref = ref),
         sexo = factor(sexo),
         edad_z = as.numeric(scale(edad)),
         pmi_z = as.numeric(scale(pmi)),
         prof_z = as.numeric(scale(log(lecturas))))

# -----------------------------------------------------------------------------
# (1) Subpoblaciones con datos suficientes
# -----------------------------------------------------------------------------
validas <- d |>
  count(tipo, subpoblacion, condicion, donante) |>
  filter(n >= min_nucleos) |>
  count(tipo, subpoblacion, condicion, name = "donantes") |>
  group_by(tipo, subpoblacion) |>
  filter(n() == nlevels(d$condicion), min(donantes) >= min_donantes) |>
  ungroup() |>
  distinct(tipo, subpoblacion)
cat("Subpoblaciones analizables:", nrow(validas), "\n")

# -----------------------------------------------------------------------------
# (2) Modelo por tipo celular
# -----------------------------------------------------------------------------
ajustar <- function(dt, con_profundidad) {
  f <- ruido_scallop ~ condicion * subpoblacion + sexo + edad_z + pmi_z +
    (1 | donante) + (1 | donante:subpoblacion)
  if (con_profundidad) f <- update(f, . ~ . + prof_z)
  ok <- function(m) !is.null(m) && m$fit$convergence == 0 && isTRUE(m$sdr$pdHess)
  m <- tryCatch(glmmTMB(f, dispformula = ~ condicion, family = ordbeta(), data = dt),
                error = function(e) NULL)
  if (!ok(m)) {
    # Segundo intento con dispersión común (modelo más sencillo); se anota.
    m <- tryCatch(glmmTMB(f, dispformula = ~ 1, family = ordbeta(), data = dt),
                  error = function(e) NULL)
    if (!ok(m)) return(NULL)
    cat("   (convergió con dispersión común)\n")
  }
  emmeans(m, ~ condicion | subpoblacion) |>
    contrast("trt.vs.ctrl") |>
    summary(infer = TRUE) |>
    as.data.frame()
}

resultados <- list()
for (t in unique(validas$tipo)) {
  dt <- d |> semi_join(filter(validas, tipo == t), by = c("tipo", "subpoblacion")) |>
    mutate(subpoblacion = factor(subpoblacion))
  for (prof in c(FALSE, TRUE)) {
    r <- ajustar(dt, prof)
    if (is.null(r)) {
      cat("  ", t, if (prof) "(con profundidad)" else "", ": el modelo no converge, se excluye\n")
      next
    }
    resultados[[length(resultados) + 1]] <- r |>
      mutate(tipo = t, modelo = if (prof) "con_profundidad" else "principal")
  }
  cat(t, "hecho\n")
}

res <- bind_rows(resultados) |>
  rename(estimacion = estimate, ee = SE, inf = asymp.LCL, sup = asymp.UCL, p = p.value) |>
  group_by(modelo) |>
  mutate(fdr = p.adjust(p, "BH")) |>
  ungroup() |>
  select(modelo, tipo, subpoblacion, contrast, estimacion, ee, inf, sup, p, fdr) |>
  arrange(modelo, fdr)

# Un modelo puede converger y aun así dar contrastes no estimables (error
# estándar NA o estimación desorbitada por separación). Se apartan, se
# guardan aparte y no entran en el FDR ni en la figura.
no_estimables <- res |> filter(is.na(ee) | abs(estimacion) > 10)
if (nrow(no_estimables) > 0) {
  cat("\nContrastes no estimables (excluidos):\n")
  print(count(no_estimables, modelo, tipo), n = Inf)
  write_csv(no_estimables, file.path(salida, "contrastes_no_estimables.csv"))
}
res <- res |> filter(!is.na(ee), abs(estimacion) <= 10) |>
  group_by(modelo) |> mutate(fdr = p.adjust(p, "BH")) |> ungroup()
write_csv(res, file.path(salida, "contrastes_scallop_lau.csv"))

principal <- filter(res, modelo == "principal")
cat("\nContrastes con FDR <", fdr_umbral, ":\n")
print(filter(principal, fdr < fdr_umbral), n = Inf)

comp <- inner_join(principal,
                   filter(res, modelo == "con_profundidad"),
                   by = c("tipo", "subpoblacion", "contrast"))
cat("\nCorrelación de estimaciones con y sin profundidad: r =",
    round(cor(comp$estimacion.x, comp$estimacion.y), 3), "\n")

# -----------------------------------------------------------------------------
# (3) Figuras
# -----------------------------------------------------------------------------
# Figura 1: efecto AD frente a control por subpoblación (IC 95 %)
fig1 <- principal |>
  mutate(signif = ifelse(fdr < fdr_umbral, paste0("FDR < ", fdr_umbral), "n.s."),
         subpoblacion = reorder(subpoblacion, estimacion)) |>
  ggplot(aes(estimacion, subpoblacion, colour = signif)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = inf, xmax = sup), size = 0.3) +
  facet_grid(tipo ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("n.s." = "grey60", setNames("#C026D3", paste0("FDR < ", fdr_umbral)))) +
  labs(x = "Efecto AD frente a control en el ruido Scallop (logit, IC 95 %)",
       y = NULL, colour = NULL,
       caption = "Beta ordenada con glmmTMB; donante y donante:subpoblación aleatorios; ajustado por sexo, edad e IPM") +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0))
ggsave(file.path(salida, "fig_scallop_lau_subpoblaciones.png"), fig1,
       width = 18, height = max(10, 0.4 * nrow(principal)), units = "cm", dpi = 300)

# Figura 2: UMAP por tipo, subpoblación y ruido medio por hexágono
for (t in unique(d$tipo)) {
  dt <- filter(d, tipo == t)
  g1 <- ggplot(dt, aes(umap1, umap2, colour = subpoblacion)) +
    geom_point(size = 0.2) + guides(colour = guide_legend(override.aes = list(size = 3))) +
    theme_void(base_size = 8) + labs(title = paste(t, "· subpoblaciones"), colour = NULL)
  g2 <- ggplot(dt, aes(umap1, umap2, z = ruido_scallop)) +
    stat_summary_hex(fun = mean, bins = 50) +
    scale_fill_viridis_c(option = "magma", name = "Ruido\nScallop") +
    theme_void(base_size = 8) + labs(title = paste(t, "· ruido medio"))
  ggsave(file.path(salida, paste0("umap_scallop_lau_", t, ".png")),
         patchwork::wrap_plots(g1, g2), width = 22, height = 9, units = "cm", dpi = 300)
}

sessionInfo()
