# =============================================================================
# 05_gazestani_scallop_descriptivo.R
# Gazestani et al. (2023), NPH: descripción del ruido Scallop por subpoblación
# =============================================================================
#
# Qué hace
#   Completa el modelo del script 04 con lo que se pidió en la tutoría del
#   18-12-2026. Todo se resume por donante (la unidad de réplica):
#     (1) Núcleos "transcripcionalmente ruidosos": ruido por encima del
#         percentil 90 de los núcleos control del mismo tipo celular. Para cada
#         subpoblación, proporción de núcleos ruidosos por donante y modelo
#         cuasibinomial ~ condición + sexo + edad.
#     (2) Variabilidad del ruido (exploratorio): desviación típica del ruido
#         entre los núcleos de cada donante y subpoblación; modelo lineal de
#         log(DT) ~ condición + sexo + edad. Complementa la fórmula de
#         dispersión del modelo beta ordenado (dispersión ~ condición).
#     (3) Composición (vulnerabilidad): proporción de núcleos de cada
#         subpoblación dentro de su tipo celular por donante, y proporción de
#         neuronas sobre el total de núcleos; modelo cuasibinomial
#         ~ condición + sexo + edad. Control, Aβ+ y Aβ+Tau+ son grupos de
#         donantes excluyentes.
#     (4) UMAP: solo si existen las coordenadas (ver Entrada).
#   En todos los contrastes, frente a control y BH dentro de cada tipo y
#   contraste, como en el script 04.
#
# Entrada (data/ no se sube a GitHub)
#   data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv
#   data/maxi_2026-12-16/objects/noise_input/obs.csv
#   results/05_ruido/Gazestani_NPH/scallop/resumen_A_subpoblaciones.csv (script 04)
#   Opcional: data/maxi_2026-12-16/umap/<tipo>_umap.csv  (cell_id, UMAP1, UMAP2)
#
# Salida: results/05_ruido/Gazestani_NPH/scallop/descriptivo/
#   por_donante_subpoblacion.csv   n, media, DT, proporción de ruidosos, composición
#   umbral_ruidosos.csv            percentil 90 de los controles por tipo
#   ruidosos_modelo.csv            (1) por subpoblación y contraste
#   dispersion_modelo.csv          (2)
#   composicion_modelo.csv         (3) subpoblaciones y neuronas totales
#   fig_*.png                      figuras (ver la sección FIGURAS)
#
# Uso
#   Rscript 05_gazestani_scallop_descriptivo.R      # tras el script 04
# Paquetes: dplyr, readr, tidyr, ggplot2 (hexbin para el UMAP).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})
set.seed(1234)

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
entrada  <- file.path(proyecto, "data/maxi_2026-12-16")
outbase  <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/scallop")
outdir   <- file.path(outbase, "descriptivo")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")

condiciones  <- c("Ctrl", "Abeta", "AbetaTau")
ref          <- condiciones[1]
cuantil      <- 0.90     # umbral de núcleo ruidoso: percentil de los controles
min_nucleos  <- 10       # núcleos por donante y subpoblación para entrar en (1) y (2)
min_donantes <- 3        # donantes por condición
neuronas     <- c("ExN", "InN")

tipos <- sub("_cells.csv$", "", list.files(file.path(entrada, "05_scallop_noise"), "_cells.csv$"))
msg("Tipos:", paste(tipos, collapse = ", "))


# (1) DATOS: núcleos con ruido y covariables

obs <- read_csv(file.path(entrada, "objects/noise_input/obs.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_guess(), cell_id = col_character(),
                                 donor = col_character(), subcluster = col_character(),
                                 sex = col_character())) |>
  select(cell_id, donor, condition, celltype, subcluster, sex, age) |>
  filter(condition %in% condiciones)

donantes <- obs |> distinct(donor, condition, sex, age)
stopifnot(!anyDuplicated(donantes$donor))
donantes <- donantes |> mutate(condition_f = factor(condition, levels = condiciones),
                               age_z = (age - mean(age)) / sd(age))
print(count(donantes, condition))

# Núcleos totales por donante (todos los tipos): denominador de la proporción de neuronas
total_donante <- obs |> count(donor, celltype, name = "n_tipo") |>
  group_by(donor) |> mutate(n_total = sum(n_tipo)) |> ungroup()

leer_tipo <- function(tp) {
  read_csv(file.path(entrada, "05_scallop_noise", paste0(tp, "_cells.csv")), show_col_types = FALSE,
           col_select = c(cell_id, scallop_noise), col_types = cols(cell_id = "c", scallop_noise = "d")) |>
    inner_join(obs, by = "cell_id")
}


# (2) RESUMEN POR DONANTE Y SUBPOBLACIÓN

umbrales <- list(); resumen <- list(); nucleos_fig <- list()
for (tp in tipos) {
  d <- leer_tipo(tp)
  u <- quantile(d$scallop_noise[d$condition == ref], cuantil, names = FALSE)
  umbrales[[tp]] <- data.frame(tipo = tp, cuantil = cuantil, umbral = u,
                               nucleos = nrow(d), ruidosos = mean(d$scallop_noise > u))
  resumen[[tp]] <- d |> group_by(donor, subcluster) |>
    summarise(nucleos = n(), media = mean(scallop_noise), dt = sd(scallop_noise),
              ruidosos = sum(scallop_noise > u), .groups = "drop") |>
    group_by(donor) |> mutate(nucleos_tipo_donante = sum(nucleos)) |> ungroup() |>
    mutate(tipo = tp, .before = 1)
  nucleos_fig[[tp]] <- d |> select(cell_id, tipo = celltype, subcluster, donor, condition, scallop_noise)
  msg(tp, ":", nrow(d), "núcleos; umbral P90 de controles =", round(u, 3),
      "; ruidosos =", round(100 * mean(d$scallop_noise > u), 1), "%")
}
umbrales <- bind_rows(umbrales)
pds <- bind_rows(resumen) |> left_join(donantes, by = "donor")
write_csv(umbrales, file.path(outdir, "umbral_ruidosos.csv"))
write_csv(select(pds, -condition_f, -age_z), file.path(outdir, "por_donante_subpoblacion.csv"))


# (3) MODELOS POR SUBPOBLACIÓN (donante = unidad de réplica)

contrastar <- function(fit) {
  # Sin convergencia (p. ej., ningún núcleo ruidoso en un grupo: separación) no se informa
  if (inherits(fit, "glm") && !fit$converged) stop("sin convergencia")
  cc <- summary(fit)$coefficients
  f <- grep("^condition_f", rownames(cc), value = TRUE)
  data.frame(contraste = paste0(sub("condition_f", "", f), "_vs_", ref),
             estimate = cc[f, 1], se = cc[f, 2], p = cc[f, 4], row.names = NULL)
}
elegible <- function(x) {
  n <- table(factor(x$condition, levels = condiciones))
  all(n >= min_donantes)
}
por_sub <- function(datos, ajuste) {
  out <- datos |> group_by(tipo, subcluster) |> group_split() |>
    lapply(function(x) {
      if (!elegible(x)) return(NULL)
      r <- tryCatch(ajuste(x), error = function(e) NULL)
      if (is.null(r)) return(NULL)
      mutate(r, tipo = x$tipo[1], subpoblacion = x$subcluster[1], donantes = nrow(x), .before = 1)
    }) |> bind_rows()
  out |> group_by(tipo, contraste) |> mutate(fdr = p.adjust(p, "BH")) |> ungroup()
}

# (3a) Proporción de núcleos ruidosos
d1 <- filter(pds, nucleos >= min_nucleos)
mod_ruidosos <- por_sub(d1, function(x)
  contrastar(glm(cbind(ruidosos, nucleos - ruidosos) ~ condition_f + sex + age_z,
                 family = quasibinomial, data = x)))
write_csv(mod_ruidosos, file.path(outdir, "ruidosos_modelo.csv"))

# (3b) Variabilidad del ruido: log de la DT entre núcleos
mod_disp <- por_sub(filter(d1, dt > 0), function(x)
  contrastar(lm(log(dt) ~ condition_f + sex + age_z, data = x)))
write_csv(mod_disp, file.path(outdir, "dispersion_modelo.csv"))

# (3c) Composición: núcleos de la subpoblación sobre los del tipo, por donante
#      (se completan con 0 las subpoblaciones ausentes en un donante)
comp <- pds |> select(tipo, donor, subcluster, nucleos) |>
  complete(nesting(tipo, subcluster), donor, fill = list(nucleos = 0)) |>
  left_join(total_donante |> select(donor, tipo = celltype, n_tipo), by = c("donor", "tipo")) |>
  filter(!is.na(n_tipo)) |> left_join(donantes, by = "donor")
mod_comp <- por_sub(comp, function(x)
  contrastar(glm(cbind(nucleos, n_tipo - nucleos) ~ condition_f + sex + age_z,
                 family = quasibinomial, data = x)))
neu <- total_donante |> group_by(donor) |>
  summarise(neuronas = sum(n_tipo[celltype %in% neuronas]), n_total = first(n_total)) |>
  left_join(donantes, by = "donor")
mod_neu <- contrastar(glm(cbind(neuronas, n_total - neuronas) ~ condition_f + sex + age_z,
                          family = quasibinomial, data = neu)) |>
  mutate(tipo = "Neuronas", subpoblacion = "todas", donantes = nrow(neu), fdr = NA_real_, .before = 1)
write_csv(bind_rows(mod_comp, mod_neu), file.path(outdir, "composicion_modelo.csv"))
write_csv(select(neu, donor, condition, neuronas, n_total), file.path(outdir, "neuronas_por_donante.csv"))

# Núcleos para los violines: solo las subpoblaciones con FDR < 0,1 en el script 04
sc4 <- read_csv(file.path(outbase, "resumen_A_subpoblaciones.csv"), show_col_types = FALSE)
sig4 <- sc4 |> filter(fdr < 0.1) |> distinct(tipo, subpoblacion)
nuc <- bind_rows(nucleos_fig) |> semi_join(sig4, by = c("tipo", "subcluster" = "subpoblacion"))
write_csv(nuc, file.path(outdir, "nucleos_subpoblaciones_fdr.csv"))

cat("\nUmbral de núcleo ruidoso por tipo:\n"); print(umbrales)
for (nm in c("mod_ruidosos", "mod_disp", "mod_comp")) {
  cat("\n", nm, ": contrastes con FDR < 0,1\n")
  print(get(nm) |> filter(fdr < 0.1) |> mutate(across(where(is.numeric), \(x) signif(x, 3))), n = 50)
}
cat("\nProporción de neuronas sobre el total de núcleos:\n"); print(mod_neu)


# ==== FIGURAS ====
#     Solo leen las tablas que ha escrito este script (y el resumen del 04).
#     Para rehacerlas: Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R
source(file.path(proyecto, "scrapper/figuras/tema_tfm.R"))
suppressPackageStartupMessages({ library(readr); library(tidyr) })
lee <- function(...) read_csv(file.path(...), show_col_types = FALSE)
min_nucleos <- 10   # igual que en el análisis (solo_figuras.R no lo hereda)
etiqueta_cond <- function(x) factor(nombre_cond[x], levels = c("Control", "Aβ+", "Aβ+Tau+"))
con_nombres <- function(d) d |> mutate(tipo_es = factor(nombres_tipo[tipo], levels = nombres_tipo),
                                       comp = factor(sub(" frente a control", "", nombre_contraste(contraste)),
                                                     levels = c("Aβ+", "Aβ+Tau+")))
sc4 <- lee(outbase, "resumen_A_subpoblaciones.csv") |> con_nombres()

# Methods: fig_heatmap_subpoblaciones.png
# 1. Ruido Scallop por núcleo; modelo beta ordenado del script 04 (pipeline de referencia),
#    ruido ~ condición × subpoblación + sexo + edad + (1|donante) + (1|donante:subpoblación).
# 2. Color: efecto de cada condición frente a control en cada subpoblación (logit).
# 3. Asterisco: FDR < 0,1 (BH dentro de cada tipo y contraste). Todas las subpoblaciones modeladas.
lim <- max(abs(sc4$estimate))
g <- ggplot(sc4, aes(comp, subpoblacion, fill = estimate)) +
  geom_tile(colour = "white") +
  geom_text(data = filter(sc4, fdr < 0.1), label = "*", size = 6, vjust = 0.75) +
  facet_grid(tipo_es ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim),
                       name = "Efecto (logit)") +
  labs(x = NULL, y = NULL, caption = "Rojo: más ruido que en controles. *: FDR < 0,1.") +
  tema_tfm + theme(legend.position = "right", legend.title = element_text(size = 9),
                   strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
                   panel.grid = element_blank(), axis.text.y = element_text(size = 7))
guardar_fig(g, outdir, "fig_heatmap_subpoblaciones.png", 8, 0.13 * n_distinct(paste(sc4$tipo, sc4$subpoblacion)) + 1.8)

# Methods: fig_violin_subpoblaciones.png
# 1. Subpoblaciones con FDR < 0,1 en el modelo beta ordenado (script 04).
# 2. Violín y caja: ruido Scallop de cada núcleo por condición.
# 3. Puntos: media de cada donante con al menos 10 núcleos en la subpoblación.
nuc <- lee(outdir, "nucleos_subpoblaciones_fdr.csv") |>
  mutate(cond = etiqueta_cond(condition), etq = paste0(nombres_tipo[tipo], "\n", subcluster))
pd <- lee(outdir, "por_donante_subpoblacion.csv") |> filter(nucleos >= min_nucleos) |>
  mutate(etq = paste0(nombres_tipo[tipo], "\n", subcluster), cond = etiqueta_cond(condition)) |>
  semi_join(distinct(nuc, etq), by = "etq")
if (nrow(nuc)) {
g <- ggplot(nuc, aes(cond, scallop_noise, fill = cond)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.45) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white", colour = "grey30") +
  geom_point(data = pd, aes(y = media), position = position_jitter(width = 0.12, seed = 1),
             size = 1.2, colour = "grey15") +
  facet_wrap(~ etq, scales = "free_y") +
  scale_fill_manual(values = col_cond) +
  labs(x = NULL, y = "Ruido Scallop del núcleo",
       caption = "Violín y caja: núcleos. Puntos: media de cada donante (≥ 10 núcleos).") +
  tema_tfm + theme(legend.position = "none")
guardar_fig(g, outdir, "fig_violin_subpoblaciones.png", 10, 3.2 * ceiling(n_distinct(nuc$etq) / 3) + 0.8)
}

# Methods: fig_ruidosos_dispersion_composicion.png
# 1. Núcleo ruidoso: ruido por encima del percentil 90 de los núcleos control de su tipo.
# 2. Proporción de núcleos ruidosos y composición (núcleos de la subpoblación entre los de su tipo):
#    modelo cuasibinomial por donante ~ condición + sexo + edad.
# 3. Variabilidad: log de la desviación típica del ruido entre los núcleos de cada donante; modelo lineal.
# 4. Estadístico z (efecto / error estándar) de cada subpoblación frente a control; *: FDR < 0,1 (BH por tipo y contraste).
tres <- bind_rows(lee(outdir, "ruidosos_modelo.csv") |> mutate(medida = "Núcleos ruidosos"),
                  lee(outdir, "dispersion_modelo.csv") |> mutate(medida = "Variabilidad (DT)"),
                  lee(outdir, "composicion_modelo.csv") |> filter(tipo != "Neuronas") |>
                    mutate(medida = "Composición")) |>
  con_nombres() |>
  mutate(medida = factor(medida, c("Núcleos ruidosos", "Variabilidad (DT)", "Composición")),
         z = estimate / se)
g <- ggplot(tres, aes(comp, subpoblacion, fill = z)) +
  geom_tile(colour = "white") +
  geom_text(data = filter(tres, fdr < 0.1), label = "*", size = 5, vjust = 0.75) +
  facet_grid(tipo_es ~ medida, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-4, 4),
                       oob = scales::squish, name = "z") +
  labs(x = NULL, y = NULL,
       caption = "Frente a control, por donante. Rojo: más en la condición. *: FDR < 0,1. Exploratorio.") +
  tema_tfm + theme(legend.position = "right", legend.title = element_text(size = 9),
                   strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
                   panel.grid = element_blank(), axis.text.y = element_text(size = 7))
guardar_fig(g, outdir, "fig_ruidosos_dispersion_composicion.png", 10,
            0.13 * n_distinct(paste(tres$tipo, tres$subpoblacion)) + 1.8)

# Methods: fig_neuronas.png
# 1. Proporción de neuronas (excitadoras e inhibidoras) sobre todos los núcleos de cada donante.
# 2. Cada punto es un donante; control, Aβ+ y Aβ+Tau+ son grupos de donantes distintos.
# 3. Modelo cuasibinomial ~ condición + sexo + edad; p de cada condición frente a control en el pie.
neu <- lee(outdir, "neuronas_por_donante.csv") |> mutate(cond = etiqueta_cond(condition))
mn <- lee(outdir, "composicion_modelo.csv") |> filter(tipo == "Neuronas")
g <- ggplot(neu, aes(cond, neuronas / n_total, colour = cond)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_point(position = position_jitter(width = 0.12, seed = 1), size = 1.8) +
  scale_colour_manual(values = col_cond) + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Neuronas sobre el total de núcleos",
       caption = paste0("Cada punto es un donante. ",
                        paste(nombre_cond[sub("_vs_Ctrl", "", mn$contraste)], "frente a control: p =",
                              formatC(mn$p, digits = 2, format = "g"), collapse = "; "), ".")) +
  tema_tfm + theme(legend.position = "none")
guardar_fig(g, outdir, "fig_neuronas.png", 8, 4.5)

# Methods: fig_umap_<tipo>.png (solo si están las coordenadas en data/.../umap/)
# 1. Coordenadas UMAP de los núcleos del tipo (grafo del paso 05 del pipeline de referencia).
# 2. Izquierda: subpoblación. Derecha: ruido Scallop medio en cada hexágono.
dir_umap <- file.path(entrada, "umap")
if (dir.exists(dir_umap) && requireNamespace("hexbin", quietly = TRUE)) {
  # Methods: fig_umap_general.png
  # 1. UMAP del objeto original de Gazestani para los núcleos con ruido Scallop.
  # 2. Izquierda: tipo celular. Centro: condición. Derecha: ruido Scallop medio en cada hexágono.
  fg <- file.path(dir_umap, "todos_umap.csv")
  if (file.exists(fg)) {
    ruido_todos <- bind_rows(lapply(list.files(file.path(entrada, "05_scallop_noise"), "_cells.csv$", full.names = TRUE),
      function(x) lee(x) |> mutate(tipo = sub("_cells.csv$", "", basename(x)))))
    u <- lee(fg) |> inner_join(ruido_todos, by = "cell_id") |>
      mutate(tipo_es = factor(nombres_tipo[tipo], levels = nombres_tipo), cond = etiqueta_cond(condition))
    u <- u[sample(nrow(u)), ]
    pa <- ggplot(u, aes(UMAP1, UMAP2, colour = tipo_es)) + geom_point(size = 0.02, alpha = 0.3) +
      scale_colour_manual(values = col_tipo) + labs(title = "Tipo celular") +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 1)) +
      tema_tfm + theme(legend.position = "right")
    pb <- ggplot(u, aes(UMAP1, UMAP2, colour = cond)) + geom_point(size = 0.02, alpha = 0.3) +
      scale_colour_manual(values = col_cond) + labs(title = "Condición") +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 1)) +
      tema_tfm + theme(legend.position = "right")
    pc <- ggplot(u, aes(UMAP1, UMAP2, z = scallop_noise)) + stat_summary_hex(bins = 100, fun = mean) +
      scale_fill_viridis_c(name = "Ruido") + labs(title = "Ruido Scallop medio") +
      tema_tfm + theme(legend.position = "right", legend.title = element_text())
    g <- patchwork::wrap_plots(pa, pb, pc, nrow = 1) +
      patchwork::plot_annotation(caption = paste0("Gazestani et al. (2023), ", formatC(nrow(u), big.mark = ".", decimal.mark = ",", format = "d"), " núcleos."))
    guardar_fig(g, outdir, "fig_umap_general.png", 16, 5)
  }
  for (f in list.files(dir_umap, "_umap.csv$", full.names = TRUE)) {
    if (basename(f) == "todos_umap.csv") next
    tp <- sub("_umap.csv$", "", basename(f))
    u <- lee(f) |> inner_join(lee(entrada, "05_scallop_noise", paste0(tp, "_cells.csv")), by = "cell_id")
    p1 <- ggplot(u, aes(UMAP1, UMAP2, colour = subcluster)) + geom_point(size = 0.05, alpha = 0.4) +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1),
                                  ncol = ifelse(n_distinct(u$subcluster) > 14, 2, 1))) +
      labs(title = "Subpoblación") + tema_tfm + theme(legend.position = "right", legend.text = element_text(size = 7))
    p2 <- ggplot(u, aes(UMAP1, UMAP2, z = scallop_noise)) + stat_summary_hex(bins = 80, fun = mean) +
      scale_fill_viridis_c(name = "Ruido") + labs(title = "Ruido Scallop medio") +
      tema_tfm + theme(legend.position = "right", legend.title = element_text())
    g <- patchwork::wrap_plots(p1, p2) + patchwork::plot_annotation(caption = nombres_tipo[tp])
    guardar_fig(g, outdir, paste0("fig_umap_", tp, ".png"), 12, 5)
  }
} else cat("Sin coordenadas UMAP en", dir_umap, ": se salta la figura UMAP.\n")
# ==== FIN FIGURAS ====

sessionInfo()
