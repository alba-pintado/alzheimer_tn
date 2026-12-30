# =============================================================================
# 04_gazestani_ruido_scallop.R
# Gazestani et al. (2023), NPH: ruido scallop por núcleo (tablas de Maxi)
# =============================================================================
#
# Qué hace
#   Reproduce en local el modelo del paso 06 del pipeline alba_tfm
#   (scripts/R/06_noise_models.R, versión del 16-12-2026) a partir de las tablas
#   que comparte Maxi (nph_model_input.tar.gz), y añade dos comprobaciones que
#   vienen de nuestro trabajo en Lau y Gazestani:
#     (A) Modelo de Maxi, sin cambios:
#           ruido ~ condición * subpoblación + sexo + edad
#                   + (1 | donante) + (1 | donante:subpoblación)
#           dispersión ~ condición; familia beta ordenada (glmmTMB).
#     (B) El mismo modelo + profundidad del núcleo (log10 UMIs, estandarizada).
#         En nuestras métricas la profundidad explicaba casi todo (rho = -0,95);
#         aquí se comprueba si también condiciona a scallop y si cambia algún
#         efecto.
#     (C) Resumen por donante: media del ruido por donante y tipo celular y
#         modelo lineal ~ condición + sexo + edad + profundidad media, como en
#         nuestros scripts 02 y 03 (el donante como unidad de réplica).
#
# Entrada (data/ no se sube a GitHub)
#   data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv
#       cell_id, scallop_noise, donor, condition, subcluster
#   data/maxi_2026-12-16/objects/noise_input/obs.csv
#       covariables por núcleo: donor, condition, celltype, subcluster, sex, age,
#       sum (UMIs), detected, mito_percent, decontX_contamination, ...
#
# Salida
#   results/05_ruido/Gazestani_NPH/scallop/<tipo>/
#       A_subpoblaciones.csv   contraste por subpoblación, modelo A (como Maxi)
#       A_tipo.csv             efecto del tipo celular (media de los contrastes)
#       B_subpoblaciones.csv   igual con la profundidad como covariable
#       B_tipo.csv
#       C_donante.csv          modelo por donante (unidad de réplica = donante)
#       profundidad.csv        correlación ruido - log10 UMIs
#       diagnostico.csv        convergencia de los modelos
#       fig_A_vs_B.png         efecto por subpoblación con y sin profundidad
#   results/05_ruido/Gazestani_NPH/scallop/fig_subpoblaciones_scallop.png
#   results/05_ruido/Gazestani_NPH/scallop/fig_resumen_tipos.png
#   results/05_ruido/Gazestani_NPH/scallop/resumen_*.csv (al terminar todos)
#
# Uso
#   Rscript 04_gazestani_ruido_scallop.R            # los 7 tipos, en orden
#   Rscript 04_gazestani_ruido_scallop.R MG         # un tipo
#   RUIDO_PROPIO=1 Rscript 04_gazestani_ruido_scallop.R   # con el ruido de 08a (scallop_propio/)
#   RUIDO_PROPIO=1 PERMUTAR=7 Rscript ...                 # una permutación (la usa 09b)
#   Los tipos grandes (ExN, Oligo) pueden tardar bastante: mejor uno por vez.
#
# Paquetes: glmmTMB (>= 1.1.7, familia ordbeta), dplyr, readr, tidyr, ggplot2.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(glmmTMB)
})
set.seed(1234)

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
entrada  <- file.path(proyecto, "data/maxi_2026-12-16")
# Con RUIDO_PROPIO=1 se usa el ruido recalculado por 08a (scallop_propio/) en
# lugar del de las tablas del pipeline de referencia, y los resultados van a scallop_propio/.
propio   <- Sys.getenv("RUIDO_PROPIO") == "1"
outbase  <- file.path(proyecto, "results/05_ruido/Gazestani_NPH",
                      if (propio) "scallop_propio" else "scallop")
# Con PERMUTAR=<semilla> se barajan las condiciones entre donantes (cada donante
# conserva sexo, edad y todos sus núcleos), solo se ajusta el modelo A y los
# resultados van a scallop_perm/<semilla>/. Lo usa 09b_permutacion_modelo.sh.
permutar <- Sys.getenv("PERMUTAR")
if (nzchar(permutar)) {
  outbase <- file.path(proyecto, if (propio) "results/05_ruido/Gazestani_NPH/scallop_perm" else "results/05_ruido/Gazestani_NPH/scallop_perm_referencia", permutar)
}
dir.create(outbase, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")

# Parámetros del paso 06 de Maxi (config/params.yml)
condiciones   <- c("Ctrl", "Abeta", "AbetaTau")    # la primera es la referencia
ref           <- condiciones[1]
covars        <- c("sex", "age")
min_nucleos   <- 100     # núcleos por subpoblación
min_donantes  <- 3       # donantes por condición en cada subpoblación
max_ceros     <- 0.9     # fuera si > 90 % de núcleos con ruido 0 en alguna condición
min_sd_donante <- 1e-4
contrastes <- setNames(lapply(condiciones[-1], function(k) c(k, ref)),
                       paste0(condiciones[-1], "_vs_", ref))

tipos <- commandArgs(trailingOnly = TRUE)
if (!length(tipos)) tipos <- c("Astro", "Endo", "InN", "MG", "OPC", "ExN", "Oligo")


# (1) COVARIABLES DE TODOS LOS NÚCLEOS (se leen una vez)

msg("Leyendo obs.csv")
obs <- read_csv(file.path(entrada, "objects/noise_input/obs.csv"), show_col_types = FALSE,
                col_types = cols(.default = col_guess(), cell_id = col_character(),
                                 donor = col_character(), subcluster = col_character(),
                                 sex = col_character())) |>
  select(cell_id, donor, condition, celltype, subcluster, sex, age, sum,
         decontX_contamination)
msg(nrow(obs), "núcleos,", n_distinct(obs$donor), "donantes")
print(obs |> distinct(donor, condition) |> count(condition))


# (2) FUNCIONES DEL MODELO (iguales a las de 06_noise_models.R)

contrast_L <- function(coef_names, s, ab, sub_ref) {
  L <- setNames(numeric(length(coef_names)), coef_names)
  for (j in 1:2) {
    k <- ab[j]; sgn <- if (j == 1) 1 else -1
    if (k == ref) next
    main <- paste0("condition_f", k)
    stopifnot(main %in% coef_names)
    L[main] <- L[main] + sgn
    if (s != sub_ref) {
      inter <- paste0("condition_f", k, ":subcluster_f", s)
      stopifnot(inter %in% coef_names)
      L[inter] <- L[inter] + sgn
    }
  }
  L
}
wald <- function(L, b, V) {
  est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
  c(estimate = est, se = se, z = est / se, p = 2 * pnorm(-abs(est / se)))
}

ajustar <- function(dm, subs, extra = character()) {
  fijos <- if (length(subs) > 1) "condition_f * subcluster_f" else "condition_f"
  aleat <- if (length(subs) > 1) c("(1 | donor)", "(1 | donor:subcluster_f)") else "(1 | donor)"
  formula_de <- function(aleat) as.formula(paste(
    "y ~", fijos, "+", paste(c("sex_f", "age_z", extra), collapse = " + "), "+",
    paste(aleat, collapse = " + ")))
  ctrl <- glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1500))
  fit <- glmmTMB(formula_de(aleat), data = dm, family = ordbeta(),
                 dispformula = ~ condition_f, control = ctrl)
  sd_d <- attr(VarCorr(fit)$cond$donor, "stddev")
  se_mal <- !isTRUE(fit$sdr$pdHess) || anyNA(sqrt(diag(vcov(fit)$cond)))
  reajuste <- length(aleat) > 1 && se_mal && sd_d < min_sd_donante
  if (reajuste) {
    aleat <- setdiff(aleat, "(1 | donor)")
    fit <- glmmTMB(formula_de(aleat), data = dm, family = ordbeta(),
                   dispformula = ~ condition_f, control = ctrl)
  }
  list(fit = fit, reajuste = reajuste)
}

contrastar <- function(fit, dm, subs) {
  b <- fixef(fit)$cond; V <- vcov(fit)$cond
  filas <- list(); tipo <- list()
  for (cn in names(contrastes)) {
    ab <- contrastes[[cn]]
    Ls <- lapply(subs, function(s) contrast_L(names(b), s, ab, subs[1]))
    res <- as.data.frame(do.call(rbind, lapply(Ls, wald, b = b, V = V)))
    filas[[cn]] <- data.frame(
      contraste = cn, subpoblacion = subs,
      nucleos = as.vector(table(dm$subcluster_f)),
      donantes_caso = sapply(subs, function(s) n_distinct(dm$donor[dm$subcluster == s & dm$condition == ab[1]])),
      donantes_ctrl = sapply(subs, function(s) n_distinct(dm$donor[dm$subcluster == s & dm$condition == ab[2]])),
      res, fdr = p.adjust(res$p, "BH"))
    rc <- wald(Reduce(`+`, Ls) / length(Ls), b, V)
    tipo[[cn]] <- data.frame(contraste = cn, subpoblaciones = length(subs),
                             estimate = rc[["estimate"]], se = rc[["se"]],
                             z = rc[["z"]], p = rc[["p"]])
  }
  list(sub = bind_rows(filas), tipo = bind_rows(tipo))
}


# (3) UN TIPO CELULAR

analizar_tipo <- function(tipo) {
  outdir <- file.path(outbase, tipo)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()
  msg("=====", tipo, "=====")

  fichero <- if (propio) file.path(entrada, "scallop_propio", paste0(tipo, "_ruido_propio.csv")) else
    file.path(entrada, "05_scallop_noise", paste0(tipo, "_cells.csv"))
  if (!file.exists(fichero)) { msg("No existe", fichero, "; se salta", tipo); return(invisible(NULL)) }
  ruido <- read_csv(fichero,
                    show_col_types = FALSE, col_select = c(cell_id, scallop_noise),
                    col_types = cols(cell_id = "c", scallop_noise = "d"))
  df <- inner_join(obs, ruido, by = "cell_id")
  stopifnot(nrow(df) == nrow(ruido), all(df$celltype == tipo))
  df <- df |> filter(condition %in% condiciones, !is.na(subcluster), !is.na(scallop_noise),
                     !is.na(sex), !is.na(age))
  msg(nrow(df), "núcleos,", n_distinct(df$donor), "donantes")

  # Covariables por donante, como en el paso 06 (edad estandarizada entre donantes)
  donantes <- df |> distinct(donor, condition, sex, age)
  stopifnot(!anyDuplicated(donantes$donor))
  if (nzchar(permutar)) {
    # Misma permutación en todos los tipos: se ordena por donante y se baraja con la semilla
    todos <- obs |> distinct(donor, condition) |> filter(condition %in% condiciones) |> arrange(donor)
    set.seed(as.integer(permutar))
    todos$condition <- sample(todos$condition)
    donantes$condition <- todos$condition[match(donantes$donor, todos$donor)]
    df$condition <- todos$condition[match(df$donor, todos$donor)]
  }
  donantes <- donantes |> mutate(condition_f = factor(condition, levels = condiciones),
                                 sex_f = factor(sex), age_z = (age - mean(age)) / sd(age))

  # Profundidad del núcleo, estandarizada dentro del tipo celular
  df <- df |> mutate(log10_umis = log10(sum),
                     log10_umis_z = (log10_umis - mean(log10_umis)) / sd(log10_umis))

  # (3a) ¿Depende scallop de la profundidad?
  rho_nuc <- cor(df$scallop_noise, df$log10_umis, method = "spearman")
  por_donante <- df |> group_by(donor, condition) |>
    summarise(nucleos = n(), ruido = mean(scallop_noise), log10_umis = median(log10_umis),
              contaminacion = median(decontX_contamination), .groups = "drop") |>
    left_join(select(donantes, donor, sex, age), by = "donor")
  rho_don <- cor(por_donante$ruido, por_donante$log10_umis, method = "spearman")
  write_csv(data.frame(tipo = tipo, rho_nucleo = rho_nuc, rho_donante = rho_don),
            file.path(outdir, "profundidad.csv"))
  msg("Ruido vs log10 UMIs: rho núcleo =", round(rho_nuc, 2), "| rho donante =", round(rho_don, 2))

  # (3b) Subpoblaciones elegibles (mismas reglas que Maxi)
  subs <- df |> count(subcluster, condition, donor) |> count(subcluster, condition) |>
    filter(n >= min_donantes) |> count(subcluster) |> filter(n == length(condiciones)) |>
    pull(subcluster)
  grandes <- df |> count(subcluster) |> filter(n >= min_nucleos) |> pull(subcluster)
  subs <- sort(intersect(subs, grandes))
  ceros <- df |> filter(subcluster %in% subs) |> group_by(subcluster, condition) |>
    summarise(cero = mean(scallop_noise <= 0), .groups = "drop") |>
    group_by(subcluster) |> summarise(cero_max = max(cero), .groups = "drop")
  fuera <- ceros$subcluster[ceros$cero_max > max_ceros]
  subs <- setdiff(subs, fuera)
  msg(length(subs), "subpoblaciones modelables;", length(fuera), "excluidas por ceros")
  stopifnot(length(subs) >= 1)

  dm <- df |> filter(subcluster %in% subs) |>
    left_join(select(donantes, donor, condition_f, sex_f, age_z), by = "donor") |>
    mutate(y = pmin(pmax(scallop_noise, 0), 1),
           subcluster_f = factor(subcluster, levels = subs), donor = factor(donor))

  # (3c) Modelo A (Maxi) y modelo B (+ profundidad)
  diag <- list()
  res <- list()
  for (m in if (nzchar(permutar)) "A" else c("A", "B")) {
    extra <- if (m == "B") "log10_umis_z" else character()
    t1 <- Sys.time()
    a <- ajustar(dm, subs, extra)
    cx <- contrastar(a$fit, dm, subs)
    write_csv(cx$sub,  file.path(outdir, paste0(m, "_subpoblaciones.csv")))
    write_csv(cx$tipo, file.path(outdir, paste0(m, "_tipo.csv")))
    res[[m]] <- cx
    extra_txt <- NA_real_
    if (m == "B") extra_txt <- fixef(a$fit)$cond[["log10_umis_z"]]
    diag[[m]] <- data.frame(tipo = tipo, modelo = m, nucleos = nrow(dm),
                            subpoblaciones = length(subs),
                            convergencia = a$fit$fit$convergence,
                            pdHess = isTRUE(a$fit$sdr$pdHess), reajuste_sin_donante = a$reajuste,
                            coef_profundidad = extra_txt,
                            minutos = round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1))
    msg("Modelo", m, "|", diag[[m]]$minutos, "min | pdHess", diag[[m]]$pdHess,
        "| subpoblaciones FDR < 0,1:", sum(cx$sub$fdr < 0.1))
  }
  write_csv(bind_rows(diag), file.path(outdir, "diagnostico.csv"))

  if (nzchar(permutar)) return(invisible(NULL))

  # (3d) Modelo C: por donante (media del ruido), como en nuestros scripts
  dc <- por_donante |> mutate(condition_f = factor(condition, levels = condiciones),
                              age_z = (age - mean(age)) / sd(age),
                              log10_umis_z = (log10_umis - mean(log10_umis)) / sd(log10_umis))
  fc <- lm(ruido ~ condition_f + sex + age_z + log10_umis_z, data = dc)
  cc <- summary(fc)$coefficients
  filas_c <- grep("^condition_f", rownames(cc), value = TRUE)
  out_c <- data.frame(tipo = tipo, contraste = paste0(sub("condition_f", "", filas_c), "_vs_", ref),
                      donantes = nrow(dc), estimate = cc[filas_c, 1], se = cc[filas_c, 2],
                      t = cc[filas_c, 3], p = cc[filas_c, 4],
                      efecto_de = cc[filas_c, 1] / summary(fc)$sigma)
  write_csv(out_c, file.path(outdir, "C_donante.csv"))
  write_csv(por_donante, file.path(outdir, "C_ruido_por_donante.csv"))

  msg(tipo, "terminado en", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
}

for (tp in tipos) {
  ok <- tryCatch({ analizar_tipo(tp); TRUE },
                 error = function(e) { msg("ERROR en", tp, ":", conditionMessage(e)); FALSE })
}


# (4) RESUMEN DE TODOS LOS TIPOS YA TERMINADOS

leer <- function(f) {
  fs <- list.files(outbase, pattern = paste0("^", f, "$"), recursive = TRUE, full.names = TRUE)
  if (!length(fs)) return(NULL)
  bind_rows(lapply(fs, function(x) read_csv(x, show_col_types = FALSE) |>
                     mutate(tipo = basename(dirname(x)), .before = 1)))
}
for (f in c("A_subpoblaciones.csv", "B_subpoblaciones.csv", "A_tipo.csv", "B_tipo.csv",
            "C_donante.csv", "profundidad.csv", "diagnostico.csv")) {
  r <- leer(f)
  if (!is.null(r)) write_csv(r, file.path(outbase, paste0("resumen_", f)))
}
sigA <- leer("A_subpoblaciones.csv")
sigB <- leer("B_subpoblaciones.csv")
if (!is.null(sigA) && !is.null(sigB)) {
  cmp <- full_join(select(sigA, tipo, contraste, subpoblacion, estimate_A = estimate, fdr_A = fdr),
                   select(sigB, tipo, contraste, subpoblacion, estimate_B = estimate, fdr_B = fdr),
                   by = c("tipo", "contraste", "subpoblacion"))
  write_csv(cmp, file.path(outbase, "resumen_A_vs_B.csv"))
  cat("\nSubpoblaciones con FDR < 0,1 (modelo A de Maxi) y qué pasa con la profundidad (B):\n")
  print(cmp |> filter(fdr_A < 0.1 | fdr_B < 0.1) |> arrange(tipo, contraste) |>
          mutate(across(where(is.numeric), \(x) signif(x, 3))), n = 100)
  cat("\nCorrelación de efectos A vs B:", round(cor(cmp$estimate_A, cmp$estimate_B, use = "complete.obs"), 3), "\n")
}
cat("\nEfecto por tipo celular (modelo A):\n"); print(leer("A_tipo.csv"))
cat("\nModelo por donante (C):\n"); print(leer("C_donante.csv"))
cat("\nProfundidad:\n"); print(leer("profundidad.csv"))
if (nzchar(permutar)) quit(save = "no")   # las permutaciones no necesitan figuras

# ==== FIGURAS ====
#     Solo leen las tablas que ha escrito este script. Para rehacerlas sin
#     repetir el análisis: Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/04_gazestani_ruido_scallop.R
#     Estilo común (tema, colores, nombres en español): scrapper/figuras/tema_tfm.R

source(file.path(proyecto, "scrapper/figuras/tema_tfm.R"))
suppressPackageStartupMessages(library(readr))
lee <- function(...) read_csv(file.path(...), show_col_types = FALSE)
sc <- bind_rows(lee(outbase, "resumen_A_subpoblaciones.csv") |> mutate(modelo = "A"),
                lee(outbase, "resumen_B_subpoblaciones.csv") |> mutate(modelo = "B")) |>
  mutate(tipo_es = nombres_tipo[tipo],
         panel = factor(nombre_contraste(contraste), levels = orden_contrastes[-1]),
         modelo = factor(modelo, c("A", "B"), c("Modelo del pipeline de referencia",
                                               "Con la profundidad como covariable")),
         sig = ifelse(fdr < 0.1, "FDR < 0,1", "FDR ≥ 0,1"))

# Methods: <tipo>/fig_A_vs_B.png
# 1. Efecto de la condición en cada subpoblación del tipo: modelo del pipeline de referencia (x)
#    frente al mismo modelo con log10 UMIs del núcleo como covariable (y).
# 2. Cada punto es una subpoblación; línea discontinua, y = x.
for (tp in unique(sc$tipo)) {
  d <- sc |> filter(tipo == tp) |>
    select(panel, subpoblacion, modelo, estimate, fdr) |>
    tidyr::pivot_wider(names_from = modelo, values_from = c(estimate, fdr))
  names(d) <- c("panel", "subpoblacion", "eA", "eB", "fA", "fB")
  g <- ggplot(d, aes(eA, eB)) +
    geom_hline(yintercept = 0, colour = "grey88") + geom_vline(xintercept = 0, colour = "grey88") +
    geom_abline(linetype = "dashed", colour = "grey55") +
    geom_point(aes(colour = ifelse(fA < 0.1, "FDR < 0,1", "FDR ≥ 0,1")), size = 2.6) +
    scale_colour_manual(values = c("FDR < 0,1" = "#B5543C", "FDR ≥ 0,1" = "grey60")) +
    facet_wrap(~ panel) +
    labs(x = "Efecto sin la profundidad (logit, pipeline de referencia)",
         y = "Efecto con la profundidad como covariable",
         caption = paste0(nombres_tipo[tp], ". Cada punto es una subpoblación; ruido Scallop, beta ordenada.")) +
    tema_tfm
  guardar_fig(g, file.path(outbase, tp), "fig_A_vs_B.png", 9, 5)
}

# Methods: fig_subpoblaciones_scallop.png
# 1. Ruido Scallop por núcleo (tablas del pipeline de referencia, 51 donantes de Gazestani).
# 2. Modelo beta ordenado por tipo: ruido ~ condición × subpoblación + sexo + edad + (1|donante) + (1|donante:subpoblación).
# 3. Contraste frente a control en cada subpoblación (Wald, IC 95 %), BH dentro de cada contraste.
# 4. Subpoblaciones con FDR < 0,1 en algún contraste; en gris, el mismo modelo con log10 UMIs del núcleo.
sel <- sc |> filter(fdr < 0.1) |> distinct(tipo, subpoblacion)
fs <- sc |> semi_join(sel, by = c("tipo", "subpoblacion"))
orden <- fs |> filter(modelo == levels(modelo)[1], panel == levels(panel)[1]) |>
  arrange(factor(tipo, levels = tipos_tfm), estimate) |>
  mutate(e = paste0(tipo_es, " · ", subpoblacion)) |> pull(e)
fs <- fs |> mutate(etq = factor(paste0(tipo_es, " · ", subpoblacion), levels = rev(orden)))
write_csv(fs |> select(tipo, subpoblacion, contraste, modelo, nucleos, donantes_caso, donantes_ctrl,
                       estimate, se, p, fdr),
          file.path(outbase, "tabla_subpoblaciones_scallop.csv"))
g <- ggplot(fs, aes(estimate, etq, colour = modelo)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_linerange(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se),
                 position = position_dodge(width = 0.6), linewidth = 0.7) +
  geom_point(aes(shape = sig), position = position_dodge(width = 0.6), size = 2.4, fill = "white", stroke = 0.9) +
  facet_wrap(~ panel, nrow = 1) +
  scale_colour_manual(values = c("#1B2A3A", "#A0A8B0")) +
  scale_shape_manual(values = c("FDR < 0,1" = 16, "FDR ≥ 0,1" = 21)) +
  labs(x = "Efecto sobre el ruido Scallop (logit; positivo = más ruido que en controles)", y = NULL,
       caption = "Gazestani et al. (2023). IC 95 %. Puntos rellenos: FDR < 0,1.") +
  tema_tfm + guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
guardar_fig(g, outbase, "fig_subpoblaciones_scallop.png", 10, 0.4 * length(orden) + 2.2)

# Methods: fig_resumen_tipos.png
# 1. Para cada tipo celular y comparación, estadístico z del efecto (efecto / error estándar).
# 2. Distancias: modelo con la profundidad igualada y la métrica estandarizada (cor_dist), scripts 06 (Lau) y 03 (Gazestani).
# 3. Scallop: efecto del tipo como media de los contrastes de sus subpoblaciones (pipeline de referencia).
# 4. Número en rojo: subpoblaciones con FDR < 0,1 (modelo con la profundidad como covariable).
z_dist <- function(f, contraste_fijo = NA) {
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f)
  if (!"contraste" %in% names(d)) d$contraste <- contraste_fijo
  d |> filter(metrica == "cor_dist") |>
    transmute(tipo = nombres_tipo[celltype], comparacion = nombre_contraste(contraste),
              analisis = "Distancias", z = efecto_de / ((ic_sup_de - ic_inf_de) / (2 * 1.96)), p,
              cohorte = ifelse(is.na(contraste_fijo), "Gazestani", "Lau"))
}
rs <- bind_rows(
  z_dist(file.path(proyecto, "results/05_ruido/Lau_32989152/submuestreo/05_modelo_submuestreo_z.csv"), "AD-Ctrl"),
  z_dist(file.path(proyecto, "results/05_ruido/Gazestani_NPH/submuestreo/05_modelo_submuestreo_z.csv")),
  lee(outbase, "resumen_A_tipo.csv") |>
    transmute(tipo = nombres_tipo[tipo], comparacion = nombre_contraste(contraste),
              analisis = "Scallop", z, p, cohorte = "Gazestani"))
n_sub <- sc |> filter(modelo == levels(modelo)[2]) |>
  group_by(tipo = tipo_es, comparacion = as.character(panel)) |>
  summarise(n = sum(fdr < 0.1), .groups = "drop") |> mutate(analisis = "Scallop")
rs <- rs |> left_join(n_sub, by = c("tipo", "comparacion", "analisis")) |>
  mutate(columna = paste0(analisis, "\n", cohorte, " · ", sub(" frente a control", "", comparacion)),
         columna = factor(columna, levels = unique(columna[order(analisis != "Distancias", cohorte != "Lau", comparacion)])),
         tipo = factor(tipo, levels = rev(nombres_tipo)),
         etq_n = ifelse(!is.na(n) & n > 0, paste0(n, " subpobl."), ""))
g <- ggplot(rs, aes(columna, tipo)) +
  geom_tile(fill = "grey97", colour = "white") +
  geom_point(aes(fill = z, size = abs(z)), shape = 21, colour = "grey30") +
  geom_point(data = filter(rs, p < 0.05), shape = 21, size = 9, colour = "#1B2A3A", stroke = 1.1, fill = NA) +
  geom_text(aes(label = etq_n), nudge_y = -0.36, size = 3, colour = "#B5543C", fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-3, 3), oob = scales::squish, name = "z") +
  scale_size_continuous(range = c(1.5, 8), limits = c(0, 3), guide = "none") +
  labs(x = NULL, y = NULL,
       caption = paste("Color: estadístico z del efecto frente a control (rojo, más ruido). Círculo negro: p < 0,05.",
                       "En rojo, subpoblaciones con FDR < 0,1 (Scallop, con la profundidad como covariable).", sep = "\n")) +
  tema_tfm + theme(legend.position = "right", legend.title = element_text(), panel.grid = element_blank())
guardar_fig(g, outbase, "fig_resumen_tipos.png", 10, 5.5)
# ==== FIN FIGURAS ====

sessionInfo()
