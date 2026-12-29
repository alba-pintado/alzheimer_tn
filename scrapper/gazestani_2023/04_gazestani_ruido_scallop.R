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
#   results/05_ruido/Gazestani_NPH/scallop/resumen_*.csv (al terminar todos)
#
# Uso
#   Rscript 04_gazestani_ruido_scallop.R            # los 7 tipos, en orden
#   Rscript 04_gazestani_ruido_scallop.R MG         # un tipo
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
# lugar del de las tablas de Maxi, y los resultados van a scallop_propio/.
propio   <- Sys.getenv("RUIDO_PROPIO") == "1"
outbase  <- file.path(proyecto, "results/05_ruido/Gazestani_NPH",
                      if (propio) "scallop_propio" else "scallop")
# Con PERMUTAR=<semilla> se barajan las condiciones entre donantes (cada donante
# conserva sexo, edad y todos sus núcleos), solo se ajusta el modelo A y los
# resultados van a scallop_perm/<semilla>/. Lo usa 09b_permutacion_modelo.sh.
permutar <- Sys.getenv("PERMUTAR")
if (nzchar(permutar)) {
  outbase <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/scallop_perm", permutar)
}
dir.create(outbase, recursive = TRUE, showWarnings = FALSE)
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

  # (3e) Figura: efecto por subpoblación con y sin profundidad
  comp <- inner_join(res$A$sub, res$B$sub, by = c("contraste", "subpoblacion"),
                     suffix = c("_A", "_B"))
  p <- ggplot(comp, aes(estimate_A, estimate_B)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(aes(colour = fdr_A < 0.1), size = 2.4) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#B5543C"),
                        labels = c("FDR >= 0,1", "FDR < 0,1 (modelo de Maxi)"), name = NULL) +
    facet_wrap(~ gsub("_", " ", contraste)) +
    labs(x = "Efecto sin profundidad (logit, modelo de Maxi)",
         y = "Efecto con la profundidad como covariable",
         title = paste0(tipo, ": efecto de la condición por subpoblación"),
         subtitle = "Ruido scallop, beta ordenada; cada punto es una subpoblación") +
    theme_bw(base_size = 12) + theme(legend.position = "top")
  ggsave(file.path(outdir, "fig_A_vs_B.png"), p, width = 9, height = 5, dpi = 200, bg = "white")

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
sessionInfo()
