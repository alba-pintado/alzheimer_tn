# Gazestani et al. 2023: ruido transcripcional por donante y modelo de efectos mixtos

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Mismo analisis que scrapper/lau_2020/05_lau_ruido_modelo_mixto.R, adaptado a
# Gazestani: biopsias de corteza frontal de 52 pacientes vivos con
# hidrocefalia normotensiva (NPH), en tres grupos:
#   Ctrl (25, sin patologia), Abeta (19, placas de beta-amiloide) y
#   AbetaTau (8, placas y tau): AD temprano e intermedio.
# Cada grupo con patologia se compara con Ctrl en cada tipo celular.

#   (1) Normalizacion y genes variables (HVGs)
#   (2) Ruido por nucleo y resumen por donante x tipo celular
#   (3) Seleccion de metricas: correlacion entre metricas y con la profundidad
#   (4) Modelo de efectos mixtos: Abeta y AbetaTau frente a Ctrl en cada tipo
#   (5) Convergencia y singularidad del modelo
#   (6) Test de permutacion entre donantes
#   (7) Potencia y efecto minimo detectable
#   (8) Influencia de cada donante (dejando uno fuera)
#   (9) Equivalencia (TOST)
#   (10) Figuras

# Entrada: results/objects/gazestani_2023/<tipo>.rds (01_gazestani_extraer.R).
# Se ejecuta con el R normal (el mismo que el script de Lau):
#   Rscript scrapper/gazestani_2023/02_gazestani_ruido_modelo_mixto.R \
#     > scrapper/gazestani_2023/logs/log_02_gazestani_ruido.txt 2>&1

# Fuentes generales:
#   Datos: Gazestani et al. 2023, Cell 186:4438, doi:10.1016/j.cell.2023.08.005
#   Libro de scrapper: https://bioconductor.org/books/release/scrapbook/
#   Bates et al. 2015, J Stat Softw 67(1), doi:10.18637/jss.v067.i01 (lme4)
#   Kuznetsova et al. 2017, J Stat Softw 82(13), doi:10.18637/jss.v082.i13 (lmerTest)
#   Ibanez-Sole et al. 2022, eLife 11:e80380, doi:10.7554/eLife.80380 (metricas de ruido)
#   Zimmerman et al. 2021, Nat Commun 12:738, doi:10.1038/s41467-021-21038-1 (donante como replica)



# (0) PREPARACION

library(Matrix)
library(lmerTest)              # lme4 + p-valores de Satterthwaite
library(ggplot2)

set.seed(1234)
nthreads <- 2

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
entrada  <- file.path(proyecto, "results/objects/gazestani_2023")
outdir   <- file.path(proyecto, "results/05_ruido/Gazestani_NPH")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Parametros: los mismos que en Lau.
n_hvg          <- 3000
max_nucleos    <- 500    # nucleos por donante x tipo
min_nucleos    <- 20     # grupos con menos nucleos no se usan
min_donantes   <- 3      # donantes minimos por condicion para modelar un tipo
n_permutaciones <- 1000
umbral_redundancia <- 0.9
limites_equivalencia <- c(0.5, 1)
condiciones <- c("Ctrl", "Abeta", "AbetaTau")   # la primera es la referencia

# (0.1) Juntar los tipos celulares (genes comunes a todos).
partes <- lapply(list.files(entrada, pattern = "\\.rds$", full.names = TRUE), readRDS)
genes <- Reduce(intersect, lapply(partes, function(p) rownames(p$counts)))
length(genes)
counts <- do.call(cbind, lapply(partes, function(p) p$counts[genes, ]))
columnas <- Reduce(intersect, lapply(partes, function(p) colnames(p$meta)))
meta <- do.call(rbind, lapply(partes, function(p) p$meta[, columnas]))
rm(partes)
gc()
dim(counts)
meta$condition <- factor(meta$condition, levels = condiciones)
table(meta$celltype, meta$condition)
length(unique(meta$donor))

# Covariables del donante si estan en los metadatos (edad, sexo).
covariables <- intersect(c("age", "sex"), tolower(colnames(meta)))
for (v in covariables) meta[[v]] <- meta[[which(tolower(colnames(meta)) == v)[1]]]
covariables



# (1) NORMALIZACION Y GENES VARIABLES
#     log2(cuentas / size factor + 1), con size factors centrados (la
#     normalizacion de scrapper, ?normalizeCounts). HVGs como en Lau:
#     varianza frente a media bloqueando por donante, los 3000 de mayor residuo.

sf <- meta$sum / mean(meta$sum)
lc <- counts
lc@x <- log2(lc@x / rep(sf, diff(lc@p)) + 1)
rm(counts)
gc()

var_genes <- scrapper::modelGeneVariances(lc, block = meta$donor,
                                          use.min.width = TRUE, num.threads = nthreads)$statistics
hvgs <- scrapper::chooseHighlyVariableGenes(var_genes$residuals, top = n_hvg)
lc <- lc[hvgs, , drop = FALSE]
rm(var_genes)
gc()
dim(lc)



# (2) RUIDO POR NUCLEO Y POR DONANTE x TIPO CELULAR
#     cor_dist: 1 - correlacion con el perfil medio del grupo donante x tipo.
#     euc_dist: distancia euclidea a ese perfil. Mediana por grupo.

grupos <- split(seq_len(ncol(lc)), paste(meta$donor, meta$celltype, sep = "|"))
grupos <- grupos[lengths(grupos) >= min_nucleos]
length(grupos)

ruido <- do.call(rbind, lapply(names(grupos), function(g) {
  idx <- grupos[[g]]
  if (length(idx) > max_nucleos) idx <- sample(idx, max_nucleos)
  x <- as.matrix(lc[, idx])
  media <- rowMeans(x)
  data.frame(donor = meta$donor[idx[1]], celltype = meta$celltype[idx[1]],
             condition = meta$condition[idx[1]], nucleos = length(grupos[[g]]),
             cor_dist = median(1 - as.vector(cor(x, media)), na.rm = TRUE),
             euc_dist = median(sqrt(colSums((x - media)^2))),
             log10_umis = median(log10(meta$sum[idx])),
             genes_detectados = median(meta$detected[idx]))
}))
for (v in covariables) ruido[[v]] <- meta[[v]][match(ruido$donor, meta$donor)]
ruido$condition <- factor(ruido$condition, levels = condiciones)
write.csv(ruido, file.path(outdir, "01_ruido_por_donante_tipo.csv"), row.names = FALSE)

n_por_cond <- table(ruido$celltype, ruido$condition)
n_por_cond
tipos <- rownames(n_por_cond)[apply(n_por_cond, 1, min) >= min_donantes]
ruido <- droplevels(ruido[ruido$celltype %in% tipos, ])
ruido$celltype <- factor(ruido$celltype)
metricas <- c("cor_dist", "euc_dist")



# (3) SELECCION DE METRICAS
#     Spearman entre donantes dentro de cada tipo, promediada con la z de Fisher.

vars_cor <- c(metricas, "log10_umis", "genes_detectados")
z <- lapply(split(ruido, ruido$celltype), function(d)
  atanh(pmin(pmax(cor(d[, vars_cor], method = "spearman"), -0.999), 0.999)))
rho <- tanh(Reduce(`+`, z) / length(z))
diag(rho) <- 1
round(rho, 2)
write.csv(round(rho, 3), file.path(outdir, "02_correlacion_metricas.csv"))



# (4) MODELO DE EFECTOS MIXTOS
#     metrica ~ tipo + tipo:condicion + profundidad (+ edad, sexo) + (1 | donante)
#     Dos coeficientes por tipo: Abeta - Ctrl y AbetaTau - Ctrl.

formula_metrica <- function(m) {
  as.formula(paste(m, "~ celltype + celltype:condition +",
                   paste(c("log10_umis", covariables), collapse = " + "), "+ (1 | donor)"))
}
ajustar <- function(m, datos, optimizador = "bobyqa") {
  suppressMessages(suppressWarnings(
    lmerTest::lmer(formula_metrica(m), data = datos,
                   control = lme4::lmerControl(optimizer = optimizador))))
}
efecto <- function(ajuste) {
  cf <- coef(summary(ajuste))
  cf[grepl(":condition", rownames(cf)), , drop = FALSE]
}
tipo_de  <- function(t) sub("^celltype(.*):condition.*$", "\\1", t)
contraste_de <- function(t) paste0(sub("^.*:condition", "", t), "-Ctrl")

efectos <- function(m, datos) {
  cf <- efecto(ajustar(m, datos))
  tipo <- tipo_de(rownames(cf))
  de <- tapply(datos[[m]], datos$celltype, sd)[tipo]
  data.frame(metrica = m, contraste = contraste_de(rownames(cf)), celltype = tipo,
             estimate = cf[, "Estimate"], se = cf[, "Std. Error"], gl = cf[, "df"],
             t = cf[, "t value"], p = cf[, "Pr(>|t|)"], de = de, efecto_de = cf[, "Estimate"] / de)
}

completo <- do.call(rbind, lapply(metricas, function(m) efectos(m, ruido)))
completo$ic_inf_de <- (completo$estimate - qt(0.975, completo$gl) * completo$se) / completo$de
completo$ic_sup_de <- (completo$estimate + qt(0.975, completo$gl) * completo$se) / completo$de
completo$fdr <- ave(completo$p, completo$metrica, completo$contraste, FUN = function(p) p.adjust(p, "BH"))
rownames(completo) <- NULL
print(completo[, c("metrica", "contraste", "celltype", "efecto_de", "ic_inf_de", "ic_sup_de", "p", "fdr")], digits = 3)
write.csv(completo, file.path(outdir, "03_modelo_mixto_vs_Ctrl.csv"), row.names = FALSE)



# (5) CONVERGENCIA Y SINGULARIDAD

convergencia <- do.call(rbind, lapply(metricas, function(m) {
  aj <- suppressMessages(suppressWarnings(lme4::lmer(formula_metrica(m), data = ruido)))
  avisos <- aj@optinfo$conv$lme4$messages
  betas <- sapply(c("bobyqa", "Nelder_Mead", "nlminbwrap", "nloptwrap"), function(o)
    efecto(ajustar(m, ruido, o))[, "Estimate"])
  mco <- coef(lm(reformulate(attr(terms(lme4::nobars(formula_metrica(m))), "term.labels"), m), data = ruido))
  b <- lme4::fixef(aj)
  b <- b[grepl(":condition", names(b))]
  data.frame(metrica = m, converge = length(avisos) == 0, avisos = paste(avisos, collapse = "; "),
             singular = lme4::isSingular(aj),
             de_donante = attr(lme4::VarCorr(aj)$donor, "stddev"), de_residual = sigma(aj),
             max_diferencia_optimizadores = max(apply(betas, 1, function(x) diff(range(x)))),
             max_diferencia_mco = max(abs(b - mco[names(b)])))
}))
rownames(convergencia) <- NULL
print(convergencia, digits = 3)
write.csv(convergencia, file.path(outdir, "04_convergencia.csv"), row.names = FALSE)



# (6) TEST DE PERMUTACION ENTRE DONANTES
#     Se barajan las tres etiquetas entre donantes (cada donante conserva sus
#     tipos y su profundidad). p_fwer: maximo |t| entre tipos (Westfall-Young).

donantes <- unique(ruido[, c("donor", "condition")])
permutaciones <- replicate(n_permutaciones, sample(donantes$condition), simplify = FALSE)

permutacion <- do.call(rbind, lapply(metricas, function(m) {
  t_obs <- efecto(lme4::lmer(formula_metrica(m), data = ruido))[, "t value"]
  t_nul <- do.call(rbind, lapply(permutaciones, function(etq) {
    d <- ruido
    d$condition <- etq[match(d$donor, donantes$donor)]
    aj <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(formula_metrica(m), data = d))),
                   error = function(e) NULL)
    if (is.null(aj)) return(rep(NA, length(t_obs)))
    efecto(aj)[names(t_obs), "t value"]
  }))
  t_nul <- t_nul[complete.cases(t_nul), , drop = FALSE]
  do.call(rbind, lapply(unique(contraste_de(names(t_obs))), function(cn) {
    j <- which(contraste_de(names(t_obs)) == cn)
    maximo <- apply(abs(t_nul[, j, drop = FALSE]), 1, max)
    data.frame(metrica = m, contraste = cn, celltype = tipo_de(names(t_obs)[j]), t = t_obs[j],
               p_permutacion = sapply(j, function(k) (1 + sum(abs(t_nul[, k]) >= abs(t_obs[k]))) / (1 + nrow(t_nul))),
               p_fwer = sapply(abs(t_obs[j]), function(t) (1 + sum(maximo >= t)) / (1 + nrow(t_nul))),
               permutaciones_validas = nrow(t_nul))
  }))
}))
permutacion <- merge(permutacion, completo[, c("metrica", "contraste", "celltype", "p", "fdr")],
                     by = c("metrica", "contraste", "celltype"))
print(permutacion, digits = 3)
write.csv(permutacion, file.path(outdir, "05_permutacion.csv"), row.names = FALSE)



# (7) POTENCIA Y EFECTO MINIMO DETECTABLE (cada grupo frente a Ctrl)

n <- as.data.frame.matrix(table(ruido$celltype, ruido$condition))
potencia <- do.call(rbind, lapply(condiciones[-1], function(cn) {
  n_arm <- 2 / (1 / n$Ctrl + 1 / n[[cn]])
  data.frame(contraste = paste0(cn, "-Ctrl"), celltype = rownames(n),
             donantes_ctrl = n$Ctrl, donantes_grupo = n[[cn]],
             efecto_minimo_de = sapply(n_arm, function(k) power.t.test(n = k, power = 0.8)$delta),
             efecto_minimo_de_bonferroni = sapply(n_arm, function(k)
               power.t.test(n = k, power = 0.8, sig.level = 0.05 / length(tipos))$delta),
             potencia_0.5de = sapply(n_arm, function(k) power.t.test(n = k, delta = 0.5)$power))
}))
print(potencia, digits = 3)
write.csv(potencia, file.path(outdir, "06_potencia.csv"), row.names = FALSE)



# (8) INFLUENCIA DE CADA DONANTE (dejando uno fuera)

sin_uno <- do.call(rbind, lapply(metricas, function(m) {
  do.call(rbind, lapply(unique(ruido$donor), function(fuera) {
    r <- tryCatch(efectos(m, droplevels(ruido[ruido$donor != fuera, ])), error = function(e) NULL)
    if (!is.null(r)) r$donante_fuera <- fuera
    r
  }))
}))
sin_uno <- merge(sin_uno, completo[, c("metrica", "contraste", "celltype", "efecto_de", "p")],
                 by = c("metrica", "contraste", "celltype"), suffixes = c("", "_todos"))
write.csv(sin_uno, file.path(outdir, "07_dejando_un_donante_fuera.csv"), row.names = FALSE)

influencia <- do.call(rbind, lapply(split(sin_uno, list(sin_uno$metrica, sin_uno$contraste, sin_uno$celltype), drop = TRUE), function(d) {
  cambio <- abs(d$efecto_de - d$efecto_de_todos)
  data.frame(metrica = d$metrica[1], contraste = d$contraste[1], celltype = d$celltype[1],
             efecto_todos_de = d$efecto_de_todos[1], min_de = min(d$efecto_de), max_de = max(d$efecto_de),
             donante_mas_influyente = d$donante_fuera[which.max(cambio)], cambio_max_de = max(cambio),
             cambios_de_signo = sum(sign(d$efecto_de) != sign(d$efecto_de_todos)),
             cambios_de_significacion = sum((d$p < 0.05) != (d$p_todos < 0.05)))
}))
rownames(influencia) <- NULL
print(influencia, digits = 3)
write.csv(influencia, file.path(outdir, "08_influencia_donantes.csv"), row.names = FALSE)



# (9) EQUIVALENCIA (TOST): ¿el efecto es menor de 0.5 / 1 DE?
#     Fuentes: Schuirmann 1987, doi:10.1007/BF01068419; Lakens 2017, doi:10.1177/1948550617697177.

tost <- do.call(rbind, lapply(limites_equivalencia, function(delta) {
  d <- completo
  d$delta_de <- delta
  d$ic90_inf_de <- (d$estimate - qt(0.95, d$gl) * d$se) / d$de
  d$ic90_sup_de <- (d$estimate + qt(0.95, d$gl) * d$se) / d$de
  d$descarta_mas_de <- pmax(abs(d$ic90_inf_de), abs(d$ic90_sup_de))
  p_inf <- pt((d$estimate + delta * d$de) / d$se, d$gl, lower.tail = FALSE)
  p_sup <- pt((d$estimate - delta * d$de) / d$se, d$gl)
  d$p_tost <- pmax(p_inf, p_sup)
  d$equivalente <- d$p_tost < 0.05
  d[, c("metrica", "contraste", "celltype", "delta_de", "efecto_de", "ic90_inf_de", "ic90_sup_de",
        "descarta_mas_de", "p_tost", "equivalente")]
}))
rownames(tost) <- NULL
print(tost, digits = 3)
write.csv(tost, file.path(outdir, "09_equivalencia_tost.csv"), row.names = FALSE)



# ==== FIGURAS ====
#     Solo leen las tablas que ha escrito este script. Para rehacerlas sin
#     repetir el análisis: Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/02_gazestani_ruido_modelo_mixto.R
#     Estilo común (tema, colores, nombres en español): scrapper/figuras/tema_tfm.R

source(file.path(proyecto, "scrapper/figuras/tema_tfm.R"))
t_ruido   <- read.csv(file.path(outdir, "01_ruido_por_donante_tipo.csv"))
t_modelo  <- read.csv(file.path(outdir, "03_modelo_mixto_vs_Ctrl.csv"))
t_sin_uno <- read.csv(file.path(outdir, "07_dejando_un_donante_fuera.csv"))
t_tost    <- read.csv(file.path(outdir, "09_equivalencia_tost.csv"))

# Methods: 10_cor_dist_por_tipo.png, 10_euc_dist_por_tipo.png
# 1. Ruido de cada donante y tipo celular: mediana de la métrica en ≤ 500 núcleos (3.000 genes variables).
# 2. Cajas por condición; cada punto es un donante, que es la unidad de réplica.
for (m in c("cor_dist", "euc_dist")) fig_por_tipo(t_ruido, m, outdir, paste0("10_", m, "_por_tipo.png"))

# Methods: 11_efectos_vs_Ctrl.png
# 1. Modelo mixto: métrica ~ tipo + tipo:condición + log10 UMIs (+ edad + sexo en Lau) + (1 | donante).
# 2. Efecto de la condición frente a control en cada tipo celular, en DE de la métrica dentro del tipo, con IC 95 %.
fig_efectos(t_modelo, outdir, "11_efectos_vs_Ctrl.png",
            pie = "Modelo mixto con la profundidad como covariable y el donante como efecto aleatorio.")

# Methods: 12_cor_dist_vs_profundidad.png
# 1. Mediana de cor_dist frente a la mediana de log10 UMIs de cada donante × tipo celular.
# 2. ρ: mediana entre tipos celulares de la correlación de Spearman.
fig_profundidad(t_ruido, outdir, "12_cor_dist_vs_profundidad.png")

# Methods: 14_dejando_un_donante_fuera.png
# 1. El modelo se ajusta de nuevo quitando cada vez un donante; un punto gris por ajuste.
# 2. Rombo: efecto con todos los donantes.
fig_sin_uno(t_sin_uno, outdir, "14_dejando_un_donante_fuera.png")

# Methods: 13_equivalencia_tost.png
# 1. IC 90 % del efecto frente a control, en DE (equivale a dos tests unilaterales al 5 %, TOST).
# 2. Bandas: márgenes de equivalencia de ±0,5 DE (oscura) y ±1 DE (clara).
fig_efectos(subset(t_tost, delta_de == min(delta_de)), outdir, "13_equivalencia_tost.png",
            inf = "ic90_inf_de", sup = "ic90_sup_de", bandas = TRUE,
            xlab = "Efecto frente a control (DE dentro del tipo, IC 90 %)",
            pie = "Bandas: ±0,5 y ±1 DE. Un intervalo dentro de la banda descarta efectos mayores que ese margen (TOST).")
# ==== FIN FIGURAS ====

sessionInfo()
