# Lau et al. 2020: ruido transcripcional SIN la correccion de ARN ambiental

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Septimo script. Es el script 05 entero (ruido, modelo mixto, permutacion,
# potencia, convergencia, influencia de donantes y equivalencia) con un unico
# cambio: el ruido se mide sobre las cuentas ORIGINALES normalizadas, no sobre
# las corregidas por decontX.

# Motivo (Maxi, 09-12-2026): decontX resta a cada nucleo la parte de su perfil
# que se parece al ARN ambiental. Un nucleo con mas ruido transcripcional
# tambien se aleja de su tipo celular y puede parecer "contaminado", asi que
# la correccion podria borrar parte de la senal que queremos medir.

# Los nucleos son los mismos que en el 05 (ya filtrados por contaminacion
# > 0.5, dobletes y calidad); solo cambia la matriz. Al final se comparan los
# efectos con los del script 05.

# Ejecutar desde la carpeta del proyecto:
#   Rscript scrapper/lau_2020/07_lau_ruido_sin_decontx.R > scrapper/lau_2020/logs/log_07_sin_decontx.txt 2>&1



# (0) PREPARACION

library(SingleCellExperiment)  # https://bioconductor.org/packages/SingleCellExperiment
library(Matrix)
library(lmerTest)              # lme4 + p-valores de Satterthwaite
library(ggplot2)

set.seed(1234)
nthreads <- 2

proyecto <- "~/Documentos/proyectos/alzheimer_tn"   # carpeta del proyecto
outdir   <- file.path(proyecto, "results/05_ruido/Lau_32989152/sin_decontx")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Parametros (en un solo sitio para poder cambiarlos).
n_hvg          <- 3000   # mismos HVGs que en 02_lau_analisis.R
max_nucleos    <- 500    # nucleos por donante x tipo (submuestreo, mismo n en todos)
min_nucleos    <- 20     # grupos con menos nucleos no se usan
min_donantes   <- 3      # donantes minimos por condicion para modelar un tipo
n_permutaciones <- 1000
umbral_redundancia <- 0.9   # |rho| a partir del cual dos metricas son redundantes
limites_equivalencia <- c(0.5, 1)   # en DE: ¿el efecto de AD es menor que esto?

sce <- readRDS(file.path(proyecto, "results/objects/lau_2020/lau_sce_analisis.rds"))
dim(sce)
class(logcounts(sce))   # si es DelayedMatrix, no se puede recortar el objeto entero

# (0.1) No se recorta el objeto (sce[, ...]): con matrices DelayedArray guardadas
#       en otra sesion, R falla al subconjuntar todas las matrices a la vez.
#       Se sacan los metadatos a una tabla y se trabaja con indices.
columnas <- intersect(c("donor", "condition", "celltype", "sum", "detected", "age", "sex", "pmi"),
                      colnames(colData(sce)))
meta <- as.data.frame(colData(sce)[, columnas])
meta$condition <- relevel(factor(meta$condition), ref = "Ctrl")
anotados <- which(!is.na(meta$celltype))
length(anotados)
table(meta$donor, meta$condition)

# Covariables del donante si el objeto las trae (edad, sexo, PMI).
covariables <- intersect(c("age", "sex", "pmi"), columnas)
covariables



# (1) GENES VARIABLES (scrapbook cap. 3)
#     Igual que en 02_lau_analisis.R: varianza frente a media, bloqueando por
#     donante, y los 3000 con mayor residuo.
#     Fuente: ?modelGeneVariances, ?chooseHighlyVariableGenes.

# (1.1) logcounts como matriz dispersa normal (dgCMatrix). Si la matriz
#       guardada (DelayedArray) no se deja leer, se rehace desde counts con
#       los size factors del objeto: log2(counts / size factor + 1), la misma
#       normalizacion de scrapper (?normalizeCounts).
# (1.1) Cuentas ORIGINALES (sin decontX), normalizadas como en el
#       preprocesado: size factors proporcionales al total de cuentas,
#       centrados dentro de cada donante, y log2(cuentas / size factor + 1).
lc <- as(counts(sce), "dgCMatrix")
sf <- scrapper::centerSizeFactors(colSums(lc), block = meta$donor)
lc@x <- log2(lc@x / rep(sf, diff(lc@p)) + 1)
dim(lc)
rm(sce)
gc()

var_genes <- scrapper::modelGeneVariances(lc, block = meta$donor,
                                          use.min.width = TRUE, num.threads = nthreads)$statistics
hvgs <- scrapper::chooseHighlyVariableGenes(var_genes$residuals, top = n_hvg)
length(hvgs)

# (1.2) Solo se necesitan los HVGs para el ruido.
lc <- lc[hvgs, , drop = FALSE]
dim(lc)
rm(var_genes)
gc()



# (2) RUIDO POR NUCLEO Y POR DONANTE x TIPO CELULAR
#     Para cada grupo donante x tipo se toman hasta 500 nucleos al azar (asi
#     todos los grupos tienen un tamano parecido) y, sobre los HVGs:
#       cor_dist  1 - correlacion de Pearson entre el perfil del nucleo y el
#                 perfil medio de su grupo (Ibanez-Sole et al. 2022)
#       euc_dist  distancia euclidea entre el nucleo y el perfil medio
#     El valor del grupo es la mediana de sus nucleos. La replica es el
#     donante, no el nucleo, asi que todo lo que sigue usa un valor por grupo.

grupos <- split(anotados, paste(meta$donor[anotados], meta$celltype[anotados], sep = "|"))
grupos <- grupos[lengths(grupos) >= min_nucleos]
length(grupos)

ruido <- do.call(rbind, lapply(names(grupos), function(g) {
  idx <- grupos[[g]]
  if (length(idx) > max_nucleos) idx <- sample(idx, max_nucleos)
  x <- as.matrix(lc[, idx])                    # genes x nucleos
  media <- rowMeans(x)
  cor_d <- 1 - as.vector(cor(x, media))
  euc_d <- sqrt(colSums((x - media)^2))
  data.frame(donor = meta$donor[idx[1]], celltype = meta$celltype[idx[1]],
             condition = meta$condition[idx[1]], nucleos = length(grupos[[g]]),
             cor_dist = median(cor_d, na.rm = TRUE), euc_dist = median(euc_d),
             log10_umis = median(log10(meta$sum[idx])),
             genes_detectados = median(meta$detected[idx]))
}))
for (v in covariables) ruido[[v]] <- meta[[v]][match(ruido$donor, meta$donor)]
ruido$condition <- relevel(factor(ruido$condition), ref = "Ctrl")
head(ruido)
write.csv(ruido, file.path(outdir, "01_ruido_por_donante_tipo.csv"), row.names = FALSE)

# Tipos con al menos 3 donantes en cada condicion.
n_por_cond <- table(ruido$celltype, ruido$condition)
n_por_cond
tipos <- rownames(n_por_cond)[apply(n_por_cond, 1, min) >= min_donantes]
ruido <- droplevels(ruido[ruido$celltype %in% tipos, ])
ruido$celltype <- factor(ruido$celltype)
metricas <- c("cor_dist", "euc_dist")



# (3) SELECCION DE METRICAS (tutoria 27-11-2026)
#     Correlacion de Spearman entre donantes DENTRO de cada tipo celular (para
#     que las diferencias entre tipos no la inflen), promediada entre tipos
#     con la z de Fisher. Si dos metricas tienen |rho| >= 0.9 dicen lo mismo y
#     basta con una. Tambien se mira cuanto sigue cada metrica a la
#     profundidad: una metrica que solo sigue a la profundidad mide calidad.
#     Fuente: Fisher 1921, Metron 1:3 (transformacion z).

vars_cor <- c(metricas, "log10_umis", "genes_detectados")
z <- lapply(split(ruido, ruido$celltype), function(d)
  atanh(pmin(pmax(cor(d[, vars_cor], method = "spearman"), -0.999), 0.999)))
rho <- tanh(Reduce(`+`, z) / length(z))
diag(rho) <- 1
round(rho, 2)
write.csv(round(rho, 3), file.path(outdir, "02_correlacion_metricas.csv"))
redundantes <- abs(rho[metricas, metricas]) >= umbral_redundancia & upper.tri(rho[metricas, metricas])
if (any(redundantes)) print("cor_dist y euc_dist son redundantes: basta con una") else
  print("cor_dist y euc_dist aportan informacion distinta: se modelan las dos")



# (4) MODELO DE EFECTOS MIXTOS
#     metrica ~ tipo + tipo:condicion + profundidad (+ covariables) + (1 | donante)
#     - tipo:condicion da un coeficiente por tipo celular = efecto de AD en
#       ese tipo (Ctrl es la referencia: > 0 = mas ruido en AD).
#     - (1 | donante): intercepto aleatorio, porque los tipos celulares de un
#       mismo donante no son independientes.
#     - La profundidad entra como covariable porque las distancias dependen de ella.
#     El efecto se expresa ademas en desviaciones estandar (DE) de la metrica
#     dentro del tipo celular, para comparar metricas y datasets.
#     Fuentes: Bates et al. 2015; Kuznetsova et al. 2017 (Satterthwaite).

formula_metrica <- function(m) {
  as.formula(paste(m, "~ celltype + celltype:condition +",
                   paste(c("log10_umis", covariables), collapse = " + "), "+ (1 | donor)"))
}

ajustar <- function(m, datos, optimizador = "bobyqa") {
  suppressMessages(suppressWarnings(
    lmerTest::lmer(formula_metrica(m), data = datos,
                   control = lme4::lmerControl(optimizer = optimizador))))
}

efecto_ad <- function(ajuste) {
  cf <- coef(summary(ajuste))
  cf[grepl(":conditionAD$", rownames(cf)), , drop = FALSE]
}

contrastes <- do.call(rbind, lapply(metricas, function(m) {
  aj <- ajustar(m, ruido)
  cf <- efecto_ad(aj)
  tipo <- sub("^celltype(.*):conditionAD$", "\\1", rownames(cf))
  de <- tapply(ruido[[m]], ruido$celltype, sd)[tipo]
  ic <- qt(0.975, cf[, "df"]) * cf[, "Std. Error"]
  data.frame(metrica = m, celltype = tipo, efecto = cf[, "Estimate"],
             efecto_de = cf[, "Estimate"] / de,
             ic_inf_de = (cf[, "Estimate"] - ic) / de, ic_sup_de = (cf[, "Estimate"] + ic) / de,
             t = cf[, "t value"], gl = cf[, "df"], p = cf[, "Pr(>|t|)"])
}))
contrastes$fdr <- ave(contrastes$p, contrastes$metrica, FUN = function(p) p.adjust(p, "BH"))
rownames(contrastes) <- NULL
print(contrastes, digits = 3)
write.csv(contrastes, file.path(outdir, "03_modelo_mixto_AD_vs_Ctrl.csv"), row.names = FALSE)



# (5) CONVERGENCIA Y SINGULARIDAD (tutoria 27-11-2026)
#     El modelo se ajusta con un algoritmo iterativo. Se comprueba:
#       - avisos de convergencia de lme4
#       - si es singular (varianza del donante estimada en 0)
#       - que las beta de AD no cambian con 4 optimizadores distintos
#       - que, si es singular, coincide con mínimos cuadrados sin donante
#     Fuente: lme4, ?convergence, ?isSingular, ?allFit.

convergencia <- do.call(rbind, lapply(metricas, function(m) {
  aj <- suppressMessages(suppressWarnings(lme4::lmer(formula_metrica(m), data = ruido)))
  avisos <- aj@optinfo$conv$lme4$messages
  betas <- sapply(c("bobyqa", "Nelder_Mead", "nlminbwrap", "nloptwrap"), function(o)
    efecto_ad(ajustar(m, ruido, o))[, "Estimate"])
  mco <- coef(lm(reformulate(attr(terms(lme4::nobars(formula_metrica(m))), "term.labels"), m),
                 data = ruido))
  b <- lme4::fixef(aj)
  b <- b[grepl(":conditionAD$", names(b))]
  data.frame(metrica = m, converge = length(avisos) == 0,
             avisos = paste(avisos, collapse = "; "),
             singular = lme4::isSingular(aj),
             de_donante = attr(lme4::VarCorr(aj)$donor, "stddev"), de_residual = sigma(aj),
             max_diferencia_optimizadores = max(apply(betas, 1, function(x) diff(range(x)))),
             max_diferencia_mco = max(abs(b - mco[names(b)])))
}))
print(convergencia, digits = 3)
write.csv(convergencia, file.path(outdir, "04_convergencia.csv"), row.names = FALSE)



# (6) TEST DE PERMUTACION ENTRE DONANTES
#     Se barajan las etiquetas AD/Ctrl entre DONANTES (cada donante conserva
#     todos sus tipos y su profundidad), se reajusta el modelo y se guarda el
#     t de cada tipo. p = (1 + b) / (1 + m), con b permutaciones con |t| >= |t|
#     observado. p_fwer compara con el maximo |t| entre tipos (Westfall-Young).
#     Fuentes: Phipson y Smyth 2010, doi:10.2202/1544-6115.1585;
#     Westfall y Young 1993, Resampling-Based Multiple Testing, Wiley.

donantes <- unique(ruido[, c("donor", "condition")])
permutaciones <- replicate(n_permutaciones, sample(donantes$condition), simplify = FALSE)

permutacion <- do.call(rbind, lapply(metricas, function(m) {
  t_obs <- efecto_ad(lme4::lmer(formula_metrica(m), data = ruido))[, "t value"]
  t_nul <- do.call(rbind, lapply(permutaciones, function(etq) {
    d <- ruido
    d$condition <- etq[match(d$donor, donantes$donor)]
    aj <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(formula_metrica(m), data = d))),
                   error = function(e) NULL)
    if (is.null(aj)) return(rep(NA, length(t_obs)))
    efecto_ad(aj)[names(t_obs), "t value"]
  }))
  t_nul <- t_nul[complete.cases(t_nul), , drop = FALSE]
  maximo <- apply(abs(t_nul), 1, max)
  data.frame(metrica = m, celltype = sub("^celltype(.*):conditionAD$", "\\1", names(t_obs)),
             t = t_obs,
             p_permutacion = sapply(seq_along(t_obs), function(j)
               (1 + sum(abs(t_nul[, j]) >= abs(t_obs[j]))) / (1 + nrow(t_nul))),
             p_fwer = sapply(abs(t_obs), function(t) (1 + sum(maximo >= t)) / (1 + nrow(t_nul))),
             permutaciones_validas = nrow(t_nul))
}))
permutacion <- merge(permutacion, contrastes[, c("metrica", "celltype", "p", "fdr")],
                     by = c("metrica", "celltype"))
rownames(permutacion) <- NULL
print(permutacion, digits = 3)
write.csv(permutacion, file.path(outdir, "05_permutacion.csv"), row.names = FALSE)



# (7) POTENCIA Y EFECTO MINIMO DETECTABLE
#     El efecto de AD en un tipo compara donantes, asi que la potencia depende
#     del numero de donantes por grupo. Con los donantes reales de cada tipo
#     se calcula el menor efecto (en DE) que se detectaria el 80 % de las
#     veces, sin corregir y con Bonferroni entre tipos.
#     Fuente: ?power.t.test (prueba t de dos muestras).

n <- as.data.frame.matrix(table(ruido$celltype, ruido$condition))
potencia <- data.frame(celltype = rownames(n), donantes_ctrl = n$Ctrl, donantes_ad = n$AD)
n_arm <- 2 / (1 / potencia$donantes_ctrl + 1 / potencia$donantes_ad)   # media armonica
potencia$efecto_minimo_de <- sapply(n_arm, function(k)
  power.t.test(n = k, power = 0.8, sig.level = 0.05)$delta)
potencia$efecto_minimo_de_bonferroni <- sapply(n_arm, function(k)
  power.t.test(n = k, power = 0.8, sig.level = 0.05 / length(tipos))$delta)
potencia$potencia_0.5de <- sapply(n_arm, function(k) power.t.test(n = k, delta = 0.5)$power)
print(potencia, digits = 3)
write.csv(potencia, file.path(outdir, "06_potencia.csv"), row.names = FALSE)



# (8) INFLUENCIA DE CADA DONANTE (dejando uno fuera)
#     Con 21 donantes, uno atipico (NC16 y AD6 tienen poca profundidad y ruido
#     alto) puede mover un resultado. Se repite el modelo quitando cada vez un
#     donante y se mira cuanto cambia el efecto de AD, que donante influye mas
#     y si alguna vez cambia de signo o de significacion (p < 0.05).

efectos <- function(m, datos) {
  cf <- efecto_ad(ajustar(m, datos))
  tipo <- sub("^celltype(.*):conditionAD$", "\\1", rownames(cf))
  de <- tapply(datos[[m]], datos$celltype, sd)[tipo]
  data.frame(metrica = m, celltype = tipo, estimate = cf[, "Estimate"], se = cf[, "Std. Error"],
             gl = cf[, "df"], p = cf[, "Pr(>|t|)"], de = de, efecto_de = cf[, "Estimate"] / de)
}

sin_uno <- do.call(rbind, lapply(metricas, function(m) {
  do.call(rbind, lapply(unique(ruido$donor), function(fuera) {
    r <- efectos(m, droplevels(ruido[ruido$donor != fuera, ]))
    r$donante_fuera <- fuera
    r
  }))
}))
completo <- do.call(rbind, lapply(metricas, function(m) efectos(m, ruido)))
sin_uno <- merge(sin_uno, completo[, c("metrica", "celltype", "efecto_de", "p")],
                 by = c("metrica", "celltype"), suffixes = c("", "_todos"))
write.csv(sin_uno, file.path(outdir, "07_dejando_un_donante_fuera.csv"), row.names = FALSE)

influencia <- do.call(rbind, lapply(split(sin_uno, list(sin_uno$metrica, sin_uno$celltype), drop = TRUE), function(d) {
  cambio <- abs(d$efecto_de - d$efecto_de_todos)
  data.frame(metrica = d$metrica[1], celltype = d$celltype[1],
             efecto_todos_de = d$efecto_de_todos[1], min_de = min(d$efecto_de), max_de = max(d$efecto_de),
             donante_mas_influyente = d$donante_fuera[which.max(cambio)], cambio_max_de = max(cambio),
             cambios_de_signo = sum(sign(d$efecto_de) != sign(d$efecto_de_todos)),
             cambios_de_significacion = sum((d$p < 0.05) != (d$p_todos < 0.05)))
}))
rownames(influencia) <- NULL
print(influencia, digits = 3)
write.csv(influencia, file.path(outdir, "08_influencia_donantes.csv"), row.names = FALSE)



# (9) EQUIVALENCIA (TOST)
#     "No significativo" no demuestra que no haya efecto. Dos pruebas t
#     unilaterales comprueban si el efecto de AD esta dentro de +/- delta DE:
#     p_tost = max(p de "efecto <= -delta", p de "efecto >= +delta").
#     p_tost < 0.05 -> el efecto es menor que delta. Equivale a que el IC 90 %
#     quede dentro de (-delta, +delta).
#     Fuentes: Schuirmann 1987, doi:10.1007/BF01068419; Lakens 2017,
#     doi:10.1177/1948550617697177.

tost <- do.call(rbind, lapply(limites_equivalencia, function(delta) {
  d <- completo
  d$delta_de <- delta
  d$ic90_inf_de <- (d$estimate - qt(0.95, d$gl) * d$se) / d$de
  d$ic90_sup_de <- (d$estimate + qt(0.95, d$gl) * d$se) / d$de
  d$descarta_mas_de <- pmax(abs(d$ic90_inf_de), abs(d$ic90_sup_de))   # efecto minimo descartado
  p_inf <- pt((d$estimate + delta * d$de) / d$se, d$gl, lower.tail = FALSE)
  p_sup <- pt((d$estimate - delta * d$de) / d$se, d$gl)
  d$p_tost <- pmax(p_inf, p_sup)
  d$equivalente <- d$p_tost < 0.05
  d[, c("metrica", "celltype", "delta_de", "efecto_de", "ic90_inf_de", "ic90_sup_de",
        "descarta_mas_de", "p_tost", "equivalente")]
}))
rownames(tost) <- NULL
print(tost, digits = 3)
write.csv(tost, file.path(outdir, "09_equivalencia_tost.csv"), row.names = FALSE)



# (10) FIGURAS
#     Un punto por donante: es la replica.

for (m in metricas) {
  g <- ggplot(ruido, aes(x = celltype, y = .data[[m]], colour = condition)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(0.8)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 1.5) +
    scale_colour_manual(values = c(Ctrl = "#2a78d6", AD = "#eb6834")) +
    labs(x = NULL, y = m, colour = NULL, caption = "Cada punto es un donante.") +
    theme_bw()
  ggsave(file.path(outdir, paste0("10_", m, "_por_tipo.png")), g, width = 9, height = 4.5, dpi = 150)
}

g <- ggplot(contrastes, aes(x = efecto_de, y = celltype)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(xmin = ic_inf_de, xmax = ic_sup_de)) +
  facet_wrap(~ metrica) +
  labs(x = "Efecto de AD (DE dentro del tipo, IC 95 %)", y = NULL) +
  theme_bw()
ggsave(file.path(outdir, "11_efectos_AD.png"), g, width = 8, height = 4, dpi = 150)

g <- ggplot(ruido, aes(x = log10_umis, y = cor_dist, colour = celltype)) +
  geom_point() +
  labs(x = "Mediana de log10(UMIs) del grupo", y = "cor_dist", colour = NULL,
       caption = "Cada punto es un donante x tipo celular.") +
  theme_bw()
ggsave(file.path(outdir, "12_cor_dist_vs_profundidad.png"), g, width = 7, height = 5, dpi = 150)

g <- ggplot(sin_uno, aes(x = efecto_de, y = celltype)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.4, size = 1) +
  geom_point(aes(x = efecto_de_todos), colour = "#e34948", size = 2.5, shape = 18) +
  facet_wrap(~ metrica) +
  labs(x = "Efecto de AD (DE) quitando un donante cada vez", y = NULL,
       caption = "Gris: un ajuste por donante quitado. Rojo: todos los donantes.") +
  theme_bw()
ggsave(file.path(outdir, "13_dejando_un_donante_fuera.png"), g, width = 8, height = 4, dpi = 150)

t05 <- tost[tost$delta_de == min(limites_equivalencia), ]
g <- ggplot(t05, aes(x = efecto_de, y = celltype)) +
  annotate("rect", xmin = -min(limites_equivalencia), xmax = min(limites_equivalencia),
           ymin = -Inf, ymax = Inf, fill = "#1baf7a", alpha = 0.12) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(xmin = ic90_inf_de, xmax = ic90_sup_de)) +
  facet_wrap(~ metrica) +
  labs(x = "Efecto de AD (DE, IC 90 %)", y = NULL,
       caption = "Zona verde: +/- 0.5 DE. Si el IC 90 % cae dentro, el efecto es menor de 0.5 DE (TOST).") +
  theme_bw()
ggsave(file.path(outdir, "14_equivalencia_tost.png"), g, width = 8, height = 4, dpi = 150)



# (11) COMPARACION CON EL SCRIPT 05 (cuentas corregidas por decontX)

f05 <- file.path(proyecto, "results/05_ruido/Lau_32989152/03_modelo_mixto_AD_vs_Ctrl.csv")
if (file.exists(f05)) {
  con <- read.csv(f05)
  comp <- merge(con[, c("metrica", "celltype", "efecto_de", "p")],
                contrastes[, c("metrica", "celltype", "efecto_de", "p")],
                by = c("metrica", "celltype"), suffixes = c("_con_decontx", "_sin_decontx"))
  print(comp, digits = 3)
  cat("Correlacion de los efectos (DE) con y sin decontX:",
      round(cor(comp$efecto_de_con_decontx, comp$efecto_de_sin_decontx), 2), "\n")
  write.csv(comp, file.path(outdir, "15_comparacion_con_decontx.csv"), row.names = FALSE)

  g <- ggplot(comp, aes(efecto_de_con_decontx, efecto_de_sin_decontx, colour = celltype)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_point(size = 3) + facet_wrap(~ metrica) +
    labs(x = "Efecto de AD con decontX (DE)", y = "Efecto de AD sin decontX (DE)", colour = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(outdir, "15_comparacion_con_decontx.png"), g, width = 8, height = 4, dpi = 300, bg = "white")
}

sessionInfo()
