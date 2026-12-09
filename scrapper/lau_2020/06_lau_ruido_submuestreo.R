# Lau et al. 2020: ruido con la profundidad igualada por submuestreo

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Sexto script. En 05_lau_ruido_modelo_mixto.R el ruido depende mucho de la
# profundidad (rho = -0.92) y la profundidad entra solo como covariable. Aqui
# se iguala la profundidad antes de medir el ruido: en cada tipo celular, las
# cuentas de cada nucleo se submuestrean (binomial) hasta el percentil 20 de
# UMIs de ese tipo, y los nucleos por debajo se descartan. Asi todos los
# nucleos de un tipo tienen la misma profundidad esperada y el modelo ya no
# necesita corregirla.

#   (1) HVGs (igual que en 05)
#   (2) Submuestreo de cuentas por tipo celular
#   (3) Ruido por donante x tipo (igual que en 05)
#   (4) Modelo mixto sin covariable de profundidad
#   (4b) El mismo modelo con cada metrica estandarizada dentro del tipo celular
#   (5) Comparacion con el modelo del script 05
#   (6) Figuras

# Ejecutar desde la carpeta del proyecto:
#   Rscript scrapper/lau_2020/06_lau_ruido_submuestreo.R > scrapper/lau_2020/logs/log_06_submuestreo.txt 2>&1

# Fuentes:
#   Libro de scrapper: https://bioconductor.org/books/release/scrapbook/
#   OSCA, cap. "Normalization" (downsampling): https://bioconductor.org/books/release/OSCA.basic/normalization.html
#   Ibanez-Sole et al. 2022, eLife 11:e80380 (efecto de la profundidad en las metricas de ruido)



# (0) PREPARACION

library(SingleCellExperiment)
library(Matrix)
library(lmerTest)

set.seed(1234)
nthreads <- 2

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
outdir   <- file.path(proyecto, "results/05_ruido/Lau_32989152/submuestreo")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

n_hvg        <- 3000
max_nucleos  <- 500
min_nucleos  <- 20
min_donantes <- 3
percentil    <- 0.2   # profundidad objetivo de cada tipo celular

sce <- readRDS(file.path(proyecto, "results/objects/lau_2020/lau_sce_analisis.rds"))
columnas <- intersect(c("donor", "condition", "celltype", "sum", "detected", "age", "sex", "pmi"),
                      colnames(colData(sce)))
meta <- as.data.frame(colData(sce)[, columnas])
meta$condition <- relevel(factor(meta$condition), ref = "Ctrl")
covariables <- intersect(c("age", "sex", "pmi"), columnas)
anotados <- which(!is.na(meta$celltype))

cuentas <- as(counts(sce), "dgCMatrix")
sf <- sizeFactors(sce)
if (is.null(sf)) sf <- colSums(cuentas) / mean(colSums(cuentas))
rm(sce)
gc()



# (1) HVGs: los mismos que en 05 (log-cuentas normalizadas, bloqueando por donante)

lc <- cuentas
lc@x <- log2(lc@x / rep(sf, diff(lc@p)) + 1)
var_genes <- scrapper::modelGeneVariances(lc, block = meta$donor,
                                          use.min.width = TRUE, num.threads = nthreads)$statistics
hvgs <- scrapper::chooseHighlyVariableGenes(var_genes$residuals, top = n_hvg)
rm(lc, var_genes)
gc()

# Solo se submuestrean los HVGs: el submuestreo binomial es independiente para
# cada gen, asi que basta con usar la proporcion calculada con el total del nucleo.
cuentas <- cuentas[hvgs, , drop = FALSE]
total <- meta$sum
if (is.null(total)) stop("El objeto no tiene la columna 'sum' (UMIs por nucleo)")



# (2) SUBMUESTREO POR TIPO CELULAR

objetivo <- tapply(total[anotados], meta$celltype[anotados], quantile, probs = percentil)
print(round(objetivo))

meta$objetivo <- objetivo[as.character(meta$celltype)]
validos <- anotados[total[anotados] >= meta$objetivo[anotados]]
cat("Nucleos que se quedan:", length(validos), "de", length(anotados), "\n")

prop <- rep(0, ncol(cuentas))
prop[validos] <- meta$objetivo[validos] / total[validos]
cuentas@x <- as.numeric(rbinom(length(cuentas@x), size = as.integer(cuentas@x),
                               prob = rep(prop, diff(cuentas@p))))   # rbinom da enteros; la matriz necesita numeric
cuentas <- drop0(cuentas)

# Misma profundidad en todos los nucleos de un tipo: log2(cuentas + 1) sin size factors.
cuentas@x <- log2(cuentas@x + 1)



# (3) RUIDO POR DONANTE x TIPO (igual que en 05)

grupos <- split(validos, paste(meta$donor[validos], meta$celltype[validos], sep = "|"))
grupos <- grupos[lengths(grupos) >= min_nucleos]

ruido <- do.call(rbind, lapply(names(grupos), function(g) {
  idx <- grupos[[g]]
  if (length(idx) > max_nucleos) idx <- sample(idx, max_nucleos)
  x <- as.matrix(cuentas[, idx])
  media <- rowMeans(x)
  data.frame(donor = meta$donor[idx[1]], celltype = meta$celltype[idx[1]],
             condition = meta$condition[idx[1]], nucleos = length(idx),
             cor_dist = median(1 - as.vector(cor(x, media)), na.rm = TRUE),
             euc_dist = median(sqrt(colSums((x - media)^2))),
             log10_umis_original = median(log10(total[idx])))
}))
for (v in covariables) ruido[[v]] <- meta[[v]][match(ruido$donor, meta$donor)]
ruido$condition <- relevel(factor(ruido$condition), ref = "Ctrl")

n_por_cond <- table(ruido$celltype, ruido$condition)
tipos <- rownames(n_por_cond)[apply(n_por_cond, 1, min) >= min_donantes]
ruido <- droplevels(ruido[ruido$celltype %in% tipos, ])
write.csv(ruido, file.path(outdir, "01_ruido_submuestreo.csv"), row.names = FALSE)

# ¿Queda dependencia de la profundidad original? (Spearman dentro de cada tipo)
dependencia <- do.call(rbind, lapply(split(ruido, ruido$celltype), function(d)
  data.frame(celltype = d$celltype[1],
             rho_cor_dist = cor(d$cor_dist, d$log10_umis_original, method = "spearman"),
             rho_euc_dist = cor(d$euc_dist, d$log10_umis_original, method = "spearman"))))
print(dependencia, digits = 2)
write.csv(dependencia, file.path(outdir, "02_dependencia_profundidad.csv"), row.names = FALSE)



# (4) MODELO MIXTO SIN COVARIABLE DE PROFUNDIDAD

metricas <- c("cor_dist", "euc_dist")
contrastes <- do.call(rbind, lapply(metricas, function(m) {
  f <- as.formula(paste(m, "~ celltype + celltype:condition",
                        paste(c("", covariables), collapse = " + "), "+ (1 | donor)"))
  aj <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = ruido)))
  cf <- coef(summary(aj))
  cf <- cf[grepl(":conditionAD$", rownames(cf)), , drop = FALSE]
  tipo <- sub("^celltype(.*):conditionAD$", "\\1", rownames(cf))
  de <- tapply(ruido[[m]], ruido$celltype, sd)[tipo]
  ic <- qt(0.975, cf[, "df"]) * cf[, "Std. Error"]
  data.frame(metrica = m, celltype = tipo, efecto = cf[, "Estimate"],
             ic_inf = cf[, "Estimate"] - ic, ic_sup = cf[, "Estimate"] + ic,
             efecto_de = cf[, "Estimate"] / de, p = cf[, "Pr(>|t|)"])
}))
contrastes$fdr <- ave(contrastes$p, contrastes$metrica, FUN = function(p) p.adjust(p, "BH"))
rownames(contrastes) <- NULL
print(contrastes, digits = 3)
write.csv(contrastes, file.path(outdir, "03_modelo_submuestreo.csv"), row.names = FALSE)



# (4b) MODELO CON LAS METRICAS ESTANDARIZADAS DENTRO DE CADA TIPO CELULAR
#      Cada tipo se submuestrea a una profundidad distinta (de ~800 a ~2000
#      UMIs), asi que euc_dist queda en una escala distinta en cada tipo y el
#      modelo conjunto, que supone la misma varianza residual en todos, infla
#      los intervalos de los tipos con poca variacion. Pasando cada metrica a
#      z dentro de su tipo (media 0, DE 1), el efecto sale directamente en DE
#      y las escalas son comparables. cor_dist apenas cambia; euc_dist se
#      interpreta con este modelo.

ruido_z <- ruido
for (m in metricas) ruido_z[[m]] <- ave(ruido[[m]], ruido$celltype, FUN = function(v) (v - mean(v)) / sd(v))
contrastes_z <- do.call(rbind, lapply(metricas, function(m) {
  f <- as.formula(paste(m, "~ celltype + celltype:condition",
                        paste(c("", covariables), collapse = " + "), "+ (1 | donor)"))
  aj <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = ruido_z)))
  cf <- coef(summary(aj))
  cf <- cf[grepl(":conditionAD$", rownames(cf)), , drop = FALSE]
  ic <- qt(0.975, cf[, "df"]) * cf[, "Std. Error"]
  data.frame(metrica = m, celltype = sub("^celltype(.*):conditionAD$", "\\1", rownames(cf)),
             efecto_de = cf[, "Estimate"], ic_inf_de = cf[, "Estimate"] - ic,
             ic_sup_de = cf[, "Estimate"] + ic, p = cf[, "Pr(>|t|)"])
}))
contrastes_z$fdr <- ave(contrastes_z$p, contrastes_z$metrica, FUN = function(p) p.adjust(p, "BH"))
rownames(contrastes_z) <- NULL
print(contrastes_z, digits = 3)
write.csv(contrastes_z, file.path(outdir, "05_modelo_submuestreo_z.csv"), row.names = FALSE)



# (5) COMPARACION CON EL MODELO DEL SCRIPT 05 (profundidad como covariable)

f05 <- file.path(proyecto, "results/05_ruido/Lau_32989152/03_modelo_mixto_AD_vs_Ctrl.csv")
if (file.exists(f05)) {
  antes <- read.csv(f05)
  comp <- merge(antes[, c("metrica", "celltype", "efecto_de", "p")],
                contrastes[, c("metrica", "celltype", "efecto_de", "p")],
                by = c("metrica", "celltype"), suffixes = c("_covariable", "_submuestreo"))
  print(comp, digits = 3)
  cat("Correlacion de los efectos (DE) entre los dos enfoques:",
      round(cor(comp$efecto_de_covariable, comp$efecto_de_submuestreo), 2), "\n")
  write.csv(comp, file.path(outdir, "04_comparacion_05.csv"), row.names = FALSE)
}



# (6) FIGURAS
#     a) cor_dist frente a la profundidad original, antes (script 05) y despues
#        del submuestreo, con una recta por tipo celular.
#     b) efecto de AD con las metricas estandarizadas (IC 95 %) y las zonas de
#        equivalencia de +-0.5 y +-1 DE.

library(ggplot2)
f05_ruido <- file.path(proyecto, "results/05_ruido/Lau_32989152/01_ruido_por_donante_tipo.csv")
if (file.exists(f05_ruido)) {
  antes <- read.csv(f05_ruido)
  rho_mediana <- function(d, x) median(sapply(split(d, d$celltype), function(g)
    cor(g[[x]], g$cor_dist, method = "spearman")))
  datos <- rbind(
    data.frame(panel = sprintf("Profundidad como covariable (rho = %.2f)", rho_mediana(antes, "log10_umis")),
               celltype = antes$celltype, x = antes$log10_umis, cor_dist = antes$cor_dist),
    data.frame(panel = sprintf("Profundidad igualada por submuestreo (rho = %.2f)", rho_mediana(ruido, "log10_umis_original")),
               celltype = ruido$celltype, x = ruido$log10_umis_original, cor_dist = ruido$cor_dist))
  datos$panel <- factor(datos$panel, levels = unique(datos$panel))
  g <- ggplot(datos, aes(x, cor_dist, colour = celltype)) +
    geom_point(size = 1.4, alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.6, formula = y ~ x) +
    facet_wrap(~ panel, scales = "free_y") +
    labs(x = "Profundidad original (log10 UMIs)", y = "cor_dist (ruido)", colour = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(outdir, "06_cor_dist_vs_profundidad.png"), g, width = 9, height = 4, dpi = 300, bg = "white")
}

g <- ggplot(contrastes_z, aes(efecto_de, celltype, colour = metrica)) +
  annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey92") +
  annotate("rect", xmin = -0.5, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "grey82") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_pointrange(aes(xmin = ic_inf_de, xmax = ic_sup_de), position = position_dodge(width = 0.5)) +
  scale_y_discrete(limits = rev) +
  scale_colour_manual(values = c(cor_dist = "#1f3a5f", euc_dist = "#c26a3d")) +
  labs(x = "Efecto de AD frente a control (DE dentro del tipo, IC 95 %)", y = NULL, colour = NULL) +
  theme_classic(base_size = 11)
ggsave(file.path(outdir, "07_efectos_submuestreo_z.png"), g, width = 8, height = 4, dpi = 300, bg = "white")

sessionInfo()
