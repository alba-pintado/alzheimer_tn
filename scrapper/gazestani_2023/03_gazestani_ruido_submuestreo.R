# Gazestani et al. 2023: ruido con la profundidad igualada por submuestreo

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Mismo analisis que scrapper/lau_2020/06_lau_ruido_submuestreo.R, adaptado a
# Gazestani (Ctrl, Abeta y AbetaTau). En cada tipo celular las cuentas de cada
# nucleo se submuestrean (binomial) hasta el percentil 20 de UMIs de ese tipo
# y los nucleos por debajo se descartan; despues se mide el ruido como en
# 02_gazestani_ruido_modelo_mixto.R y se ajusta el modelo mixto sin la
# profundidad como covariable.

#   (1) HVGs (igual que en 02)
#   (2) Submuestreo de cuentas por tipo celular
#   (3) Ruido por donante x tipo
#   (4) Modelo mixto sin covariable de profundidad
#   (4b) El mismo modelo con cada metrica estandarizada dentro del tipo celular
#   (5) Comparacion con el modelo del script 02
#   (6) Figuras

# Ejecutar desde la carpeta del proyecto:
#   Rscript scrapper/gazestani_2023/03_gazestani_ruido_submuestreo.R > scrapper/gazestani_2023/logs/log_03_submuestreo.txt 2>&1

# Fuentes:
#   Libro de scrapper: https://bioconductor.org/books/release/scrapbook/
#   OSCA, cap. "Normalization" (downsampling): https://bioconductor.org/books/release/OSCA.basic/normalization.html
#   Ibanez-Sole et al. 2022, eLife 11:e80380 (efecto de la profundidad en las metricas de ruido)



# (0) PREPARACION

library(Matrix)
library(lmerTest)

set.seed(1234)
nthreads <- 2

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
entrada  <- file.path(proyecto, "results/objects/gazestani_2023")
outdir   <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/submuestreo")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

n_hvg        <- 3000
max_nucleos  <- 500
min_nucleos  <- 20
min_donantes <- 3
percentil    <- 0.2
condiciones  <- c("Ctrl", "Abeta", "AbetaTau")

partes <- lapply(list.files(entrada, pattern = "\\.rds$", full.names = TRUE), readRDS)
genes <- Reduce(intersect, lapply(partes, function(p) rownames(p$counts)))
cuentas <- do.call(cbind, lapply(partes, function(p) p$counts[genes, ]))
cuentas <- as(cuentas, "CsparseMatrix")
columnas <- Reduce(intersect, lapply(partes, function(p) colnames(p$meta)))
meta <- do.call(rbind, lapply(partes, function(p) p$meta[, columnas]))
rm(partes)
gc()
meta$condition <- factor(meta$condition, levels = condiciones)
covariables <- intersect(c("age", "sex"), tolower(colnames(meta)))
for (v in covariables) meta[[v]] <- meta[[which(tolower(colnames(meta)) == v)[1]]]
total <- meta$sum



# (1) HVGs: los mismos que en 02

lc <- cuentas
lc@x <- log2(lc@x / rep(total / mean(total), diff(lc@p)) + 1)
var_genes <- scrapper::modelGeneVariances(lc, block = meta$donor,
                                          use.min.width = TRUE, num.threads = nthreads)$statistics
hvgs <- scrapper::chooseHighlyVariableGenes(var_genes$residuals, top = n_hvg)
rm(lc, var_genes)
gc()
cuentas <- cuentas[hvgs, , drop = FALSE]



# (2) SUBMUESTREO POR TIPO CELULAR

objetivo <- tapply(total, meta$celltype, quantile, probs = percentil)
print(round(objetivo))
meta$objetivo <- objetivo[as.character(meta$celltype)]
validos <- which(total >= meta$objetivo)
cat("Nucleos que se quedan:", length(validos), "de", nrow(meta), "\n")

prop <- rep(0, ncol(cuentas))
prop[validos] <- meta$objetivo[validos] / total[validos]
cuentas@x <- as.numeric(rbinom(length(cuentas@x), size = as.integer(round(cuentas@x)),
                               prob = rep(prop, diff(cuentas@p))))   # rbinom da enteros; la matriz necesita numeric
cuentas <- drop0(cuentas)
cuentas@x <- log2(cuentas@x + 1)



# (3) RUIDO POR DONANTE x TIPO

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
ruido$condition <- factor(ruido$condition, levels = condiciones)

n_por_cond <- table(ruido$celltype, ruido$condition)
print(n_por_cond)
tipos <- rownames(n_por_cond)[apply(n_por_cond, 1, min) >= min_donantes]
ruido <- droplevels(ruido[ruido$celltype %in% tipos, ])
ruido$celltype <- factor(ruido$celltype)
write.csv(ruido, file.path(outdir, "01_ruido_submuestreo.csv"), row.names = FALSE)

dependencia <- do.call(rbind, lapply(split(ruido, ruido$celltype), function(d)
  data.frame(celltype = d$celltype[1],
             rho_cor_dist = cor(d$cor_dist, d$log10_umis_original, method = "spearman"),
             rho_euc_dist = cor(d$euc_dist, d$log10_umis_original, method = "spearman"))))
print(dependencia, digits = 2)
write.csv(dependencia, file.path(outdir, "02_dependencia_profundidad.csv"), row.names = FALSE)



# (4) MODELO MIXTO SIN COVARIABLE DE PROFUNDIDAD (y 4b, estandarizado)
#     Dos coeficientes por tipo: Abeta - Ctrl y AbetaTau - Ctrl.

metricas <- c("cor_dist", "euc_dist")
modelo <- function(datos, estandarizado) {
  out <- do.call(rbind, lapply(metricas, function(m) {
    f <- as.formula(paste(m, "~ celltype + celltype:condition",
                          paste(c("", covariables), collapse = " + "), "+ (1 | donor)"))
    aj <- suppressMessages(suppressWarnings(lmerTest::lmer(f, data = datos)))
    cf <- coef(summary(aj))
    cf <- cf[grepl(":condition", rownames(cf)), , drop = FALSE]
    tipo <- sub("^celltype(.*):condition.*$", "\\1", rownames(cf))
    de <- if (estandarizado) 1 else tapply(datos[[m]], datos$celltype, sd)[tipo]
    ic <- qt(0.975, cf[, "df"]) * cf[, "Std. Error"]
    data.frame(metrica = m, contraste = paste0(sub("^.*:condition", "", rownames(cf)), "-Ctrl"),
               celltype = tipo, efecto_de = cf[, "Estimate"] / de,
               ic_inf_de = (cf[, "Estimate"] - ic) / de, ic_sup_de = (cf[, "Estimate"] + ic) / de,
               p = cf[, "Pr(>|t|)"])
  }))
  out$fdr <- ave(out$p, out$metrica, out$contraste, FUN = function(p) p.adjust(p, "BH"))
  rownames(out) <- NULL
  out
}

contrastes <- modelo(ruido, FALSE)
print(contrastes, digits = 3)
write.csv(contrastes, file.path(outdir, "03_modelo_submuestreo.csv"), row.names = FALSE)

ruido_z <- ruido
for (m in metricas) ruido_z[[m]] <- ave(ruido[[m]], ruido$celltype, FUN = function(v) (v - mean(v)) / sd(v))
contrastes_z <- modelo(ruido_z, TRUE)
print(contrastes_z, digits = 3)
write.csv(contrastes_z, file.path(outdir, "05_modelo_submuestreo_z.csv"), row.names = FALSE)



# (5) COMPARACION CON EL MODELO DEL SCRIPT 02 (profundidad como covariable)

f02 <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/03_modelo_mixto_vs_Ctrl.csv")
if (file.exists(f02)) {
  antes <- read.csv(f02)
  comp <- merge(antes[, c("metrica", "contraste", "celltype", "efecto_de", "p")],
                contrastes_z[, c("metrica", "contraste", "celltype", "efecto_de", "p")],
                by = c("metrica", "contraste", "celltype"), suffixes = c("_covariable", "_submuestreo"))
  print(comp, digits = 3)
  cat("Correlacion de los efectos (DE) entre los dos enfoques:",
      round(cor(comp$efecto_de_covariable, comp$efecto_de_submuestreo), 2), "\n")
  write.csv(comp, file.path(outdir, "04_comparacion_02.csv"), row.names = FALSE)
}



# (6) FIGURAS (como en el script 06 de Lau)

library(ggplot2)
f02_ruido <- file.path(proyecto, "results/05_ruido/Gazestani_NPH/01_ruido_por_donante_tipo.csv")
if (file.exists(f02_ruido)) {
  antes <- read.csv(f02_ruido)
  antes <- antes[antes$celltype %in% levels(ruido$celltype), ]
  rho_mediana <- function(d, x) median(sapply(split(d, d$celltype), function(g)
    cor(g[[x]], g$cor_dist, method = "spearman")))
  datos <- rbind(
    data.frame(panel = sprintf("Profundidad como covariable (rho = %.2f)", rho_mediana(antes, "log10_umis")),
               celltype = antes$celltype, x = antes$log10_umis, cor_dist = antes$cor_dist),
    data.frame(panel = sprintf("Profundidad igualada por submuestreo (rho = %.2f)", rho_mediana(ruido, "log10_umis_original")),
               celltype = ruido$celltype, x = ruido$log10_umis_original, cor_dist = ruido$cor_dist))
  datos$panel <- factor(datos$panel, levels = unique(datos$panel))
  g <- ggplot(datos, aes(x, cor_dist, colour = celltype)) +
    geom_point(size = 1.2, alpha = 0.7) +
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
  facet_wrap(~ contraste) +
  scale_y_discrete(limits = rev) +
  scale_colour_manual(values = c(cor_dist = "#1f3a5f", euc_dist = "#c26a3d")) +
  labs(x = "Efecto frente a control (DE dentro del tipo, IC 95 %)", y = NULL, colour = NULL) +
  theme_classic(base_size = 11)
ggsave(file.path(outdir, "07_efectos_submuestreo_z.png"), g, width = 9, height = 4, dpi = 300, bg = "white")

sessionInfo()
