# =============================================================================
# tema_tfm.R
# Estilo común de las figuras del TFM
# =============================================================================
#
# Lo cargan con source() las secciones de FIGURAS de los scripts de análisis
# (lau_2020/05-07, gazestani_2023/02-04). Define el tema, la paleta, los
# nombres en español y las funciones que dibujan las figuras que se repiten en
# varios scripts. Las figuras solo leen las tablas (CSV) que escribe cada
# análisis, así que se pueden rehacer sin repetirlo:
#   Rscript scrapper/figuras/solo_figuras.R <script de análisis>
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# (1) NOMBRES Y COLORES

tipos_tfm <- c("Astro", "Endo", "ExN", "InN", "MG", "Oligo", "OPC")
nombres_tipo <- c(Astro = "Astrocitos", Endo = "Endotelio", ExN = "N. excitadoras",
                  InN = "N. inhibidoras", MG = "Microglía", Oligo = "Oligodendrocitos",
                  OPC = "OPC")
# Okabe-Ito: se distingue con daltonismo
col_tipo <- c("Astrocitos" = "#E69F00", "Endotelio" = "#56B4E9", "N. excitadoras" = "#009E73",
              "N. inhibidoras" = "#0072B2", "Microglía" = "#D55E00", "Oligodendrocitos" = "#CC79A7",
              "OPC" = "#8C8C8C")
col_cond <- c("Control" = "#4A6FA5", "AD" = "#C0503A", "Aβ+" = "#E3A33B", "Aβ+Tau+" = "#C0503A")
col_metrica <- c("Distancia por correlación" = "#1B2A3A", "Distancia euclídea" = "#B5543C")
nombre_cond <- c(Ctrl = "Control", AD = "AD", Abeta = "Aβ+", AbetaTau = "Aβ+Tau+")

nombre_metrica <- function(m) factor(ifelse(m == "cor_dist", "Distancia por correlación", "Distancia euclídea"),
                                     levels = names(col_metrica))
nombre_contraste <- function(contraste) {
  dplyr::case_when(is.na(contraste) | contraste %in% c("AD", "AD-Ctrl") ~ "AD frente a control",
                   grepl("Tau", contraste) ~ "Aβ+Tau+ frente a control",
                   TRUE ~ "Aβ+ frente a control")
}
orden_contrastes <- c("AD frente a control", "Aβ+ frente a control", "Aβ+Tau+ frente a control")

# Añade a una tabla de resultados las columnas legibles que usan las figuras
preparar <- function(d, invertir_tipos = TRUE) {
  if (!"contraste" %in% names(d)) d$contraste <- NA_character_
  niv <- if (invertir_tipos) rev(nombres_tipo) else nombres_tipo
  d |> mutate(tipo = factor(nombres_tipo[as.character(celltype)], levels = niv),
              panel = factor(nombre_contraste(contraste), levels = orden_contrastes),
              across(any_of("metrica"), nombre_metrica))
}

# (2) TEMA Y GUARDADO

tema_tfm <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey93", colour = "grey60"),
        strip.text = element_text(face = "bold"),
        legend.position = "top", legend.title = element_blank(),
        plot.caption = element_text(colour = "grey35", size = 9, hjust = 0))

guardar_fig <- function(g, carpeta, nombre, ancho, alto) {
  ggsave(file.path(carpeta, nombre), g, width = ancho, height = alto, dpi = 300, bg = "white")
  cat("Figura guardada:", file.path(carpeta, nombre), "\n")
}

# (3) FIGURAS QUE SE REPITEN

# Ruido de cada donante por tipo celular y condición (una figura por métrica)
fig_por_tipo <- function(ruido, m, carpeta, nombre) {
  d <- preparar(ruido, invertir_tipos = FALSE) |>
    mutate(cond = factor(nombre_cond[as.character(condition)], levels = names(col_cond)))
  g <- ggplot(d, aes(tipo, .data[[m]], colour = cond)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(0.85), width = 0.7) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.85), size = 1.3, alpha = 0.85) +
    scale_colour_manual(values = col_cond, drop = TRUE) +
    labs(x = NULL, y = as.character(nombre_metrica(m)), caption = "Cada punto es un donante.") +
    tema_tfm
  guardar_fig(g, carpeta, nombre, 10, 4.5)
}

# Efecto por tipo celular con su intervalo (IC 95 % o el que se indique)
fig_efectos <- function(d, carpeta, nombre, inf = "ic_inf_de", sup = "ic_sup_de",
                        xlab = "Efecto frente a control (DE dentro del tipo, IC 95 %)",
                        pie = NULL, bandas = FALSE) {
  d <- preparar(d)
  g <- ggplot(d, aes(efecto_de, tipo, colour = metrica))
  if (bandas) g <- g +
    annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#E3EAF0") +
    annotate("rect", xmin = -0.5, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#C6D4E0")
  g <- g + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_pointrange(aes(xmin = .data[[inf]], xmax = .data[[sup]],
                        group = factor(metrica, levels = rev(levels(metrica)))),
                    position = position_dodge(width = 0.55), size = 0.35) +
    facet_wrap(~ panel, nrow = 1, drop = TRUE) +
    scale_colour_manual(values = col_metrica) +
    labs(x = xlab, y = NULL, caption = pie) + tema_tfm
  guardar_fig(g, carpeta, nombre, max(8, 3.6 * nlevels(droplevels(d$panel)) + 2), 4.6)
}

# Ruido frente a la profundidad: antes (y, si se da, después) de igualarla
fig_profundidad <- function(antes, carpeta, nombre, despues = NULL) {
  rho <- function(d, x) median(sapply(split(d, d$celltype), function(g)
    cor(g$cor_dist, g[[x]], method = "spearman")))
  datos <- data.frame(fase = sprintf("Cuentas originales (ρ = %.2f)", rho(antes, "log10_umis")),
                      celltype = antes$celltype, x = antes$log10_umis, cor_dist = antes$cor_dist)
  if (!is.null(despues)) datos <- rbind(datos, data.frame(
    fase = sprintf("Profundidad igualada (ρ = %.2f)", rho(despues, "log10_umis_original")),
    celltype = despues$celltype, x = despues$log10_umis_original, cor_dist = despues$cor_dist))
  datos <- preparar(datos, invertir_tipos = FALSE) |> mutate(fase = factor(fase, levels = unique(fase)))
  g <- ggplot(datos, aes(x, cor_dist, colour = tipo)) +
    geom_point(size = 1.7, alpha = 0.85) +
    facet_wrap(~ fase, scales = "free_y") +
    scale_colour_manual(values = col_tipo) +
    labs(x = "Profundidad del grupo (log10 UMIs, mediana de las cuentas originales)",
         y = "Distancia por correlación",
         caption = "Cada punto es un donante × tipo celular. ρ: mediana entre tipos de la correlación de Spearman.") +
    tema_tfm + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 3)))
  guardar_fig(g, carpeta, nombre, if (is.null(despues)) 7.5 else 10, 5)
}

# Efecto al quitar cada donante
fig_sin_uno <- function(d, carpeta, nombre) {
  d <- preparar(d)
  g <- ggplot(d, aes(efecto_de, tipo)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_point(colour = "grey55", alpha = 0.45, size = 1.1) +
    geom_point(aes(x = efecto_de_todos), colour = "#B5543C", size = 2.8, shape = 18) +
    facet_grid(metrica ~ panel) +
    labs(x = "Efecto frente a control (DE) quitando un donante cada vez", y = NULL,
         caption = "Gris: un ajuste por cada donante quitado. Rombo: todos los donantes.") +
    tema_tfm
  guardar_fig(g, carpeta, nombre, max(8, 3.6 * nlevels(droplevels(d$panel)) + 2.5), 6.5)
}

# Efectos con y sin decontX
fig_decontx <- function(comp, carpeta, nombre) {
  d <- preparar(comp, invertir_tipos = FALSE)
  r <- cor(d$efecto_de_con_decontx, d$efecto_de_sin_decontx)
  lim <- range(c(d$efecto_de_con_decontx, d$efecto_de_sin_decontx)) * 1.1
  g <- ggplot(d, aes(efecto_de_con_decontx, efecto_de_sin_decontx, colour = tipo)) +
    geom_hline(yintercept = 0, colour = "grey88") + geom_vline(xintercept = 0, colour = "grey88") +
    geom_abline(linetype = "dashed", colour = "grey55") +
    geom_point(size = 3) +
    facet_wrap(~ metrica) + coord_equal(xlim = lim, ylim = lim) +
    scale_colour_manual(values = col_tipo) +
    labs(x = "Efecto de AD con decontX (DE)", y = "Efecto de AD sin decontX (DE)",
         caption = sprintf("Cada punto es un tipo celular. r = %.2f entre los efectos de las dos versiones.", r)) +
    tema_tfm + guides(colour = guide_legend(nrow = 1))
  guardar_fig(g, carpeta, nombre, 9, 5)
}
