# =============================================================================
# 09c_resumen_permutacion.R
# Alba Pintado
# Resume 09b: número de contrastes con FDR < 0,1 en cada permutación frente
# al observado con el ruido propio (results/.../scallop_propio).
# p = (1 + permutaciones con al menos tantos) / (1 + permutaciones)
# (Phipson y Smyth 2010, https://doi.org/10.2202/1544-6115.1585)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(ggplot2) })
# RUIDO_REFERENCIA=1: usa el ruido Scallop de referencia en vez del propio (08a)
referencia     <- Sys.getenv("RUIDO_REFERENCIA") == "1"
obs_dir  <- if (referencia) "scallop" else "scallop_propio"
perm_dir <- if (referencia) "scallop_perm_referencia" else "scallop_perm"
sal_dir  <- if (referencia) "permutacion_modelo_referencia" else "permutacion_modelo"
base <- path.expand("~/Documentos/proyectos/alzheimer_tn/results/05_ruido/Gazestani_NPH")
cuenta <- function(f) sum(read_csv(f, show_col_types = FALSE)$fdr < 0.1, na.rm = TRUE)
obs <- cuenta(file.path(base, obs_dir, "resumen_A_subpoblaciones.csv"))
fs <- list.files(file.path(base, perm_dir), "^resumen_A_subpoblaciones.csv$",
                 recursive = TRUE, full.names = TRUE)
nulo <- vapply(fs, cuenta, numeric(1))
p <- (1 + sum(nulo >= obs)) / (1 + length(nulo))
sal <- file.path(base, sal_dir); dir.create(sal, showWarnings = FALSE)
write_csv(data.frame(observado = obs, permutaciones = length(nulo), media_nulo = mean(nulo),
                     p95_nulo = quantile(nulo, 0.95), p = p), file.path(sal, "resumen.csv"))
cat("Observado:", obs, "| permutaciones:", length(nulo), "| media bajo el azar:", round(mean(nulo), 2),
    "| percentil 95:", quantile(nulo, 0.95), "| p =", signif(p, 3), "\n")
g <- ggplot(data.frame(n = nulo), aes(n)) + geom_bar(fill = "#C4B5FD") +
  geom_vline(xintercept = obs, colour = "#C026D3", linewidth = 1) +
  annotate("text", x = obs, y = Inf, vjust = 1.5, hjust = -0.1, colour = "#C026D3", size = 3,
           label = sprintf("observado = %d\np = %.3f", obs, p)) +
  labs(x = "Contrastes con FDR < 0,1 al barajar las condiciones entre donantes",
       y = "Permutaciones", caption = sprintf("%d permutaciones; beta ordenada por núcleo (modelo A)", length(nulo))) +
  theme_bw(base_size = 9)
ggsave(file.path(sal, "fig_permutacion_modelo.png"), g, width = 14, height = 8, units = "cm", dpi = 300)
