# =============================================================================
# 09d_permutacion_por_contraste.R
# Alba Pintado
# Con las 200 permutaciones de 09b (sin repetir nada): p de permutación de
# CADA contraste observado, comparando su |z| con
#   (a) el |z| del mismo contraste en las permutaciones, y
#   (b) el máximo |z| de todos los contrastes en cada permutación (corrige
#       por comparaciones múltiples; Westfall y Young 1993).
# p = (1 + permutaciones con |z| >= observado) / (1 + permutaciones)
# (Phipson y Smyth 2010, https://doi.org/10.2202/1544-6115.1585)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
# RUIDO_REFERENCIA=1: usa el ruido Scallop de referencia en vez del propio (08a)
referencia     <- Sys.getenv("RUIDO_REFERENCIA") == "1"
obs_dir  <- if (referencia) "scallop" else "scallop_propio"
perm_dir <- if (referencia) "scallop_perm_referencia" else "scallop_perm"
sal_dir  <- if (referencia) "permutacion_modelo_referencia" else "permutacion_modelo"
base <- path.expand("~/Documentos/proyectos/alzheimer_tn/results/05_ruido/Gazestani_NPH")
obs <- read_csv(file.path(base, obs_dir, "resumen_A_subpoblaciones.csv"), show_col_types = FALSE)
fs  <- list.files(file.path(base, perm_dir), "^resumen_A_subpoblaciones.csv$",
                  recursive = TRUE, full.names = TRUE)
perm <- bind_rows(lapply(fs, function(f) read_csv(f, show_col_types = FALSE) |>
                           mutate(perm = basename(dirname(f)))))
B <- n_distinct(perm$perm)
maxz <- perm |> group_by(perm) |> summarise(maxz = max(abs(z), na.rm = TRUE))
res <- obs |> rowwise() |> mutate(
  p_perm = {
    nz <- abs(perm$z[perm$tipo == tipo & perm$contraste == contraste & perm$subpoblacion == subpoblacion])
    (1 + sum(nz >= abs(z), na.rm = TRUE)) / (1 + length(nz))
  },
  p_perm_global = (1 + sum(maxz$maxz >= abs(z))) / (1 + B)) |> ungroup() |>
  mutate(fdr_perm = p.adjust(p_perm, "BH"))
sal <- file.path(base, sal_dir); dir.create(sal, showWarnings = FALSE)
write_csv(res, file.path(sal, "p_por_contraste.csv"))
cat("Permutaciones:", B, "\n\nContrastes con FDR < 0,1 en el modelo, y su p de permutación:\n")
print(res |> filter(fdr < 0.1) |>
        select(tipo, contraste, subpoblacion, estimate, z, fdr, p_perm, p_perm_global) |>
        mutate(across(where(is.numeric), \(x) signif(x, 3))), n = Inf, width = 200)
cat("\nContrastes con p de permutación < 0,05:", sum(res$p_perm < 0.05),
    "| esperados por azar:", round(0.05 * nrow(res), 1), "de", nrow(res), "\n")
cat("Contrastes con p global (máximo |z|) < 0,05:", sum(res$p_perm_global < 0.05), "\n")
cat("Mediana del máximo |z| bajo el azar:", round(median(maxz$maxz), 2),
    "| percentil 95:", round(quantile(maxz$maxz, 0.95), 2), "\n")
