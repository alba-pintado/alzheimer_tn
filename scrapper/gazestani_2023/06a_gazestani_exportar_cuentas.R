# =============================================================================
# 06a_gazestani_exportar_cuentas.R
# Gazestani et al. (2023), NPH: cuentas de los núcleos con ruido Scallop, para el UMAP
# =============================================================================
#
# Qué hace
#   Los .qs de NPH no traen UMAP (reducedDims vacío), así que hay que calcularlo.
#   Este script, para cada tipo celular:
#     (1) lee el .qs (un SingleCellExperiment, sin el paquete: piezas con attr())
#     (2) se queda con los núcleos que tienen ruido Scallop en las tablas de Maxi,
#         con hasta max_nucleos al azar (solo es para la figura)
#     (3) guarda la matriz dispersa de cuentas en binario (i, p, x) con los genes
#         y los núcleos, para que 06b_gazestani_umap.py la lea sin más paquetes.
#
# Se ejecuta con el R del entorno conda "qsconv" (tiene qs), como el script 01:
#   /home/vant/miniconda3/envs/qsconv/bin/Rscript scrapper/gazestani_2023/06a_gazestani_exportar_cuentas.R \
#     2>&1 | tee scrapper/gazestani_2023/logs/log_06a_exportar.txt
# Entrada
#   data/organized_data/human/brain/snRNA/NPH/<tipo>_data_arranged_updatedId_final_batches.qs
#   data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv
# Salida (data/ no se sube a GitHub)
#   data/maxi_2026-12-16/umap/cuentas/<tipo>/{i.bin, p.bin, x.bin, dim.txt, genes.txt, nucleos.txt}
# =============================================================================

library(Matrix)
set.seed(1234)

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
entrada  <- file.path(proyecto, "data/organized_data/human/brain/snRNA/NPH")
scallop  <- file.path(proyecto, "data/maxi_2026-12-16/05_scallop_noise")
salida   <- file.path(proyecto, "data/maxi_2026-12-16/umap/cuentas")
max_nucleos <- 120000

archivos <- list.files(entrada, pattern = "[.]qs$", full.names = TRUE)
tipos <- sub("_data_arranged.*$", "", basename(archivos))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) { archivos <- archivos[tipos %in% args]; tipos <- tipos[tipos %in% args] }

for (k in order(file.size(archivos))) {
  tipo <- tipos[k]
  dir_t <- file.path(salida, tipo)
  cat("\n====", tipo, format(Sys.time(), "%H:%M:%S"), "\n")
  if (file.exists(file.path(dir_t, "nucleos.txt"))) { cat("Ya exportado, se salta\n"); next }
  f_sc <- file.path(scallop, paste0(tipo, "_cells.csv"))
  if (!file.exists(f_sc)) { cat("Sin tabla de Scallop, se salta\n"); next }
  ids <- read.csv(f_sc, colClasses = c(cell_id = "character"))$cell_id

  obj <- qs::qread(archivos[k], nthreads = 1)
  nucleos <- attr(attr(obj, "colData"), "rownames")
  counts <- attr(attr(attr(obj, "assays"), "data"), "listData")$counts
  rm(obj); gc()
  if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
  colnames(counts) <- nucleos

  dentro <- which(nucleos %in% ids)
  cat(length(nucleos), "núcleos en el .qs;", length(ids), "con ruido;", length(dentro), "en común\n")
  if (!length(dentro)) { cat("Ningún núcleo en común, se salta\n"); next }
  if (length(dentro) > max_nucleos) dentro <- sort(sample(dentro, max_nucleos))
  counts <- counts[, dentro]
  gc()

  dir.create(dir_t, recursive = TRUE, showWarnings = FALSE)
  writeBin(as.integer(counts@i), file.path(dir_t, "i.bin"), size = 4)
  writeBin(as.integer(counts@p), file.path(dir_t, "p.bin"), size = 4)
  writeBin(as.numeric(counts@x), file.path(dir_t, "x.bin"), size = 4)
  writeLines(as.character(dim(counts)), file.path(dir_t, "dim.txt"))
  writeLines(rownames(counts), file.path(dir_t, "genes.txt"))
  writeLines(colnames(counts), file.path(dir_t, "nucleos.txt"))   # al final: marca de terminado
  cat("Exportados", ncol(counts), "núcleos x", nrow(counts), "genes\n")
  rm(counts); gc()
}
cat("\nHecho. Ahora: python3 scrapper/gazestani_2023/06b_gazestani_umap.py\n")
