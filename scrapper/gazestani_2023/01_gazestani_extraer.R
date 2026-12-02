# Gazestani et al. 2023: extraer y submuestrear los objetos .qs

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Los .qs de NPH (un SingleCellExperiment por tipo celular, ~958.000 nucleos
# en total) solo se pueden leer con el paquete qs, que ya no compila en R 4.6.
# Este script se ejecuta con el R del entorno conda "qsconv" (R 4.4.3), que si
# tiene qs pero no SingleCellExperiment: las piezas del objeto se sacan con
# attr(). Para cada tipo celular:
#   (1) lee el .qs
#   (2) extrae la matriz de cuentas (dispersa) y los metadatos (data.frame)
#   (3) se queda con hasta 500 nucleos por donante, al azar
#   (4) guarda una lista simple (counts, meta) en .rds, legible por cualquier R
# El analisis de ruido usa como mucho 500 nucleos por donante x tipo (igual que
# en Lau), asi que el submuestreo no cambia el resultado y reduce la memoria.

# Ejecutar desde la raiz del proyecto con el R de qsconv:
#   /home/vant/miniconda3/envs/qsconv/bin/Rscript scrapper/gazestani_2023/01_gazestani_extraer.R \
#     > scrapper/gazestani_2023/logs/log_01_gazestani_extraer.txt 2>&1

# Datos: Gazestani et al. 2023, Cell 186:4438, doi:10.1016/j.cell.2023.08.005;
#   https://braincelldata.org/resource



# (0) PREPARACION

library(Matrix)      # matrices dispersas (paquete base recomendado de R)
set.seed(1234)

proyecto  <- "~/Documentos/proyectos/alzheimer_tn"
entrada   <- file.path(proyecto, "data/organized_data/human/brain/snRNA/NPH")
salida    <- file.path(proyecto, "results/objects/gazestani_2023")
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
max_por_donante <- 500

archivos <- list.files(entrada, pattern = "\\.qs$", full.names = TRUE)
tipos <- sub("_data_arranged.*$", "", basename(archivos))
print(data.frame(tipo = tipos, MB = round(file.size(archivos) / 1e6)))



# (1)-(4) TIPO A TIPO (de menor a mayor, para ver pronto si algo falla)

resumen <- data.frame()
for (k in order(file.size(archivos))) {
  tipo <- tipos[k]
  cat("\n====", tipo, "\n")
  # Si ya se extrajo en una ejecucion anterior, no se repite (los tipos grandes
  # pueden agotar la memoria y obligar a relanzar el script).
  if (file.exists(file.path(salida, paste0(tipo, ".rds")))) {
    cat("Ya extraido, se salta\n")
    next
  }
  obj <- qs::qread(archivos[k], nthreads = 1)

  # (2) Piezas del SingleCellExperiment sin el paquete:
  #     colData -> attr "listData" y "rownames"; assays -> attr "data" -> "listData".
  cd <- attr(obj, "colData")
  meta <- as.data.frame(attr(cd, "listData"), stringsAsFactors = FALSE)
  rownames(meta) <- attr(cd, "rownames")
  matrices <- attr(attr(attr(obj, "assays"), "data"), "listData")
  cat("Matrices:", names(matrices), "\n")
  nombre <- if ("counts" %in% names(matrices)) "counts" else names(matrices)[1]
  counts <- matrices[[nombre]]
  rm(obj, matrices, cd)
  gc()
  if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
  cat("Usando", nombre, ":", class(counts)[1], nrow(counts), "genes x", ncol(counts), "nucleos\n")
  stopifnot(ncol(counts) == nrow(meta))

  # Donante y condicion. No todos los tipos tienen las mismas columnas:
  #   donante   -> "anno_batch" ("NPH_1020"), en todos los tipos
  #   condicion -> "status" ("Ctrl", "Abeta", "AbetaTau"); si falta, se saca
  #                de "dataset2" ("Abeta_1008"), como en la microglia.
  if (!"anno_batch" %in% names(meta)) stop("Falta la columna anno_batch en ", tipo)
  meta$donor <- as.character(meta$anno_batch)
  if ("status" %in% names(meta)) {
    meta$condition <- as.character(meta$status)
  } else if ("dataset2" %in% names(meta)) {
    meta$condition <- sub("_[^_]*$", "", as.character(meta$dataset2))
  } else {
    print(colnames(meta))
    stop("No se encuentra la condicion en ", tipo)
  }
  stopifnot(all(meta$condition %in% c("Ctrl", "Abeta", "AbetaTau")))
  # Cada donante tiene una sola condicion.
  stopifnot(all(tapply(meta$condition, meta$donor, function(x) length(unique(x))) == 1))
  meta$celltype <- tipo

  # (3) Hasta 500 nucleos por donante.
  por_donante <- split(seq_len(ncol(counts)), meta$donor)
  idx <- sort(unlist(lapply(por_donante, function(i) if (length(i) > max_por_donante) sample(i, max_por_donante) else i)))
  counts <- counts[, idx]
  meta <- meta[idx, ]
  meta$sum <- colSums(counts)
  meta$detected <- diff(counts@p)      # genes con cuentas > 0 en cada nucleo

  # (4) Guardar como lista simple.
  saveRDS(list(counts = counts, meta = meta), file.path(salida, paste0(tipo, ".rds")))
  resumen <- rbind(resumen, data.frame(tipo = tipo, nucleos_originales = sum(lengths(por_donante)),
                                       nucleos_guardados = ncol(counts), donantes = length(por_donante)))
  print(table(meta$condition))
  rm(counts, meta)
  gc()
}

# El resumen se añade al de ejecuciones anteriores (si las hubo).
f_resumen <- file.path(salida, "00_resumen_extraccion.csv")
if (file.exists(f_resumen)) resumen <- rbind(read.csv(f_resumen), resumen)
print(resumen)
write.csv(resumen, f_resumen, row.names = FALSE)
sessionInfo()
