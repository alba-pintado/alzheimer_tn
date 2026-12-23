# =============================================================================
# 07a_lau_exportar_scallop.R
# Alba Pintado
#
# Exporta los núcleos de Lau 2020 que entrarán en el análisis de ruido
# Scallop por subpoblación (paso 07b, en Python).
#
# Diseño (el mismo que el análisis de Scallop de Gazestani):
#   - Cuentas corregidas por decontX (si existen; si no, las cuentas crudas).
#   - Submuestreo de hasta N núcleos por donante y tipo celular, para que
#     ningún donante domine el grafo y para que Scallop sea abordable.
#
# Entrada : results/objects/lau_2020/lau_sce_final.rds
# Salida  : data/lau_scallop/entrada/{cuentas.mtx, genes.csv, obs.csv}
#
# Referencias:
#   Ibañez-Solé O et al. 2022. Lack of evidence for increased transcriptional
#     noise in aged tissues. eLife 11:e80380. https://doi.org/10.7554/eLife.80380
#   Kubinec R. 2023. Ordered beta regression. Political Analysis 31(4).
#     https://doi.org/10.1017/pan.2022.20
#   Brooks ME et al. 2017. glmmTMB. The R Journal 9(2):378-400.
#     https://doi.org/10.32614/RJ-2017-066
#   emmeans: https://cran.r-project.org/package=emmeans
#   Benjamini Y, Hochberg Y. 1995. J R Stat Soc B 57:289-300.
#   OSCA: https://bioconductor.org/books/release/OSCA/
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
})

set.seed(1234)
raiz    <- path.expand("~/Documentos/proyectos/alzheimer_tn")
entrada <- file.path(raiz, "results/objects/lau_2020/lau_sce_final.rds")
salida  <- file.path(raiz, "data/lau_scallop/entrada")
dir.create(salida, recursive = TRUE, showWarnings = FALSE)

max_por_donante_tipo <- 300   # núcleos por donante x tipo celular
min_por_donante_tipo <- 30    # grupos más pequeños se descartan

# -----------------------------------------------------------------------------
# (1) Objeto y nombres de columnas
# -----------------------------------------------------------------------------
sce <- readRDS(entrada)
cat("Dimensiones:", dim(sce), "\n")
cat("Assays:", assayNames(sce), "\n")
cat("Columnas de colData:\n"); print(colnames(colData(sce)))

# Columnas de colData que usa el análisis. Si alguna se llama distinto en tu
# objeto, cambia SOLO el valor de la derecha.
assay_usar <- if ("decontXcounts" %in% assayNames(sce)) "decontXcounts" else "counts"
cat("Cuentas usadas:", assay_usar, "\n")

# El objeto final no guarda sexo, edad ni IPM: se toman, por donante, del
# objeto original de Lau. La columna de donante del original se busca por
# contenido (la que contiene los mismos identificadores que sce$donante).
original <- as.data.frame(colData(readRDS(
  file.path(raiz, "data/raw/Lau_32989152/Lau2020_sce.rds"))))
cat("Columnas del objeto original:\n"); print(colnames(original))
col_donante <- names(original)[sapply(original, function(x)
  all(unique(as.character(sce$donante)) %in% as.character(x)))][1]
if (is.na(col_donante)) stop("No encuentro en el original una columna con los donantes de sce$donante")
buscar <- function(patron) {
  n <- grep(patron, names(original), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(n)) stop("No encuentro la columna '", patron, "' en el original; mira la lista de arriba")
  n
}
covs <- c(sexo = buscar("^sex|^gender|^sexo"), edad = buscar("^age|^edad"),
          pmi = buscar("pmi|post.?mortem"))
cat("Donante:", col_donante, "| covariables:", paste(names(covs), covs, sep = "=", collapse = ", "), "\n")
por_donante <- unique(original[, c(col_donante, covs)])
names(por_donante) <- c("donante", names(covs))
stopifnot(!any(duplicated(por_donante$donante)))
print(por_donante)

# -----------------------------------------------------------------------------
# (2) Submuestreo por donante x tipo celular
# -----------------------------------------------------------------------------
obs <- data.frame(cell_id   = colnames(sce),
                  donante   = as.character(sce$donante),
                  condicion = as.character(sce$diag),
                  tipo      = as.character(sce$celltype),
                  lecturas  = Matrix::colSums(assay(sce, assay_usar)),
                  stringsAsFactors = FALSE)
obs <- merge(obs, por_donante, by = "donante", all.x = TRUE, sort = FALSE)
obs <- obs[match(colnames(sce), obs$cell_id), ]
stopifnot(!anyNA(obs$edad))

grupos <- split(seq_len(nrow(obs)), paste(obs$donante, obs$tipo, sep = "|"))
grupos <- grupos[lengths(grupos) >= min_por_donante_tipo]
elegidos <- sort(unlist(lapply(grupos, function(i)
  if (length(i) > max_por_donante_tipo) sample(i, max_por_donante_tipo) else i)))

obs <- obs[elegidos, ]
cat("Núcleos exportados:", nrow(obs), "\n")
print(table(obs$tipo, obs$condicion))

# -----------------------------------------------------------------------------
# (3) Escritura
# -----------------------------------------------------------------------------
cuentas <- as(assay(sce, assay_usar)[, elegidos], "CsparseMatrix")
# El objeto final solo tiene IDs de Ensembl: los símbolos se toman del
# rowData del objeto original (sin ellos, los genes mitocondriales no se
# reconocen y no se pueden excluir en 07b).
rd <- as.data.frame(rowData(readRDS(file.path(raiz, "data/raw/Lau_32989152/Lau2020_sce.rds"))))
cat("Columnas de rowData del original:", colnames(rd), "\n")
col_sim <- names(rd)[sapply(rd, function(x) is.character(x) && any(x %in% c("MT-CO3", "GFAP", "SNAP25")))][1]
if (is.na(col_sim)) stop("No encuentro una columna de símbolos en el rowData del original")
cat("Símbolos tomados de la columna:", col_sim, "\n")
simbolo <- rd[[col_sim]][match(rownames(sce), rownames(rd))]
cat("Genes con símbolo:", sum(!is.na(simbolo)), "de", nrow(sce), "\n")
simbolo[is.na(simbolo) | simbolo == ""] <- rownames(sce)[is.na(simbolo) | simbolo == ""]

writeMM(cuentas, file.path(salida, "cuentas.mtx"))      # genes x núcleos
write.csv(data.frame(id = rownames(sce), simbolo = simbolo),
          file.path(salida, "genes.csv"), row.names = FALSE)
write.csv(obs, file.path(salida, "obs.csv"), row.names = FALSE)

cat("Escrito en", salida, "\n")
sessionInfo()
