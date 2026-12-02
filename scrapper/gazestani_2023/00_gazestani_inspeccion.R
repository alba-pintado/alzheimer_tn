# Gazestani et al. 2023: inspeccion de los objetos .qs antes del analisis

# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Master en Bioinformatica y Ciencia de Datos (ISCIII)

# Abre UN tipo celular (microglia, el archivo mas pequeno) y muestra que tipo
# de objeto es, que matrices tiene y como se llaman las columnas de
# metadatos (donante, condicion, edad, sexo...). Con esta salida se escribe
# el script de ruido de Gazestani sin adivinar nombres. No guarda nada.

# Ejecutar desde la raiz del proyecto:
#   Rscript scrapper/gazestani_2023/00_gazestani_inspeccion.R > log_00_gazestani.txt 2>&1

# Datos: Gazestani et al. 2023, Cell 186:4438, doi:10.1016/j.cell.2023.08.005;
#   https://braincelldata.org/resource



# (0) BUSCAR LA CARPETA NPH

proyecto <- "~/Documentos/proyectos/alzheimer_tn"
nph <- list.dirs(path.expand(proyecto), recursive = TRUE)
nph <- nph[basename(nph) == "NPH"]
print(nph)
stopifnot(length(nph) >= 1)
nph <- nph[1]
archivos <- list.files(nph, pattern = "\\.qs$", full.names = TRUE)
print(data.frame(archivo = basename(archivos), MB = round(file.size(archivos) / 1e6)))



# (1) ABRIR LA MICROGLIA

mg <- archivos[grepl("^MG_", basename(archivos))][1]   # se busca por el nombre, no por la ruta
print(mg)
obj <- qs::qread(mg)
print(class(obj))



# (2) MATRICES Y METADATOS
#     Es un SingleCellExperiment, pero el entorno qsconv no tiene instalado
#     ese paquete. Un SingleCellExperiment guarda sus piezas como atributos,
#     asi que se sacan con attr() sin necesidad del paquete:
#       colData -> attr "listData" (lista de columnas) y "rownames"
#       assays  -> attr "data" -> attr "listData" (lista de matrices)

cd <- attr(obj, "colData")
meta <- as.data.frame(attr(cd, "listData"), stringsAsFactors = FALSE)
rownames(meta) <- attr(cd, "rownames")
print(dim(meta))                                  # nucleos x columnas

matrices <- attr(attr(attr(obj, "assays"), "data"), "listData")
print(names(matrices))                            # counts, logcounts...
for (m in names(matrices)) {
  x <- matrices[[m]]
  cat(m, ":", class(x)[1], "\n")
  # Matriz dispersa (dgCMatrix): dimensiones y nombres van en "Dim" y "Dimnames".
  print(if (!is.null(attr(x, "Dim"))) attr(x, "Dim") else dim(x))
}
x <- matrices[[1]]
nombres <- if (!is.null(attr(x, "Dimnames"))) attr(x, "Dimnames") else dimnames(x)
print(head(nombres[[1]]))                         # genes: simbolos o Ensembl
print(head(nombres[[2]]))                         # nucleos



# (3) COLUMNAS DE METADATOS
#     Columnas con pocos valores distintos (donante, condicion, sexo...):
#     se muestran todos sus valores. El resto, solo un resumen.

if (!is.null(meta)) {
  print(colnames(meta))
  for (v in colnames(meta)) {
    n <- length(unique(meta[[v]]))
    cat("\n====", v, "(", class(meta[[v]])[1], ",", n, "valores distintos )\n")
    if (n <= 60) print(table(meta[[v]], useNA = "ifany")) else print(summary(meta[[v]]))
  }
}

sessionInfo()
