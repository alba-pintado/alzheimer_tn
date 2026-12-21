# =============================================================================
# solo_figuras.R
# Rehace las figuras de un script de análisis sin repetir el análisis
# =============================================================================
#
# Cada script de análisis tiene al final una sección delimitada por
#   # ==== FIGURAS ====   y   # ==== FIN FIGURAS ====
# que solo lee las tablas (CSV) que el propio script ha escrito. Este script
# toma las rutas del principio del script de análisis (proyecto, outdir...) y
# ejecuta solo esa sección.
#
# Uso
#   Rscript scrapper/figuras/solo_figuras.R scrapper/lau_2020/05_lau_ruido_modelo_mixto.R
#   Rscript scrapper/figuras/solo_figuras.R todos      # todos los scripts, en orden
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
raiz <- "~/Documentos/proyectos/alzheimer_tn"
todos <- c("scrapper/lau_2020/05_lau_ruido_modelo_mixto.R",
           "scrapper/lau_2020/06_lau_ruido_submuestreo.R",
           "scrapper/lau_2020/07_lau_ruido_sin_decontx.R",
           "scrapper/gazestani_2023/02_gazestani_ruido_modelo_mixto.R",
           "scrapper/gazestani_2023/03_gazestani_ruido_submuestreo.R",
           "scrapper/gazestani_2023/04_gazestani_ruido_scallop.R",
           "scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R")
if (!length(args)) stop("Indica un script de análisis o 'todos'.")
scripts <- if (identical(args, "todos")) file.path(raiz, todos) else args

for (s in scripts) {
  cat("\n=====", basename(s), "=====\n")
  lineas <- readLines(s, encoding = "UTF-8")
  ini <- grep("^# ==== FIGURAS ====", lineas)
  fin <- grep("^# ==== FIN FIGURAS ====", lineas)
  if (length(ini) != 1 || length(fin) != 1 || fin < ini) {
    cat("Sin sección de figuras delimitada; se salta.\n"); next
  }
  rutas <- grep("^(proyecto|entrada|outdir|outbase) +<-", lineas[1:(ini - 1)], value = TRUE)
  entorno <- new.env()
  eval(parse(text = c(rutas, lineas[(ini + 1):(fin - 1)]), encoding = "UTF-8"), envir = entorno)
}
