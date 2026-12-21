#!/usr/bin/env python
# =============================================================================
# 06b_gazestani_umap.py
# Gazestani et al. (2023), NPH: UMAP de los núcleos con ruido Scallop
# =============================================================================
#
# Qué hace
#   Lee las cuentas que exporta 06a_gazestani_exportar_cuentas.R y calcula el
#   UMAP con los mismos pasos que el grafo de Scallop del paso 05 del pipeline
#   de referencia (scripts/python/05_scallop_noise.py de alba_tfm):
#     genes con >= 10 UMIs en >= 5 núcleos, sin genes mitocondriales,
#     ribosómicos ni de hemoglobina; normalización a 10.000 y log1p; 5.000
#     genes variables por donante; PCA de 50 componentes; Harmony por donante;
#     15 vecinos; UMAP (semilla 1234).
#   (a) Un UMAP por tipo celular (hasta 120.000 núcleos al azar, solo para la figura).
#   (b) Un UMAP general con hasta --por-tipo núcleos de cada tipo, juntos.
#
# Entrada
#   data/maxi_2026-12-16/umap/cuentas/<tipo>/   (06a)
#   data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv  (donante de cada núcleo)
# Salida
#   data/maxi_2026-12-16/umap/<tipo>_umap.csv y todos_umap.csv   (cell_id, UMAP1, UMAP2)
#   Después: Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R
#
# Uso
#   python3 scrapper/gazestani_2023/06b_gazestani_umap.py            # todos los tipos + general
#   python3 scrapper/gazestani_2023/06b_gazestani_umap.py MG InN     # solo esos tipos
#   python3 scrapper/gazestani_2023/06b_gazestani_umap.py --solo-general
# Paquetes: scanpy, harmonypy, anndata, scipy
# =============================================================================

import argparse, re, time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scanpy.external as sce
from scipy import sparse

PROYECTO = Path("~/Documentos/proyectos/alzheimer_tn").expanduser()
BASE = PROYECTO / "data/maxi_2026-12-16"
CUENTAS = BASE / "umap/cuentas"
SALIDA = BASE / "umap"
SEED = 1234
EXCLUIDOS = re.compile(r"^(MT-|RPS|RPL|HBA|HBB|HBD|HBE\d|HBG|HBM|HBQ|HBZ)", re.IGNORECASE)

ap = argparse.ArgumentParser()
ap.add_argument("tipos", nargs="*")
ap.add_argument("--por-tipo", type=int, default=20000, help="núcleos por tipo en el UMAP general")
ap.add_argument("--solo-general", action="store_true")
args = ap.parse_args()

def log(m): print(time.strftime("[%H:%M:%S]"), m, flush=True)

def leer(tipo):
    d = CUENTAS / tipo
    ng, nc = [int(v) for v in (d / "dim.txt").read_text().split()]
    m = sparse.csc_matrix((np.fromfile(d / "x.bin", dtype=np.float32),
                           np.fromfile(d / "i.bin", dtype=np.int32),
                           np.fromfile(d / "p.bin", dtype=np.int32)), shape=(ng, nc))
    a = ad.AnnData(m.T.tocsr())
    a.obs_names = (d / "nucleos.txt").read_text().splitlines()
    a.var_names = (d / "genes.txt").read_text().splitlines()
    a.var_names_make_unique()
    don = pd.read_csv(BASE / "05_scallop_noise" / f"{tipo}_cells.csv", usecols=["cell_id", "donor"],
                      dtype=str).set_index("cell_id")["donor"]
    a.obs["donor"] = don.reindex(a.obs_names).values
    a.obs["tipo"] = tipo
    return a

def umap(a):
    altos = np.asarray((a.X >= 10).sum(axis=0)).ravel()
    a = a[:, (altos >= 5) & ~a.var_names.str.match(EXCLUIDOS)].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=5000, batch_key="donor")
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=SEED)
    np.random.seed(SEED)   # esta versión de scanpy no acepta random_state en Harmony
    sce.pp.harmony_integrate(a, key="donor", basis="X_pca", adjusted_basis="X_pca_harmony")
    sc.pp.neighbors(a, use_rep="X_pca_harmony", random_state=SEED)
    sc.tl.umap(a, random_state=SEED)
    return pd.DataFrame({"cell_id": a.obs_names, "UMAP1": a.obsm["X_umap"][:, 0],
                         "UMAP2": a.obsm["X_umap"][:, 1]})

tipos = sorted(p.name for p in CUENTAS.iterdir() if (p / "nucleos.txt").exists())
if args.tipos: tipos = [t for t in tipos if t in args.tipos]
log(f"Tipos exportados: {', '.join(tipos)}")

# (a) Un UMAP por tipo celular
if not args.solo_general:
    for t in tipos:
        a = leer(t)
        log(f"{t}: {a.n_obs} núcleos x {a.n_vars} genes; sin donante: {a.obs['donor'].isna().sum()}")
        a = a[a.obs["donor"].notna()].copy()
        umap(a).to_csv(SALIDA / f"{t}_umap.csv", index=False)
        log(f"{t}_umap.csv escrito")
        del a

# (b) UMAP general: hasta --por-tipo núcleos de cada tipo
rng = np.random.default_rng(SEED)
partes = []
for t in sorted(p.name for p in CUENTAS.iterdir() if (p / "nucleos.txt").exists()):
    a = leer(t)
    a = a[a.obs["donor"].notna()]
    if a.n_obs > args.por_tipo:
        a = a[np.sort(rng.choice(a.n_obs, args.por_tipo, replace=False))]
    partes.append(a.copy())
todos = ad.concat(partes, join="inner")
del partes
log(f"UMAP general: {todos.n_obs} núcleos de {todos.obs['tipo'].nunique()} tipos, {todos.n_vars} genes comunes")
umap(todos).to_csv(SALIDA / "todos_umap.csv", index=False)
log("todos_umap.csv escrito. Ahora: Rscript scrapper/figuras/solo_figuras.R "
    "scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R")
