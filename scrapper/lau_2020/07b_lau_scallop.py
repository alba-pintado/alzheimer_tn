#!/usr/bin/env python
"""
07b_lau_scallop.py
Alba Pintado

Ruido Scallop por núcleo y subpoblaciones en Lau 2020, con el mismo diseño que
el análisis de Gazestani (y que el UMAP del script 06b):

  por cada tipo celular:
    1. 5.000 genes variables calculados por donante
    2. PCA de 50 componentes
    3. Harmony por donante
    4. grafo de 15 vecinos
    5. subpoblaciones = Leiden (resolución 0.5) sobre ese grafo,
       nombradas por sus dos genes marcadores principales
    6. Scallop: reagrupa 30 veces el 80 % de los núcleos en 10 resoluciones
       (0.1 a 1.0); ruido = 1 - frecuencia media con la que el núcleo
       conserva su grupo (parámetros de config/params.yml de Maxi)

El paquete scallop (github.com/cellgeni/scallop) no se pudo instalar, así que
su algoritmo está escrito aquí (función scallop_ruido), siguiendo la
descripción del script 07 de Maxi y de Ibáñez-Solé et al. 2022:
  - Leiden de referencia sobre todos los núcleos;
  - en cada repetición, Leiden sobre el subgrafo de un 80 % de núcleos al azar;
  - cada grupo de la repetición se empareja con un grupo de referencia
    (asignación húngara que maximiza los núcleos compartidos);
  - un núcleo "se queda" si su grupo emparejado es su grupo de referencia;
  - frecuencia = veces que se queda / veces que entró en la muestra.

Entrada : data/lau_scallop/entrada/ (script 07a)
Salida  : data/lau_scallop/salida/{ruido_por_nucleo.csv, marcadores.csv}

Uso: python 07b_lau_scallop.py

Referencias:
  Ibañez-Solé O et al. 2022. eLife 11:e80380. https://doi.org/10.7554/eLife.80380
    (Scallop; paquete original: https://gitlab.com/olgaibanez/scallop)
  Korsunsky I et al. 2019. Harmony. Nat Methods 16:1289-1296.
    https://doi.org/10.1038/s41592-019-0619-0
  Traag VA et al. 2019. From Louvain to Leiden. Sci Rep 9:5233.
    https://doi.org/10.1038/s41598-019-41695-z
  Wolf FA et al. 2018. Scanpy. Genome Biol 19:15. https://doi.org/10.1186/s13059-017-1382-0
  Pipeline de referencia: alba_tfm, scripts/python/07_noise_metrics.py (Maxi Beckel)
"""

import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import igraph as ig
from scipy.optimize import linear_sum_assignment

SEED = 1234
RESOLUCIONES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
N_TRIALS, FRAC_CELLS = 30, 0.8
RES_SUBPOB = 0.5
np.random.seed(SEED)

raiz = Path.home() / "Documentos/proyectos/alzheimer_tn"
ent = raiz / "data/lau_scallop/entrada"
sal = raiz / "data/lau_scallop/salida"
sal.mkdir(parents=True, exist_ok=True)


def leiden(g, res, seed):
    """Leiden por modularidad con resolución `res` (como scanpy flavor='igraph')."""
    import random
    random.seed(seed)
    return np.array(g.community_leiden(objective_function="modularity", weights="weight",
                                       resolution=res, beta=0.01, n_iterations=2).membership)


def scallop_ruido(g, res, n_trials, frac, rng):
    """Frecuencia con la que cada núcleo conserva su grupo de referencia."""
    n = g.vcount()
    ref = leiden(g, res, int(rng.integers(1e9)))
    quedan, muestreos = np.zeros(n), np.zeros(n)
    for _ in range(n_trials):
        idx = np.sort(rng.choice(n, size=int(frac * n), replace=False))
        sub = leiden(g.induced_subgraph(idx), res, int(rng.integers(1e9)))
        r = ref[idx]
        tabla = np.zeros((sub.max() + 1, ref.max() + 1))
        np.add.at(tabla, (sub, r), 1)
        fil, col = linear_sum_assignment(-tabla)
        emparejado = np.full(sub.max() + 1, -1)
        emparejado[fil] = col
        quedan[idx] += emparejado[sub] == r
        muestreos[idx] += 1
    return np.divide(quedan, muestreos, out=np.full(n, np.nan), where=muestreos > 0)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# (1) Datos ------------------------------------------------------------------
X = scipy.io.mmread(ent / "cuentas.mtx").tocsr().T.tocsr()     # núcleos x genes
genes = pd.read_csv(ent / "genes.csv")
obs = pd.read_csv(ent / "obs.csv", index_col="cell_id")
adata = sc.AnnData(X=X.astype(np.float32), obs=obs)
adata.var_names = genes["simbolo"].astype(str).values
adata.var_names_make_unique()
sin_anotar = adata.obs[["tipo", "condicion"]].isna().any(axis=1)
log(f"{int(sin_anotar.sum())} núcleos sin tipo celular o condición: se excluyen")
adata = adata[~sin_anotar.to_numpy()].copy()
log(f"{adata.n_obs} núcleos x {adata.n_vars} genes")

# Genes: fuera mitocondriales, ribosómicos y de hemoglobina (como Maxi)
excluir = re.compile(r"^(MT-|RPS|RPL|HBA|HBB|HBD|HBE\d|HBG|HBM|HBQ|HBZ)", re.I)
adata = adata[:, ~adata.var_names.str.match(excluir)].copy()
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# (2) Por tipo celular ----------------------------------------------------------
tablas, marcadores = [], []
for tipo in sorted(adata.obs["tipo"].unique()):
    a = adata[adata.obs["tipo"] == tipo].copy()
    log(f"{tipo}: {a.n_obs} núcleos de {a.obs['donante'].nunique()} donantes")
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.highly_variable_genes(a, n_top_genes=5000, batch_key="donante")
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=SEED)
    np.random.seed(SEED)
    sc.external.pp.harmony_integrate(a, "donante")
    sc.pp.neighbors(a, n_neighbors=15, use_rep="X_pca_harmony", random_state=SEED)

    # Grafo de vecinos como igraph (no dirigido, con pesos)
    C = a.obsp["connectivities"].tocoo()
    m = C.row < C.col
    g = ig.Graph(n=a.n_obs, edges=list(zip(C.row[m], C.col[m])), directed=False)
    g.es["weight"] = C.data[m]

    # Subpoblaciones y su nombre
    a.obs["cluster"] = pd.Categorical(leiden(g, RES_SUBPOB, SEED).astype(str))
    sc.tl.rank_genes_groups(a, "cluster", method="wilcoxon")
    nombres = {}
    for cl in a.obs["cluster"].cat.categories:
        top = sc.get.rank_genes_groups_df(a, group=cl).head(10)
        top["tipo"], top["cluster"] = tipo, cl
        marcadores.append(top)
        nombres[cl] = f"{tipo}_{top['names'].iloc[0]}_{top['names'].iloc[1]}"
    a.obs["subpoblacion"] = a.obs["cluster"].map(nombres).astype(str)

    # Scallop por núcleo
    rng = np.random.default_rng(SEED)
    memb = np.column_stack([scallop_ruido(g, r, N_TRIALS, FRAC_CELLS, rng) for r in RESOLUCIONES])
    a.obs["ruido_scallop"] = 1.0 - np.nanmean(memb, axis=1)

    # UMAP solo para las figuras de 07c
    sc.tl.umap(a, random_state=SEED)
    t = a.obs[["donante", "condicion", "tipo", "subpoblacion", "sexo", "edad", "pmi",
               "lecturas", "ruido_scallop"]].copy()
    t["umap1"], t["umap2"] = a.obsm["X_umap"][:, 0], a.obsm["X_umap"][:, 1]
    tablas.append(t)
    log(f"{tipo}: {len(nombres)} subpoblaciones, ruido medio {t['ruido_scallop'].mean():.3f}")

# (3) Salida ---------------------------------------------------------------------
pd.concat(tablas).to_csv(sal / "ruido_por_nucleo.csv", index_label="cell_id")
pd.concat(marcadores).to_csv(sal / "marcadores.csv", index=False)
log(f"escrito en {sal}")
