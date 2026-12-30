#!/usr/bin/env python
"""
08a_gazestani_scallop_propio.py
Alba Pintado

Recalcula el ruido Scallop por núcleo en Gazestani con la implementación propia
(la misma que 07b_lau_scallop.py), para comprobar dos cosas:
  1. que la reimplementación da el mismo ruido que el pipeline de referencia
     (tablas de Maxi, 05_scallop_noise/<tipo>_cells.csv);
  2. que el modelo por subpoblación da las mismas conclusiones con ruido propio.

Por tipo celular:
  - núcleos con ruido en las tablas de Maxi; hasta --max núcleos al azar
    (Scallop depende del número de núcleos, así que el ruido no será idéntico
    número a número; lo que se compara es la correlación y el modelo);
  - grafo como en 06b: genes con >= 10 UMIs en >= 5 núcleos, sin MT/RP/HB;
    normalización y log1p; 5.000 HVG por donante; PCA 50; Harmony; 15 vecinos;
  - Scallop: Leiden de referencia, 30 reagrupaciones del 80 % en 10
    resoluciones, emparejamiento húngaro; ruido = 1 - frecuencia media.

Entrada : data/maxi_2026-12-16/umap/cuentas/<tipo>/ (06a)
          data/maxi_2026-12-16/05_scallop_noise/<tipo>_cells.csv
Salida  : data/maxi_2026-12-16/scallop_propio/<tipo>_ruido_propio.csv
          (cell_id, scallop_noise)

Uso: python 08a_gazestani_scallop_propio.py [tipos...] [--max 30000]

Referencias: Ibañez-Solé O et al. 2022, eLife 11:e80380,
https://doi.org/10.7554/eLife.80380; Korsunsky I et al. 2019,
https://doi.org/10.1038/s41592-019-0619-0; Traag VA et al. 2019,
https://doi.org/10.1038/s41598-019-41695-z
"""
import argparse, random, re, time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import igraph as ig
from scipy import sparse
from scipy.optimize import linear_sum_assignment

SEED = 1234
RESOLUCIONES = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
N_TRIALS, FRAC = 30, 0.8
BASE = Path("~/Documentos/proyectos/alzheimer_tn/data/maxi_2026-12-16").expanduser()
CUENTAS, SAL = BASE / "umap/cuentas", BASE / "scallop_propio"
SAL.mkdir(exist_ok=True)
EXCL = re.compile(r"^(MT-|RPS|RPL|HBA|HBB|HBD|HBE\d|HBG|HBM|HBQ|HBZ)", re.I)

ap = argparse.ArgumentParser()
ap.add_argument("tipos", nargs="*")
ap.add_argument("--max", type=int, default=30000)
args = ap.parse_args()
def log(m): print(time.strftime("[%H:%M:%S]"), m, flush=True)


def leiden(g, res, seed):
    random.seed(seed)
    return np.array(g.community_leiden(objective_function="modularity", weights="weight",
                                       resolution=res, beta=0.01, n_iterations=2).membership)


def scallop_freq(g, res, rng):
    n = g.vcount()
    ref = leiden(g, res, int(rng.integers(1e9)))
    quedan, veces = np.zeros(n), np.zeros(n)
    for _ in range(N_TRIALS):
        idx = np.sort(rng.choice(n, size=int(FRAC * n), replace=False))
        sub = leiden(g.induced_subgraph(idx), res, int(rng.integers(1e9)))
        r = ref[idx]
        tabla = np.zeros((sub.max() + 1, ref.max() + 1))
        np.add.at(tabla, (sub, r), 1)
        fil, col = linear_sum_assignment(-tabla)
        emp = np.full(sub.max() + 1, -1); emp[fil] = col
        quedan[idx] += emp[sub] == r
        veces[idx] += 1
    return np.divide(quedan, veces, out=np.full(n, np.nan), where=veces > 0)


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
    return a[a.obs["donor"].notna()].copy()


tipos = sorted(p.name for p in CUENTAS.iterdir() if (p / "nucleos.txt").exists())
if args.tipos: tipos = [t for t in tipos if t in args.tipos]
for tipo in tipos:
    t0 = time.time()
    a = leer(tipo)
    rng = np.random.default_rng(SEED)
    if a.n_obs > args.max:
        a = a[np.sort(rng.choice(a.n_obs, args.max, replace=False))].copy()
    altos = np.asarray((a.X >= 10).sum(axis=0)).ravel()
    a = a[:, (altos >= 5) & ~a.var_names.str.match(EXCL)].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=5000, batch_key="donor")
    sc.pp.pca(a, n_comps=50, mask_var="highly_variable", random_state=SEED)
    np.random.seed(SEED)
    sc.external.pp.harmony_integrate(a, "donor")
    sc.pp.neighbors(a, n_neighbors=15, use_rep="X_pca_harmony", random_state=SEED)
    C = a.obsp["connectivities"].tocoo(); k = C.row < C.col
    g = ig.Graph(n=a.n_obs, edges=list(zip(C.row[k], C.col[k])), directed=False)
    g.es["weight"] = C.data[k]
    memb = np.column_stack([scallop_freq(g, r, rng) for r in RESOLUCIONES])
    pd.DataFrame({"cell_id": a.obs_names, "scallop_noise": 1 - np.nanmean(memb, axis=1)}) \
      .to_csv(SAL / f"{tipo}_ruido_propio.csv", index=False)
    log(f"{tipo}: {a.n_obs} núcleos, {(time.time() - t0) / 60:.1f} min")
