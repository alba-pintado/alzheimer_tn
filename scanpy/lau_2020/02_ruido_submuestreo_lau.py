# Lau et al. 2020: ruido transcripcional y profundidad igualada (Python)
#
# TFM "Transcriptional Noise in Alzheimer's Disease Progression" (CBMSO)
# Alba Pintado
#
# Version en Python de scrapper/lau_2020/05_lau_ruido_modelo_mixto.R (ruido y
# modelo mixto) y 06_lau_ruido_submuestreo.R (profundidad igualada). Parte del
# objeto exportado a .h5ad con 00_exportar_h5ad.R, el mismo que usa
# 01_analisis_lau.py (20 donantes, sin AD6), asi que los numeros no tienen por
# que coincidir exactamente con los de R (21 donantes).
#
#   (1) HVGs (3000, por donante)
#   (2) Ruido por donante x tipo: cor_dist y euc_dist
#       a) sobre la matriz logaritmica (como el script 05)
#       b) tras submuestrear las cuentas al percentil 20 de UMIs de cada tipo
#          (como el script 06)
#   (3) Modelo mixto (statsmodels MixedLM, intercepto aleatorio por donante):
#       a) con la profundidad como covariable
#       b) con la profundidad igualada, metricas en bruto y estandarizadas
#   (4) Comparacion y figuras
#
# Equivalencias R -> Python:
#   modelGeneVariances + chooseHighlyVariableGenes -> sc.pp.highly_variable_genes
#   lmerTest::lmer (p de Satterthwaite)            -> statsmodels MixedLM (p de Wald, z)
#
# Ejecutar desde la carpeta raiz del proyecto:
#   python scanpy/lau_2020/02_ruido_submuestreo_lau.py > scanpy/lau_2020/log_02_ruido.txt 2>&1
#
# Fuentes: scanpy (Wolf et al. 2018); statsmodels MixedLM (Seabold y Perktold 2010);
# Ibanez-Sole et al. 2022, eLife 11:e80380 (metricas de ruido);
# Zimmerman et al. 2021, Nat Commun 12:738 (donante como replica).


# (0) PREPARACION
import os, re, warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr

SEMILLA = 1234
rng = np.random.default_rng(SEMILLA)
N_HVG, MAX_NUCLEOS, MIN_NUCLEOS, MIN_DONANTES, PERCENTIL = 3000, 500, 20, 3, 0.2

proyecto = os.getcwd()
entrada = os.path.join(proyecto, "results/objects/lau_2020/lau_sce_analisis.h5ad")
outdir = os.path.join(proyecto, "results/05_scanpy/Lau_32989152/ruido")
os.makedirs(outdir, exist_ok=True)

adata = sc.read_h5ad(entrada)
adata = adata[adata.obs["celltype"].notna()].copy()
assert "counts" in adata.layers
for c in ["donor", "condition", "celltype"]:
    adata.obs[c] = adata.obs[c].astype(str)
covariables = [c for c in ["age", "sex"] if c in adata.obs.columns]
print(adata)
print(pd.crosstab(adata.obs["donor"], adata.obs["condition"]))

cuentas_todas = sp.csr_matrix(adata.layers["counts"])
total = np.asarray(cuentas_todas.sum(axis=1)).ravel()     # UMIs por nucleo (todos los genes)


# (1) GENES VARIABLES (igual que 01_analisis_lau.py)
sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=N_HVG, batch_key="donor")
hvg = adata.var["highly_variable"].values
lc = sp.csr_matrix(adata.X)[:, hvg]                         # matriz logaritmica, HVGs
cuentas = cuentas_todas[:, hvg].astype(np.float64)
print("HVGs:", hvg.sum())


# (2) RUIDO POR DONANTE x TIPO
def ruido_grupos(matriz, nucleos_validos, profundidad):
    """cor_dist y euc_dist (mediana de hasta 500 nucleos) por donante x tipo."""
    obs = adata.obs.iloc[nucleos_validos]
    filas = []
    for (donante, tipo), idx in obs.groupby(["donor", "celltype"]).indices.items():
        idx = nucleos_validos[idx]
        if len(idx) < MIN_NUCLEOS:
            continue
        if len(idx) > MAX_NUCLEOS:
            idx = rng.choice(idx, MAX_NUCLEOS, replace=False)
        x = matriz[idx].toarray()                          # nucleos x genes
        media = x.mean(axis=0)
        xc, mc = x - x.mean(axis=1, keepdims=True), media - media.mean()
        cor = (xc @ mc) / (np.linalg.norm(xc, axis=1) * np.linalg.norm(mc))
        filas.append({"donor": donante, "celltype": tipo,
                      "condition": adata.obs["condition"].iloc[idx[0]], "nucleos": len(idx),
                      "cor_dist": np.nanmedian(1 - cor),
                      "euc_dist": np.median(np.sqrt(((x - media) ** 2).sum(axis=1))),
                      "log10_umis": np.median(np.log10(profundidad[idx]))})
    d = pd.DataFrame(filas)
    for v in covariables:
        d[v] = adata.obs.groupby("donor")[v].first().reindex(d["donor"]).values
    for v in list(covariables):                            # una covariable constante haria el modelo singular
        if d[v].nunique() < 2:
            covariables.remove(v)
    n = pd.crosstab(d["celltype"], d["condition"])
    return d[d["celltype"].isin(n.index[n.min(axis=1) >= MIN_DONANTES])].reset_index(drop=True)

# (2a) Sobre la matriz logaritmica
todos = np.arange(adata.n_obs)
ruido = ruido_grupos(lc, todos, total)
ruido.to_csv(os.path.join(outdir, "01_ruido_por_donante_tipo.csv"), index=False)

# (2b) Submuestreo binomial al percentil 20 de UMIs de cada tipo
objetivo = adata.obs.assign(total=total).groupby("celltype")["total"].quantile(PERCENTIL)
print(objetivo.round())
obj = objetivo.reindex(adata.obs["celltype"]).values
validos = np.where(total >= obj)[0]
print("Nucleos que se quedan:", len(validos), "de", adata.n_obs)
prop = np.zeros(adata.n_obs)
prop[validos] = obj[validos] / total[validos]
sub = cuentas.copy()
filas_de = np.repeat(np.arange(sub.shape[0]), np.diff(sub.indptr))
sub.data = rng.binomial(np.round(sub.data).astype(np.int64), prop[filas_de]).astype(np.float64)
sub.eliminate_zeros()
sub.data = np.log2(sub.data + 1)
ruido_sub = ruido_grupos(sub, validos, total)
ruido_sub = ruido_sub.rename(columns={"log10_umis": "log10_umis_original"})
ruido_sub.to_csv(os.path.join(outdir, "02_ruido_submuestreo.csv"), index=False)

def dependencia(d, x):
    return pd.DataFrame({m: d.groupby("celltype").apply(lambda g: spearmanr(g[x], g[m])[0])
                         for m in ["cor_dist", "euc_dist"]})
dep = pd.concat({"covariable": dependencia(ruido, "log10_umis"),
                 "submuestreo": dependencia(ruido_sub, "log10_umis_original")}, axis=1)
print(dep.round(2))
dep.to_csv(os.path.join(outdir, "03_dependencia_profundidad.csv"))


# (3) MODELO MIXTO: metrica ~ tipo + tipo:condicion (+ profundidad) (+ edad, sexo) + (1 | donante)
def modelo(d, con_profundidad, estandarizado):
    d = d.copy()
    filas = []
    for m in ["cor_dist", "euc_dist"]:
        if estandarizado:
            d[m] = d.groupby("celltype")[m].transform(lambda v: (v - v.mean()) / v.std())
        extra = (["log10_umis"] if con_profundidad else []) + covariables
        formula = (f"{m} ~ C(celltype) + C(celltype):C(condition, Treatment('Ctrl'))"
                   + "".join(f" + {v}" for v in extra))
        for v in extra:                                    # covariables continuas centradas y escaladas
            if pd.api.types.is_numeric_dtype(d[v]):
                d[v] = (d[v] - d[v].mean()) / d[v].std()
        aj = None
        for metodo in ["lbfgs", "powell", "nm"]:           # como probar varios optimizadores en lme4
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    aj = smf.mixedlm(formula, d, groups=d["donor"]).fit(reml=True, method=metodo)
                break
            except (np.linalg.LinAlgError, ValueError):
                continue
        if aj is None:
            print("El modelo no se pudo ajustar para", m); continue
        ic = aj.conf_int()
        de = d.groupby("celltype")[m].std()
        for termino in aj.params.index:
            t = re.match(r"C\(celltype\)\[(.+)\]:C\(condition.*\)\[T\.AD\]", termino)
            if t:
                tipo = t.group(1)
                esc = 1 if estandarizado else de[tipo]
                filas.append({"metrica": m, "celltype": tipo, "efecto_de": aj.params[termino] / esc,
                              "ic_inf_de": ic.loc[termino, 0] / esc, "ic_sup_de": ic.loc[termino, 1] / esc,
                              "p": aj.pvalues[termino], "convergio": aj.converged})
    r = pd.DataFrame(filas)
    r["fdr"] = r.groupby("metrica")["p"].transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return r

m_cov = modelo(ruido, True, False)
m_sub = modelo(ruido_sub, False, False)
m_sub_z = modelo(ruido_sub, False, True)
for nombre, r in [("04_modelo_covariable.csv", m_cov), ("05_modelo_submuestreo.csv", m_sub),
                  ("06_modelo_submuestreo_z.csv", m_sub_z)]:
    print(nombre); print(r.round(3).to_string(index=False))
    r.to_csv(os.path.join(outdir, nombre), index=False)

comp = m_cov.merge(m_sub_z, on=["metrica", "celltype"], suffixes=("_covariable", "_submuestreo"))
print("Correlacion de los efectos (DE) entre los dos enfoques:",
      round(np.corrcoef(comp["efecto_de_covariable"], comp["efecto_de_submuestreo"])[0, 1], 2))
comp.to_csv(os.path.join(outdir, "07_comparacion.csv"), index=False)


# (4) FIGURAS
tipos = sorted(ruido["celltype"].unique())
colores = dict(zip(tipos, plt.cm.tab10.colors))

fig, ejes = plt.subplots(1, 2, figsize=(10, 4.2))
for eje, d, x, titulo in [(ejes[0], ruido, "log10_umis", "Profundidad como covariable"),
                          (ejes[1], ruido_sub, "log10_umis_original", "Profundidad igualada por submuestreo")]:
    for t in tipos:
        g = d[d["celltype"] == t]
        eje.scatter(g[x], g["cor_dist"], s=14, color=colores[t], alpha=0.8, label=t)
        if len(g) > 2:
            b = np.polyfit(g[x], g["cor_dist"], 1)
            xx = np.linspace(g[x].min(), g[x].max(), 10)
            eje.plot(xx, np.polyval(b, xx), color=colores[t], lw=1)
    rho = np.median([spearmanr(g[x], g["cor_dist"])[0] for _, g in d.groupby("celltype")])
    eje.set_title(f"{titulo} (rho = {rho:.2f})")
    eje.set_xlabel("Profundidad original (log10 UMIs)")
ejes[0].set_ylabel("cor_dist (ruido)")
ejes[1].legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
fig.savefig(os.path.join(outdir, "08_cor_dist_vs_profundidad.png"), dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

fig, eje = plt.subplots(figsize=(8, 4))
eje.axvspan(-1, 1, color="0.92"); eje.axvspan(-0.5, 0.5, color="0.82"); eje.axvline(0, color="0.3", ls="--", lw=0.8)
y = np.arange(len(tipos))
for m, c, dy in [("cor_dist", "#1f3a5f", -0.15), ("euc_dist", "#c26a3d", 0.15)]:
    d = m_sub_z[m_sub_z["metrica"] == m].set_index("celltype").reindex(tipos)
    eje.errorbar(d["efecto_de"], y + dy, xerr=[d["efecto_de"] - d["ic_inf_de"], d["ic_sup_de"] - d["efecto_de"]],
                 fmt="o", color=c, ms=5, label=m)
eje.set_yticks(y); eje.set_yticklabels(tipos); eje.invert_yaxis()
eje.set_xlabel("Efecto de AD frente a control (DE dentro del tipo, IC 95 %)")
eje.legend(frameon=False)
fig.savefig(os.path.join(outdir, "09_efectos_submuestreo_z.png"), dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

print("Hecho")
