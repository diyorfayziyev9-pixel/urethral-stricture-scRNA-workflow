"""
Step 4. Interpretable machine learning on single fibroblasts (scar vs normal)
 - features: 2000 HVGs (log-normalised), pure fibroblasts (Schwann removed)
 - validation: leave-one-pair-out (hold out 1 scar + 1 normal patient; 9 folds) -> no patient leakage
 - models: XGBoost (main), logistic regression L1 (baseline)
 - SHAP (TreeExplainer) on model trained on all patients -> gene importance
"""
import itertools, numpy as np, pandas as pd, scanpy as sc, xgboost as xgb, shap
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = "results"; rng = np.random.default_rng(0)
fb = sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad")
fb = fb[fb.obs.compartment == "Fibroblast"].copy()
# balance: max 1500 cells per patient so no single patient dominates
idx = np.concatenate([rng.choice(np.where(fb.obs["sample"] == s)[0], min(1500, (fb.obs["sample"] == s).sum()), replace=False)
                      for s in fb.obs["sample"].unique()])
fb = fb[np.sort(idx)].copy()
# remove mito/ribo genes, then HVG
fb = fb[:, ~fb.var_names.str.match(r"^(MT-|RPL|RPS)")].copy()
sc.pp.highly_variable_genes(fb, n_top_genes=2000, flavor="seurat")
X = fb[:, fb.var.highly_variable].X.toarray().astype(np.float32)
genes = np.array(fb.var_names[fb.var.highly_variable])
y = (fb.obs["group"] == "Scar").astype(int).values
smp = fb.obs["sample"].values
scars, norms = sorted({s for s in smp if s.startswith("BH")}), sorted({s for s in smp if s.startswith("ZC")})

params = dict(n_estimators=300, max_depth=4, learning_rate=0.05, subsample=0.8, colsample_bytree=0.5,
              eval_metric="logloss", n_jobs=2, random_state=0)
rows = []
for s_out, n_out in itertools.product(scars, norms):
    te = np.isin(smp, [s_out, n_out]); tr = ~te
    m = xgb.XGBClassifier(**params).fit(X[tr], y[tr])
    lr = LogisticRegression(penalty="l1", C=0.05, solver="liblinear", max_iter=2000).fit(X[tr], y[tr])
    p, pl = m.predict_proba(X[te])[:, 1], lr.predict_proba(X[te])[:, 1]
    rows.append(dict(held_out=f"{s_out}+{n_out}", auc_xgb=roc_auc_score(y[te], p), auc_lasso_lr=roc_auc_score(y[te], pl),
                     mean_p_scar_xgb=p[y[te] == 1].mean(), mean_p_normal_xgb=p[y[te] == 0].mean()))
cv = pd.DataFrame(rows); cv.round(3).to_csv(f"{OUT}/T9_ml_leave_pair_out.csv", index=False)
print(cv.round(3).to_string()); print("mean AUC xgb %.3f (sd %.3f), lasso-LR %.3f" % (cv.auc_xgb.mean(), cv.auc_xgb.std(), cv.auc_lasso_lr.mean()))

m = xgb.XGBClassifier(**params).fit(X, y)
sv = shap.TreeExplainer(m).shap_values(X)
imp = pd.DataFrame({"gene": genes, "mean_abs_shap": np.abs(sv).mean(0),
                    "direction_corr": [np.corrcoef(X[:, i], sv[:, i])[0, 1] if X[:, i].std() > 0 else 0 for i in range(len(genes))]})
imp["direction"] = np.where(imp.direction_corr > 0, "higher in scar", "higher in normal")
imp = imp.sort_values("mean_abs_shap", ascending=False); imp.to_csv(f"{OUT}/T10_shap_gene_importance.csv", index=False)
print(imp.head(30).round(4).to_string())
plt.figure(); shap.summary_plot(sv, X, feature_names=genes, max_display=20, show=False)
plt.tight_layout(); plt.savefig(f"{OUT}/F_shap_summary.png", dpi=200); plt.close()
