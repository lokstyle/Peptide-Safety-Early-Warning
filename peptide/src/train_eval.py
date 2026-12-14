"""Train on the 2023 cutoff fold, tune with leave one peptide out validation,
then test once on the 2024 cutoff fold. Compares baselines, logistic regression
and gradient boosting, runs feature ablations, a peptide level bootstrap
significance test, and saves tables and figures."""
import json, warnings, numpy as np, pandas as pd, itertools
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.inspection import permutation_importance
import lightgbm as lgb
warnings.filterwarnings("ignore")
rng = np.random.default_rng(0)
D, R = "../data/processed", "../results"
import os; os.makedirs(R, exist_ok=True)

df = pd.read_csv(f"{D}/pairs.csv")
SOCIAL = json.load(open(f"{D}/social_features.json"))
EVID = ["log_faers_n", "log_prr", "faers_drug_total", "lit_n", "case_n", "trial_n", "human_n", "animal_n", "lit_total"]
ALL = SOCIAL + EVID + ["approved"]
CNT = "mentions" if "log_mentions" in SOCIAL else "c_n"
BASE_NAME = "Baseline: post mention count" if CNT == "mentions" else "Baseline: patient report count"

# candidate pairs: something to go on before the cutoff
df = df[(df[CNT] > 0) | (df.faers_n > 0) | (df.lit_n > 0)].reset_index(drop=True)
tr, te = df[df.fold == "train"].reset_index(drop=True), df[df.fold == "test"].reset_index(drop=True)

def p_at_k(d, score, k=10):
    out = {}
    for pep, g in d.assign(s=score).groupby("pep"):
        if g.label.sum() == 0: continue          # no confirmations: peptide cannot be scored
        top = g.sort_values("s", ascending=False).head(k)
        out[pep] = top.label.mean()
    return out

def metrics(d, score):
    pk = p_at_k(d, score)
    appr = set(d[d.approved == 1].pep)
    m = {"P@10": np.mean(list(pk.values())),
         "P@10 approved": np.mean([v for p, v in pk.items() if p in appr]) if any(p in appr for p in pk) else np.nan,
         "P@10 unapproved": np.mean([v for p, v in pk.items() if p not in appr]) if any(p not in appr for p in pk) else np.nan,
         "AP": average_precision_score(d.label, score), "AUROC": roc_auc_score(d.label, score)}
    em = d.known_before == 0
    if d[em].label.sum() > 0:
        m["AP emerging"] = average_precision_score(d[em].label, score[em.values])
    return m, pk

def gbm(params): return lgb.LGBMClassifier(verbose=-1, random_state=0, **params)

# ---------------- validation: leave one peptide out on the train fold ----------------
grid = [dict(n_estimators=n, learning_rate=lr, num_leaves=nl, min_child_samples=mc, class_weight="balanced")
        for n, lr, nl, mc in itertools.product([100, 300], [0.03, 0.1], [4, 8, 16], [5, 20])]
def lopo(make, feats):
    oof = np.zeros(len(tr))
    for pep in tr.pep.unique():
        msk = tr.pep == pep
        if tr[~msk].label.nunique() < 2: continue
        m = make().fit(tr.loc[~msk, feats], tr.loc[~msk, "label"])
        oof[msk.values] = m.predict_proba(tr.loc[msk, feats])[:, 1]
    return oof
val_rows = []
for g in grid:
    oof = lopo(lambda: gbm(g), ALL)
    val_rows.append({**{k: v for k, v in g.items() if k != "class_weight"},
                     "val AP": average_precision_score(tr.label, oof), "val P@10": np.mean(list(p_at_k(tr, oof).values()))})
val = pd.DataFrame(val_rows).sort_values("val AP", ascending=False)
val.to_csv(f"{R}/validation_grid.csv", index=False)
best = {k: val.iloc[0][k] for k in ["n_estimators", "learning_rate", "num_leaves", "min_child_samples"]}
best = {k: (int(v) if k != "learning_rate" else float(v)) for k, v in best.items()}
best["class_weight"] = "balanced"
C_grid = [0.01, 0.1, 1, 10]
lr_val = {C: average_precision_score(tr.label, lopo(lambda: make_pipeline(StandardScaler(), LogisticRegression(C=C, class_weight="balanced", max_iter=2000)), ALL)) for C in C_grid}
bestC = max(lr_val, key=lr_val.get)
print("best gbm", best, "best C", bestC)

# ---------------- final test ----------------
scores = {}
scores[BASE_NAME] = te[CNT].values.astype(float) + 1e-6 * te.faers_n.values
scores["Baseline: FAERS PRR"] = np.where(te.faers_n > 0, te.log_prr, -99) + 1e-6 * te[CNT].values
lr_m = make_pipeline(StandardScaler(), LogisticRegression(C=bestC, class_weight="balanced", max_iter=2000)).fit(tr[ALL], tr.label)
scores["Logistic regression"] = lr_m.predict_proba(te[ALL])[:, 1]
models = {}
for name, feats in [("GBM: patient signal only", SOCIAL), ("GBM: evidence only", EVID + ["approved"]), ("GBM: all features (proposed)", ALL)]:
    m = gbm(best).fit(tr[feats], tr.label); models[name] = (m, feats)
    scores[name] = m.predict_proba(te[feats])[:, 1]

res, perpep = {}, {}
for k, s in scores.items():
    res[k], perpep[k] = metrics(te, s)
tab = pd.DataFrame(res).T
tab.to_csv(f"{R}/test_results.csv"); print(tab.round(3))

# ---------------- bootstrap over peptides (paired) ----------------
prop, base = "GBM: all features (proposed)", BASE_NAME
peps = sorted(set(perpep[prop]) & set(perpep[base]))
boot = {}
for b in [base, "Baseline: FAERS PRR", "Logistic regression"]:
    diffs, apd = [], []
    pp = sorted(set(perpep[prop]) & set(perpep[b]))
    for _ in range(2000):
        smp = rng.choice(pp, len(pp), replace=True)
        diffs.append(np.mean([perpep[prop][p] - perpep[b][p] for p in smp]))
        idx = te.pep.isin(smp)
        # AP difference on resampled peptides (pairs weighted by draw count)
        w = te.pep.map(pd.Series(smp).value_counts()).fillna(0).values
        if (te.label.values * w).sum() > 0:
            apd.append(average_precision_score(te.label, scores[prop], sample_weight=w) -
                       average_precision_score(te.label, scores[b], sample_weight=w))
    diffs, apd = np.array(diffs), np.array(apd)
    boot[b] = {"P@10 diff": float(np.mean([perpep[prop][p] - perpep[b][p] for p in pp])),
               "P@10 95% CI": [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))],
               "P@10 p (one sided)": float((diffs <= 0).mean()),
               "AP diff": float(res[prop]["AP"] - res[b]["AP"]),
               "AP 95% CI": [float(np.percentile(apd, 2.5)), float(np.percentile(apd, 97.5))],
               "AP p (one sided)": float((apd <= 0).mean())}
json.dump(boot, open(f"{R}/bootstrap.json", "w"), indent=1); print(json.dumps(boot, indent=1))

# ---------------- lead time for top 10 flags confirmed by case reports ----------------
te["score"] = scores[prop]
te["rank"] = te.groupby("pep").score.rank(ascending=False, method="first")
hits = te[(te["rank"] <= 10) & (te.label_case == 1) & te.first_case_date.notna()].copy()
cut = pd.Timestamp("2024-07-01")
hits["lead_months"] = (pd.to_datetime(hits.first_case_date) - cut).dt.days / 30.44
lead = {"n": int(len(hits)), "median_months": float(hits.lead_months.median()) if len(hits) else None}
json.dump(lead, open(f"{R}/lead_time.json", "w"))

# ---------------- per peptide table and example watchlists ----------------
pp_tab = pd.DataFrame(perpep).round(2)
pp_tab["positives"] = te.groupby("pep").label.sum()
pp_tab["candidates"] = te.groupby("pep").size()
pp_tab.to_csv(f"{R}/per_peptide_p10.csv")
wl = te.sort_values(["pep", "score"], ascending=[True, False]).groupby("pep").head(10)
wl[["pep", "sym", "score", "tier", CNT, "faers_n", "label", "known_before"]].to_csv(f"{R}/watchlists_top10.csv", index=False)

# ---------------- feature importance ----------------
m, feats = models[prop]
pi = permutation_importance(m, te[feats], te.label, scoring="average_precision", n_repeats=20, random_state=0)
imp = pd.Series(pi.importances_mean, index=feats).sort_values()
imp.to_csv(f"{R}/feature_importance.csv")

# ---------------- figures ----------------
plt.rcParams.update({"font.size": 10})
order = list(scores)
fig, ax = plt.subplots(figsize=(8, 3.8))
x = np.arange(len(order)); w = 0.38
ax.bar(x - w/2, [res[k]["P@10"] for k in order], w, label="Precision@10 (mean over peptides)", color="#2b6cb0")
ax.bar(x + w/2, [res[k]["AP"] for k in order], w, label="Average precision (all pairs)", color="#dd6b20")
ax.set_xticks(x); ax.set_xticklabels([k.replace(": ", ":\n") for k in order], fontsize=8)
ax.set_ylim(0, 1); ax.legend(frameon=False, fontsize=8); ax.set_title("Test fold (cutoff July 2024, outcomes through Dec 2025)")
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(f"{R}/fig_test_results.png", dpi=200)

fig, ax = plt.subplots(figsize=(6, 4))
imp.tail(12).plot.barh(ax=ax, color="#2b6cb0"); ax.set_title("Permutation importance (drop in test AP)")
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(f"{R}/fig_importance.png", dpi=200)

from sklearn.metrics import precision_recall_curve
fig, ax = plt.subplots(figsize=(5.5, 4))
for k in [base, "Baseline: FAERS PRR", "Logistic regression", prop]:
    p, r, _ = precision_recall_curve(te.label, scores[k]); ax.plot(r, p, label=k)
ax.axhline(te.label.mean(), ls="--", c="gray", lw=1, label="chance")
ax.set_xlabel("Recall"); ax.set_ylabel("Precision"); ax.legend(fontsize=7, frameon=False)
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(f"{R}/fig_pr_curves.png", dpi=200)

stats = {"train_pairs": len(tr), "train_pos": int(tr.label.sum()), "test_pairs": len(te), "test_pos": int(te.label.sum()),
         "test_pos_approved": int(te[te.approved == 1].label.sum()), "test_pos_unapproved": int(te[te.approved == 0].label.sum()),
         "test_emerging_pairs": int((te.known_before == 0).sum()), "test_emerging_pos": int(te[te.known_before == 0].label.sum()),
         "test_pos_case": int(te.label_case.sum()), "test_pos_faers": int(te.label_faers.sum()),
         "best_gbm": best, "best_C": bestC, "lr_val": lr_val, "lead": lead}
json.dump(stats, open(f"{R}/stats.json", "w"), indent=1, default=str); print(stats)
