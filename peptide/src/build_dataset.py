"""Turn raw posts, FAERS counts and PubMed records into one row per
(fold, peptide, symptom) with features (pre cutoff only) and a label
(confirmation inside the label window only)."""
import json, re, glob, math, datetime as dt
import pandas as pd, numpy as np
from config import PEPTIDES, FOLDS, FIRST_DATE
from symptoms import SYMPTOMS, extract, meddra

D = "../data"

# ---------- posts ----------
posts = []
for fn in glob.glob(f"{D}/raw/reddit/*.jsonl"):
    for line in open(fn):
        p = json.loads(line)
        posts.append(p)
HAVE_POSTS = len(posts) > 0
posts = pd.DataFrame(posts if posts else [{"id": "x", "t": 0, "text": ""}]).drop_duplicates("id")
posts["date"] = pd.to_datetime(posts["t"], unit="s").dt.date
PEP_RX = {k: re.compile(r"(?<![a-z0-9])(" + "|".join(re.escape(n) for n in v["post"]) + r")(?![a-z0-9])", re.I)
          for k, v in PEPTIDES.items()}
posts["peps"] = posts["text"].map(lambda t: {k for k, rx in PEP_RX.items() if rx.search(t)})
posts["syms"] = posts["text"].map(extract)
print("posts", len(posts), "with a peptide", (posts.peps.str.len() > 0).sum())

# ---------- pubmed ----------
pub = []
for pep in PEPTIDES:
    for r in json.load(open(f"{D}/raw/pubmed/{pep}.json")):
        try:
            d = dt.datetime.strptime(r["edat"].replace("/", "-")[:10], "%Y-%m-%d").date()
        except Exception:
            continue
        mh = " ".join(r["mh"])
        pt = " ".join(r["pt"])
        pub.append({"pep": pep, "pmid": r["pmid"], "date": d,
                    "syms": extract(r["ti"] + " " + r["ab"]),
                    "case": "Case Reports" in pt,
                    "trial": ("Clinical Trial" in pt) or ("Randomized Controlled Trial" in pt),
                    "human": "Humans" in mh,
                    "animal": ("Animals" in mh) and ("Humans" not in mh)})
pub = pd.DataFrame(pub)
print("pubmed records", len(pub))

# ---------- faers ----------
F = json.load(open(f"{D}/raw/faers/faers_counts.json"))
def faers(pep, sym, win):
    rec = F.get(f"{pep}|{win}", {"total": 0, "rx": {}})
    a = sum(rec["rx"].get(t, 0) for t in meddra(sym))
    allrec = F[f"ALL|{win}"]
    c = allrec["rx"].get(sym, 0)
    n_drug, n_all = rec["total"], allrec["total"]
    # proportional reporting ratio with 0.5 continuity correction
    prr = ((a + .5) / (n_drug + 1)) / ((max(c - a, 0) + .5) / (max(n_all - n_drug, 1) + 1))
    return a, n_drug, prr

from config import FAERS_MIN_APPROVED, FAERS_MIN_UNAPPROVED
def signal(a, prr, approved):
    # approved drugs: Evans criteria for a disproportionality signal (n >= 3, PRR >= 2)
    # unapproved peptides: almost never reported, so any report of the pair counts
    return (a >= FAERS_MIN_APPROVED and prr >= 2) if approved else (a >= FAERS_MIN_UNAPPROVED)

rows = []
for fold, f in FOLDS.items():
    cut, end = f["cutoff"], f["label_end"]
    yr = cut - dt.timedelta(days=365)
    P = posts[posts.date < cut]
    N_all = len(P)
    bg = {s: sum(s in x for x in P.syms) for s in SYMPTOMS}
    pre_pub = pub[pub.date < cut]
    post_pub = pub[(pub.date >= cut) & (pub.date <= end)]
    for pep, info in PEPTIDES.items():
        Pp = P[P.peps.map(lambda x: pep in x)]
        Pr = Pp[Pp.date >= yr]; Po = Pp[Pp.date < yr]
        Bp = pre_pub[pre_pub.pep == pep]; Ap = post_pub[post_pub.pep == pep]
        for s in SYMPTOMS:
            m = sum(s in x for x in Pp.syms)
            mr = sum(s in x for x in Pr.syms); mo = sum(s in x for x in Po.syms)
            rate = (m + .5) / (len(Pp) + 1)
            bg_rate = (bg[s] + .5) / (N_all + 1)
            trend = math.log(((mr + .5) / (len(Pr) + 1)) / ((mo + .5) / (len(Po) + 1)))
            a, nd, prr = faers(pep, s, f"{fold}_pre")
            crec = F.get(f"{pep}|{fold}_pre|consumer", {"total": 0, "rx": {}})
            rrec = F.get(f"{pep}|{fold}_pre|consumer_recent", {"total": 0, "rx": {}})
            cn = sum(crec["rx"].get(t, 0) for t in meddra(s)); cr = sum(rrec["rx"].get(t, 0) for t in meddra(s))
            allp = F[f"ALL|{fold}_pre"]
            c_rate = (cn + .5) / (crec["total"] + 1)
            c_bg = (allp["rx"].get(s, 0) + .5) / (allp["total"] + 1)
            c_old = (max(cn - cr, 0) + .5) / (max(crec["total"] - rrec["total"], 0) + 1)
            c_trend = math.log(((cr + .5) / (rrec["total"] + 1)) / c_old)
            hit = Bp[Bp.syms.map(lambda x: s in x)]
            n_lit, n_case = len(hit), int(hit.case.sum())
            n_trial = int((hit.trial & hit.human).sum())
            n_human = int(hit.human.sum()); n_animal = int(hit.animal.sum())
            if n_trial: tier = "randomized/clinical trial"
            elif n_human - n_case > 0: tier = "human observational"
            elif n_case or a > 0: tier = "case reports only"   # published case reports or FAERS spontaneous reports
            elif n_animal: tier = "animal only"
            else: tier = "anecdote only"
            known_before = signal(a, prr, info['approved']) or n_case > 0
            # ---- label (only data inside the label window) ----
            a2, nd2, prr2 = faers(pep, s, f"{fold}_post")
            new_case = Ap[Ap.syms.map(lambda x: s in x) & Ap.case]
            confirmed = signal(a2, prr2, info['approved']) or len(new_case) > 0
            first_conf = new_case.date.min() if len(new_case) else None
            rows.append(dict(fold=fold, pep=pep, sym=s, approved=int(info["approved"]),
                c_n=cn, log_c_n=math.log1p(cn), c_rate=c_rate, c_log_rr=math.log(c_rate / c_bg),
                c_trend=c_trend, c_recent=cr, c_total=math.log1p(crec["total"]),
                n_pep_posts=len(Pp), mentions=m, log_mentions=math.log1p(m),
                rate=rate, log_rr=math.log(rate / bg_rate), trend=trend, recent_mentions=mr,
                faers_n=a, log_faers_n=math.log1p(a), log_prr=math.log(prr), faers_drug_total=math.log1p(nd),
                lit_n=n_lit, case_n=n_case, trial_n=n_trial, human_n=n_human, animal_n=n_animal,
                lit_total=math.log1p(len(Bp)), tier=tier, known_before=int(known_before),
                label=int(confirmed), label_case=int(len(new_case) > 0), label_faers=int(signal(a2, prr2, info['approved'])),
                faers_post_n=a2, first_case_date=first_conf))
df = pd.DataFrame(rows)
import os; os.makedirs(f"{D}/processed", exist_ok=True)
df.to_csv(f"{D}/processed/pairs.csv", index=False)
SOC = ["log_c_n", "c_rate", "c_log_rr", "c_trend", "c_recent", "c_total"]
if HAVE_POSTS: SOC = ["log_mentions", "rate", "log_rr", "trend", "recent_mentions"] + SOC
json.dump(SOC, open(f"{D}/processed/social_features.json", "w"))
print(df.groupby(["fold", "approved"]).label.agg(["sum", "count"]))
print(df[df.known_before == 0].groupby(["fold", "approved"]).label.agg(["sum", "count"]))
