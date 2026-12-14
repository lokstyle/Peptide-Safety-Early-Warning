"""Pull FAERS reaction counts per peptide per time window from openFDA.
For each window it stores
  - all reports for the peptide (reaction counts)
  - reports filed by consumers/patients only (primarysource.qualification = 5)
  - whole database totals per symptom (background for PRR)
Every response is cached so the script can resume. Set OPENFDA_KEY to use a key."""
import json, time, urllib.request, urllib.parse, os, datetime as dt
from config import PEPTIDES, FOLDS, FIRST_DATE
from symptoms import SYMPTOMS, meddra

BASE = "https://api.fda.gov/drug/event.json"
OUT = "../data/raw/faers"; os.makedirs(OUT, exist_ok=True)
CACHE = f"{OUT}/cache.json"
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
KEY = os.environ.get("OPENFDA_KEY", "")

def windows():
    w = {}
    for k, f in FOLDS.items():
        w[f"{k}_pre"] = (FIRST_DATE, f["cutoff"] - dt.timedelta(days=1))
        w[f"{k}_post"] = (f["cutoff"], f["label_end"])
    return w

def q(search, count=None):
    key = f"{search}|{count}"
    if key in cache: return cache[key]
    qs = "search=" + urllib.parse.quote(search, safe="+:()*.,_-") + (f"&count={count}&limit=1000" if count else "&limit=1")
    if KEY: qs += "&api_key=" + KEY
    for i in range(6):
        try:
            with urllib.request.urlopen(f"{BASE}?{qs}", timeout=90) as r:
                d = json.load(r)
            out = d["results"] if count else d["meta"]["results"]["total"]
            break
        except urllib.error.HTTPError as e:
            if e.code == 404: out = [] if count else 0; break
            if e.code == 403: raise SystemExit("openFDA quota/key problem: " + e.read().decode()[:200])
            time.sleep(2 + 3 * i)
        except Exception:
            time.sleep(2 + 3 * i)
    else:
        raise RuntimeError(search)
    cache[key] = out
    json.dump(cache, open(CACHE, "w"))
    time.sleep(0.25)
    return out

def drug_clause(names, generic):
    parts = [f'patient.drug.medicinalproduct:"{n}"' for n in names]
    if generic: parts.append(f'patient.drug.openfda.generic_name:"{generic}"')
    return "(" + "+OR+".join(p.replace(" ", "+") for p in parts) + ")"

def date_clause(a, b): return f"receivedate:[{a:%Y%m%d}+TO+{b:%Y%m%d}]"

res = {}
for wname, (a, b) in windows().items():
    dc = date_clause(a, b)
    rx_all = {}
    for k in SYMPTOMS:
        terms = "+OR+".join('patient.reaction.reactionmeddrapt.exact:"%s"' % t.replace(" ", "+") for t in meddra(k))
        rx_all[k] = q(f"({terms})+AND+{dc}")
    res[f"ALL|{wname}"] = {"total": q(dc), "rx": rx_all}
    print(wname, "ALL", res[f"ALL|{wname}"]["total"], flush=True)
    for pep, info in PEPTIDES.items():
        generic = pep if info["approved"] else None
        s = drug_clause(info["faers"], generic) + "+AND+" + dc
        tot = q(s)
        rx = q(s, "patient.reaction.reactionmeddrapt.exact") if tot else []
        res[f"{pep}|{wname}"] = {"total": tot, "rx": {r["term"]: r["count"] for r in rx}}
        if wname.endswith("_pre"):   # patient filed reports, used as the patient signal
            sc = s + "+AND+primarysource.qualification:5"
            ctot = q(sc)
            crx = q(sc, "patient.reaction.reactionmeddrapt.exact") if ctot else []
            res[f"{pep}|{wname}|consumer"] = {"total": ctot, "rx": {r["term"]: r["count"] for r in crx}}
            yr = b - dt.timedelta(days=365)   # last 12 months before cutoff, for the trend feature
            sr = drug_clause(info["faers"], generic) + "+AND+" + date_clause(yr, b) + "+AND+primarysource.qualification:5"
            rtot = q(sr)
            rrx = q(sr, "patient.reaction.reactionmeddrapt.exact") if rtot else []
            res[f"{pep}|{wname}|consumer_recent"] = {"total": rtot, "rx": {r["term"]: r["count"] for r in rrx}}
        print(wname, pep, tot, flush=True)

json.dump(res, open(f"{OUT}/faers_counts.json", "w"))
print("DONE")
