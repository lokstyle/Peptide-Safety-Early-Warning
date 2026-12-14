"""Download every PubMed record (title, abstract, publication types, MeSH,
Entrez date) for each peptide. Symptom matching happens locally later."""
import json, time, urllib.request, urllib.parse, os
from config import PEPTIDES

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
OUT = "../data/raw/pubmed"; os.makedirs(OUT, exist_ok=True)

def get(url, tries=8):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(2 + 3 * i)
    raise RuntimeError(url)

def parse_medline(txt):
    recs, cur, key = [], {}, None
    for line in txt.splitlines():
        if not line.strip():
            if cur: recs.append(cur); cur = {}
            continue
        if line[:4].strip() and line[4:6] == "- ":
            key = line[:4].strip(); val = line[6:]
            cur.setdefault(key, []).append(val)
        elif key and key in cur and line.startswith("      "):
            cur[key][-1] += " " + line.strip()
    if cur: recs.append(cur)
    out = []
    for r in recs:
        if "PMID" not in r: continue
        out.append({"pmid": r["PMID"][0], "ti": " ".join(r.get("TI", [])), "ab": " ".join(r.get("AB", [])),
                    "pt": r.get("PT", []), "mh": r.get("MH", []),
                    "edat": (r.get("EDAT", [""])[0] or r.get("DP", [""])[0])[:10]})
    return out

for pep, info in PEPTIDES.items():
    if os.path.exists(f"{OUT}/{pep}.json"): continue
    term = f"({info['pubmed']}) AND 1990:2025[edat]"
    d = json.loads(get(E + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": term, "usehistory": "y", "retmax": 0, "retmode": "json"})))["esearchresult"]
    n, web, qk = int(d["count"]), d["webenv"], d["querykey"]
    recs = []
    for start in range(0, n, 500):
        txt = get(E + "efetch.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "query_key": qk, "WebEnv": web, "retstart": start, "retmax": 500,
             "rettype": "medline", "retmode": "text"}))
        recs += parse_medline(txt)
        time.sleep(0.4)
    json.dump(recs, open(f"{OUT}/{pep}.json", "w"))
    print(pep, n, len(recs), flush=True)
print("DONE")
