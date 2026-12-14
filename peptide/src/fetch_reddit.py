"""Download public Reddit posts (title + body) from peptide related subreddits
via the Arctic Shift archive. Usernames are never requested or stored.
The archive times out on wide queries, so time ranges are split until each
request returns fewer than 100 posts."""
import json, sys, time, urllib.request, urllib.parse, os, calendar, datetime as dt

API = "https://arctic-shift.photon-reddit.com/api/posts/search"
SUBS = sys.argv[1].split(",")
START = dt.datetime(2019, 1, 1)
END = dt.datetime(2024, 7, 1)   # last feature cutoff; nothing later is used as model input
OUT = "data/raw/reddit"
os.makedirs(OUT, exist_ok=True)

def ts(d): return calendar.timegm(d.timetuple())

def get(a, b, sub):
    params = {"subreddit": sub, "after": a, "before": b, "limit": 100,
              "fields": "id,title,selftext,created_utc"}
    url = API + "?" + urllib.parse.urlencode(params)
    for i in range(20):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                d = json.load(r)
            if d.get("data") is not None:
                return d["data"]
        except Exception:
            pass
        time.sleep(min(5 + 5 * i, 60))
    raise RuntimeError(f"failed {sub} {a}-{b}")

def fetch(a, b, sub, f, seen):
    data = get(a, b, sub)
    time.sleep(1.0)
    if len(data) >= 100 and b - a > 3600:
        mid = (a + b) // 2
        return fetch(a, mid, sub, f, seen) + fetch(mid, b, sub, f, seen)
    n = 0
    for p in data:
        if p["id"] in seen: continue
        seen.add(p["id"]); n += 1
        f.write(json.dumps({"id": p["id"], "t": p["created_utc"], "sub": sub,
                            "text": (p.get("title") or "") + "\n" + (p.get("selftext") or "")}) + "\n")
    return n

for sub in SUBS:
    seen = set()
    total = 0
    with open(f"{OUT}/{sub}.jsonl", "w") as f:
        a = START
        while a < END:
            b = min(a + dt.timedelta(days=14), END)
            total += fetch(ts(a), ts(b), sub, f, seen)
            a = b
            print(sub, a.date(), total, flush=True)
    print("DONE", sub, total, flush=True)
