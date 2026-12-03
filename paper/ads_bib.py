"""Fetch and log bibliography entries from NASA ADS.

    python papers/common/ads_bib.py KEY QUERY [--note TEXT]

QUERY is an ADS identifier or search: "doi:10.1093/mnras/stad1109",
"arXiv:2212.11990", "2023MNRAS.521..114T" (a bibcode) or a free query such as
'author:"Tremaine" year:2023 title:"phase spiral"'. The best match's BibTeX is
fetched, its key replaced by KEY, appended to refs.bib (refusing a duplicate
key) and a row added to CITATIONS.md with the bibcode and the date; the entry's
title, first author, year and journal are printed so that the match can be
checked by eye. Requires ADS_API_TOKEN in the environment.
"""

import argparse
import datetime
import json
import os
import re
import sys
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REFS = os.path.join(HERE, "refs.bib")
LOG = os.path.join(HERE, "CITATIONS.md")
API = "https://api.adsabs.harvard.edu/v1"


def _get(url, token):
    req = urllib.request.Request(url, headers={"Authorization": f"Bearer {token}"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())


def _post(url, token, payload):
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode(),
        headers={"Authorization": f"Bearer {token}", "Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())


def search(query, token, rows=5):
    if re.match(r"^\d{4}[A-Za-z&.]{5}[\w.&]+$", query):
        q = f"bibcode:{query}"
    elif query.lower().startswith("arxiv:"):
        q = f"arXiv:{query.split(':', 1)[1]}"
    elif query.lower().startswith("doi:"):
        q = f"doi:{query.split(':', 1)[1]}"
    else:
        q = query
    url = f"{API}/search/query?" + urllib.parse.urlencode(
        {"q": q, "fl": "bibcode,title,author,year,pub,volume,page,doi,identifier",
         "rows": rows, "sort": "citation_count desc"}
    )
    return _get(url, token)["response"]["docs"]


def bibtex(bibcode, token):
    out = _post(f"{API}/export/bibtex", token, {"bibcode": [bibcode]})
    return out["export"]


def existing_keys():
    if not os.path.exists(REFS):
        return set()
    return set(re.findall(r"^@\w+\{([^,]+),", open(REFS).read(), flags=re.M))


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("key")
    p.add_argument("query")
    p.add_argument("--note", default="")
    p.add_argument("--pick", type=int, default=0, help="which search hit to take (0 = first)")
    p.add_argument("--dry", action="store_true", help="print the hits and the BibTeX, write nothing")
    a = p.parse_args(argv)
    token = os.environ.get("ADS_API_TOKEN")
    if not token:
        sys.exit("ADS_API_TOKEN is not set")
    if a.key in existing_keys() and not a.dry:
        sys.exit(f"key {a.key} already in refs.bib")
    docs = search(a.query, token)
    if not docs:
        sys.exit("no ADS match")
    for i, d in enumerate(docs):
        mark = "*" if i == a.pick else " "
        print(f"{mark}[{i}] {d['bibcode']}  {d.get('author', ['?'])[0]} ({d['year']}) "
              f"{d.get('pub', '?')} {d.get('volume', '')} {d.get('page', [''])[0]}  "
              f"{d.get('title', ['?'])[0][:90]}")
    d = docs[a.pick]
    bib = bibtex(d["bibcode"], token)
    bib = re.sub(r"^@(\w+)\{[^,]+,", lambda m: f"@{m.group(1)}{{{a.key},", bib.strip(), count=1, flags=re.M)
    if a.dry:
        print(bib)
        return
    with open(REFS, "a") as f:
        f.write("\n" + bib + "\n")
    today = datetime.date.today().isoformat()
    note = a.note or f"{d.get('author', ['?'])[0].split(',')[0]} et al. {d['year']}, {d.get('pub', '')}"
    with open(LOG, "a") as f:
        f.write(f"| {a.key} | {d['bibcode']} | {today} | {note} |\n")
    print(f"added {a.key} <- {d['bibcode']}")


if __name__ == "__main__":
    main()
