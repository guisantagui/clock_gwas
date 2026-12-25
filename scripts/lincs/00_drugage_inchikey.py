"""LINCS, step 0: InChIKey of every DrugAge compound, from PubChem by name.

DrugAge gives compound names only; LINCS gives an InChIKey per compound. The name is looked up
in PubChem (PUG REST, name -> InChIKey of the first matching compound). Compounds are then
matched to LINCS on the first block of the InChIKey (14 characters: the molecular skeleton,
ignoring stereochemistry, isotopes and charge), in 04_drugage_enrichment.R.

Mixtures, extracts and names PubChem does not know get an empty key (they stay matchable by
name). Polite rate: 4 requests per second. Output: data/lincs/drugage_inchikey.tsv
(compound_name, inchikey, status).
  python3 scripts/lincs/00_drugage_inchikey.py        (standard library only; resumes)
"""
import csv, json, os, sys, time, urllib.parse, urllib.request, urllib.error

src = sys.argv[1] if len(sys.argv) > 1 else "data/lincs/drugage.csv"
out = sys.argv[2] if len(sys.argv) > 2 else "data/lincs/drugage_inchikey.tsv"
names = sorted({r["compound_name"].strip() for r in csv.DictReader(open(src, encoding="utf-8", errors="replace"))})
done = {}
if os.path.exists(out):
    done = {r["compound_name"]: r for r in csv.DictReader(open(out), delimiter="\t")}
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["compound_name", "inchikey", "status"])
    for i, n in enumerate(names):
        if n in done and done[n]["status"] != "error":
            w.writerow([n, done[n]["inchikey"], done[n]["status"]]); continue
        url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s/property/InChIKey/JSON" % urllib.parse.quote(n, safe="")
        key, status = "", "error"
        for attempt in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=30) as r:
                    key = json.load(r)["PropertyTable"]["Properties"][0]["InChIKey"]; status = "found"; break
            except urllib.error.HTTPError as e:
                if e.code == 404: status = "not_found"; break
                time.sleep(2 * (attempt + 1))
            except Exception:
                time.sleep(2 * (attempt + 1))
        w.writerow([n, key, status]); fh.flush()
        time.sleep(0.25)
        if (i + 1) % 100 == 0: print("%d / %d" % (i + 1, len(names)), flush=True)
print("done:", out)
