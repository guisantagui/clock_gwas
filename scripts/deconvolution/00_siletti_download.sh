#!/bin/bash -l
################################################################################
# Deconvolution, step 0: download the snRNA-seq reference per region.         #
#                                                                              #
# Siletti et al. 2023, Science, "Transcriptomic diversity of cell types across #
# the adult human brain" (doi 10.1126/science.add7046; Human Brain Cell Atlas  #
# v1.0, CELLxGENE collection 283d65eb-dd53-496d-adb7-7570c7caa443). 10x 3' v3  #
# single-nucleus, 3 male donors aged 29 / 42 / 50, ~100 dissections. CELLxGENE #
# serves one h5ad per dissection: we download only the dissections matching  #
# our harmonised regions (table below; scripts/clock_cv/region_map.csv).       #
#                                                                              #
# Caveats: young/middle-aged donors only (our controls reach 100 y); no white  #
# matter dissection (our white_matter samples get no reference); no frontal    #
# pole (BA10) dissection: frontal_pole uses DLPFC (A46) + orbitofrontal (A14). #
#                                                                              #
# Run on the access node (internet), from the project root, in tmux:          #
#   tmux new-session -d -s siletti "bash scripts/deconvolution/00_siletti_download.sh \
#        2>&1 | tee logs/deconvolution/siletti_download.log"                  #
# Outputs (OUT, default gwas_clock/reference/siletti_2023):                    #
#   collection.json          the CELLxGENE collection record (provenance)     #
#   manifest.tsv             one row per downloaded dataset (version id, url, #
#                            size, cells, title)                              #
#   region_dissections.tsv   our region -> dataset_version_id (a dissection  #
#                            can serve several regions)                       #
#   h5ad/<dataset_version_id>.h5ad                                            #
# Restartable (wget -c); sizes checked against the API (no checksums served). #
################################################################################
set -euo pipefail

OUT=${1:-/scratch/users/gsantamaria/test_large_files/gwas_clock/reference/siletti_2023}
COLL=283d65eb-dd53-496d-adb7-7570c7caa443
API=https://api.cellxgene.cziscience.com/curation/v1/collections/$COLL
mkdir -p "$OUT/h5ad"

# our region <TAB> regular expression on the CELLxGENE dataset title
cat > "$OUT/region_patterns.tsv" <<'EOF'
frontal_cortex	Middle frontal gyrus \(MFG\) - A46$
frontal_pole	Middle frontal gyrus \(MFG\) - A46$|Medial orbitofrontal cortex - A14$
inferior_frontal_gyrus	Inferior frontal gyrus \(IFG\) - Ventrolateral prefrontal cortex - A44-A45$
anterior_cingulate	Cingulate gyrus, rostral \(CgGr\) - Ventral division of MFC - A24$|Rostral gyrus \(RoG\) - Dorsal division of MFC - A32$
posterior_cingulate	Caudal cingulate gyrus \(CgGC\) - A23$|Cingulate gyrus, retrosplenial \(CgGrs\) - A29-A30$
temporal_cortex	Middle Temporal Gyrus - MTG$|Inferior temporal gyrus - ITG$|Superior Temporal Gyrus - STG$|Temporal pole \(TP\) - Temporopolar area - A38$
superior_temporal_gyrus	Superior Temporal Gyrus - STG$
parahippocampal_gyrus	Posterior parahippocampal gyrus \(PPH\) - TH-TL$|Lateral entorhinal cortex - LEC$|Medial entorhinal cortex - MEC$|Perirhinal gyrus \(PRG\) - A35-A36$
parietal_cortex	Supramarginal gyrus \(SMG\) - A40$|Supraparietal lobule \(SPL\) - .* - A5-A7$
hippocampus	^Dissection: (Body|Head|Tail) of hippocampus|^Dissection: Head of hippocampus \(HiH\) - Tail|^Dissection: Tail of Hippocampus
amygdala	^Dissection: Amygdaloid complex
caudate	Body of the Caudate - CaB$
putamen	Basal nuclei \(BN\) - Putamen - Pu$
nucleus_accumbens	Nucleus Accumbens - NAC$
hypothalamus	^Dissection: Hypothalamus \(HTH\)
substantia_nigra	Midbrain \(M\) - Substantia Nigra - SN$|Substantia Nigra, Red Nucleus, and nearby nuclei - SN-RN$
spinal_cord	^Dissection: Spinal cord - SpC$
cerebellum	^Dissection: Cerebellum \(CB\) - (Cerebellar Vermis - CBV|Lateral hemisphere of cerebellum - CBL)$
EOF

# (HTTP/2 responses from the API are sometimes truncated: HTTP/1.1, and retry until the JSON parses)
# An existing complete collection.json is reused (delete it to refresh).
valid() { python3 -I -c 'import json, sys; json.load(open(sys.argv[1]))' "$1" 2>/dev/null; }
if [[ -s $OUT/collection.json ]] && valid "$OUT/collection.json"; then
        echo "using existing $OUT/collection.json"
else for i in 1 2 3 4 5; do
        curl -sS --http1.1 --retry 5 --max-time 300 --compressed "$API" -o "$OUT/collection.json" &&
                python3 -I -c 'import json, sys; json.load(open(sys.argv[1]))' "$OUT/collection.json" 2>/dev/null && break
        echo "collection.json incomplete, retry $i"; sleep 5
        [[ $i == 5 ]] && { echo "could not fetch $API"; exit 1; }
done; fi

# manifest + region map (python standard library only, isolated mode)
python3 -I - "$OUT" <<'PY'
import json, re, sys, os
out = sys.argv[1]
c = json.load(open(os.path.join(out, "collection.json")))
pats = [l.rstrip("\n").split("\t") for l in open(os.path.join(out, "region_patterns.tsv")) if l.strip()]
ds = [d for d in c["datasets"] if d["title"].startswith("Dissection: ")]
rows, regmap = {}, []
for region, pat in pats:
    hit = [d for d in ds if re.search(pat, d["title"])]
    if not hit:
        sys.exit(f"no dissection matches region {region}: {pat}")
    for d in hit:
        h5 = [a for a in d["assets"] if a["filetype"] == "H5AD"][0]
        rows[d["dataset_version_id"]] = (d["dataset_version_id"], h5["url"], h5["filesize"], d["cell_count"], d["title"])
        regmap.append((region, d["dataset_version_id"], d["title"]))
with open(os.path.join(out, "manifest.tsv"), "w") as f:
    f.write("dataset_version_id\turl\tfilesize\tcell_count\ttitle\n")
    for r in rows.values(): f.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(out, "region_dissections.tsv"), "w") as f:
    f.write("region\tdataset_version_id\ttitle\n")
    for r in regmap: f.write("\t".join(r) + "\n")
gb = sum(r[2] for r in rows.values()) / 1e9
print(f"{len(regmap)} region-dissection pairs, {len(rows)} datasets, {gb:.1f} GB, "
      f"{sum(r[3] for r in rows.values()):,} nuclei; collection {c['name']} ({c.get('doi')})")
for region, _ in pats:
    n = [r for r in regmap if r[0] == region]
    print(f"  {region}: {len(n)} dissection(s), {sum(rows[r[1]][3] for r in n):,} nuclei")
PY

# download (4 at a time), then size check
tail -n +2 "$OUT/manifest.tsv" | cut -f1,2 |
        xargs -P 4 -L 1 sh -c 'wget -q -c -O "$0/h5ad/$1.h5ad" "$2" && echo "$(date "+%F %T") done $1"' "$OUT"

bad=0
while IFS=$'\t' read -r id url size cells title; do
        got=$(stat -c %s "$OUT/h5ad/$id.h5ad" 2>/dev/null || echo 0)
        if [[ $got != "$size" ]]; then echo "SIZE MISMATCH $id ($got vs $size): $title"; bad=1; fi
done < <(tail -n +2 "$OUT/manifest.tsv")
(( bad == 0 )) || { echo "size check FAILED (delete those files and rerun)"; exit 1; }
echo "$(date '+%F %T') all $(($(wc -l < "$OUT/manifest.tsv") - 1)) files downloaded, sizes ok"
