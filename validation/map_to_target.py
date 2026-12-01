"""Legt geoogste primersets op hun doelsequentie en leidt de regio's af."""
import json, os, re, sys, time, urllib.request
sys.path.insert(0, "/home/user/lampcrispr")
from lampcrispr.thermo import revcomp

EF = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
      "&rettype=fasta&retmode=text&tool=lampcrispr-design&id=")
CACHE = sys.argv[3]

def haal(acc):
    pad = os.path.join(CACHE, acc.replace("/", "_") + ".fa")
    if os.path.exists(pad):
        return open(pad).read()
    try:
        txt = urllib.request.urlopen(EF + acc, timeout=120).read().decode("utf-8", "replace")
    except Exception:
        return ""
    if not txt.startswith(">"):
        return ""
    open(pad, "w").write(txt)
    time.sleep(0.4)
    return txt

def plat(fa):
    return "".join(l.strip() for l in fa.splitlines() if not l.startswith(">")).upper()

def splits(oligo, seq, eerste_rc):
    """FIP = F1c+F2 (eerste helft revcomp) of BIP = B1c+B2 (tweede helft revcomp).

    Meerdere splitspunten kunnen toevallig allebei in het target voorkomen;
    kies daarom het punt met de meest geloofwaardige helften (17-25 nt) in
    plaats van het eerste dat past.
    """
    kandidaten = []
    for k in range(15, len(oligo) - 14):
        a, b = oligo[:k], oligo[k:]
        pa = seq.find(revcomp(a)) if eerste_rc else seq.find(a)
        if pa < 0:
            continue
        pb = seq.find(b) if eerste_rc else seq.find(revcomp(b))
        if pb < 0:
            continue
        straf = (max(0, 17 - len(a)) + max(0, len(a) - 25)
                 + max(0, 17 - len(b)) + max(0, len(b) - 25)
                 + abs(len(a) - len(b)) * 0.1)
        kandidaten.append((straf, a, b, pa, pa + len(a), pb, pb + len(b)))
    if not kandidaten:
        return None
    kandidaten.sort(key=lambda x: x[0])
    return kandidaten[0][1:]

def probeer(seq, pr):
    for f3 in pr.get("F3", []):
        i3 = seq.find(f3)
        if i3 < 0:
            continue
        for b3 in pr.get("B3", []):
            j3 = seq.find(revcomp(b3))
            if j3 < 0 or not (i3 < j3 < i3 + 600):
                continue
            venster = seq[i3:j3 + len(b3)]
            for fip in pr.get("FIP", []):
                f = splits(fip, venster, True)
                if not f:
                    continue
                for bip in pr.get("BIP", []):
                    b = splits(bip, venster, False)
                    if not b:
                        continue
                    r = {"F3": (0, len(f3)),
                         "F2": (f[4], f[5]), "F1": (f[2], f[3]),
                         "B1": (b[2], b[3]), "B2": (b[4], b[5]),
                         "B3": (len(venster) - len(b3), len(venster))}
                    if not (r["F3"][1] <= r["F2"][0] < r["F1"][1] <= r["B1"][0]
                            < r["B2"][1] <= r["B3"][0]):
                        continue
                    # geloofwaardigheidscontrole: anders is de set verkeerd gelegd
                    if len(venster) > 400:
                        continue
                    if any(not (15 <= b2 - a2 <= 30) for a2, b2 in
                           (r["F3"], r["F2"], r["F1"], r["B1"], r["B2"], r["B3"])):
                        continue
                    for nm, oli in (("LF", pr.get("LF", [])), ("LB", pr.get("LB", []))):
                        for lo in oli:
                            p = venster.find(revcomp(lo)) if nm == "LF" else venster.find(lo)
                            if p >= 0:
                                r[nm] = (p, p + len(lo))
                                break
                    return venster, r, {"F3": f3, "B3": b3, "FIP": fip, "BIP": bip,
                                        "F1c": f[0], "F2": f[1], "B1c": b[0], "B2": b[1],
                                        "LF": pr.get("LF", [None])[0],
                                        "LB": pr.get("LB", [None])[0]}
    return None

arts = json.load(open(sys.argv[1]))
ok = []
for a in arts:
    for acc in a["accessies"]:
        fa = haal(acc)
        if not fa:
            continue
        seq = plat(fa)
        if len(seq) > 12_000_000:
            continue
        res = probeer(seq, a["primers"])
        if res:
            venster, regios, oligos = res
            kop = fa.splitlines()[0][1:90]
            ok.append({"titel": a["titel"], "accessie": acc, "bron": kop,
                       "venster": venster, "regios": {k: list(v) for k, v in regios.items()},
                       "oligos": oligos})
            print(f"  gelukt: {acc[:14]:14s} {a['titel'][:58]}")
            break
print(f"\n{len(ok)} sets op hun doelsequentie gelegd")
json.dump(ok, open(sys.argv[2], "w"), indent=1)
