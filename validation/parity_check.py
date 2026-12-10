import sys, json, re
sys.path.insert(0, "/home/user/lampcrispr")
from lampcrispr.design import Settings
from lampcrispr import crispr as cr
from lampcrispr.pipeline import run_with_notes

def laad(p):
    s = "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()
    return re.sub(r"[^ACGT]", "", s)

TARGETS = {"demo": "/home/user/lampcrispr/examples/demo_target.fasta",
           "malk": sys.argv[1]}
GEVALLEN = [
    {"placement": "core"},
    {"placement": "loop-replace"},
    {"placement": "core", "min_sites": 3},
    {"placement": "loop-replace", "min_sites": 2},
    {"placement": "core", "pam": "TTTV"},
    {"placement": "core", "reaction_temp": 60},
    {"placement": "loop-replace", "mg": 8.0},
    {"placement": "core", "top": 5},
]

uit = {}
for tn, pad in TARGETS.items():
    seq = laad(pad)
    for g in GEVALLEN:
        lamp = Settings()
        crst = cr.Settings()
        if "min_sites" in g: crst.min_sites = g["min_sites"]
        if "pam" in g: crst.pam = g["pam"]
        if "mg" in g: lamp.mg_mM = g["mg"]
        if "reaction_temp" in g:
            from lampcrispr.design import windows_for_temp
            for f, v in windows_for_temp(lamp, g["reaction_temp"]).items():
                setattr(lamp, f, v)
        sets, notes = run_with_notes(seq, lamp, crst, top=g.get("top", 3),
                                     require_crrna=True,
                                     placement=g["placement"])
        sleutel = f"{tn} #{GEVALLEN.index(g)}"
        uit[sleutel] = {
            "notes": notes,
            "sets": [{"pen": s.penalty, "f3": s.f3.start, "f2": s.f2.start,
                      "f1e": s.f1.end, "b1": s.b1.start, "b2e": s.b2.end,
                      "b3e": s.b3.end,
                      "lf": s.lf.seq if s.lf else None,
                      "lb": s.lb.seq if s.lb else None,
                      "cr": len(s.crispr),
                      "dup": s.duplex.get("dimer_dg") if s.duplex else None,
                      "last": s.duplex.get("dimer_last") if s.duplex else None,
                      "terms": s.score_terms}
                     for s in sets]}
json.dump(uit, open(sys.argv[2], "w"), indent=1, sort_keys=True)
print(f"{len(uit)} gevallen weggeschreven")
