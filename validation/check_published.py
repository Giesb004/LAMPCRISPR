#!/usr/bin/env python3
"""Toetst gepubliceerde LAMP-primersets aan de criteria van dit programma.

Invoer is een JSON-bestand met sets die al op hun doelsequentie zijn gelegd
(zie harvest.py). Per set wordt gerapporteerd welke criteria wel en niet
gehaald worden, zodat zichtbaar is waar de vensters hier strenger of ruimer
zijn dan de gepubliceerde praktijk.

    python3 validation/check_published.py sets.json
    python3 validation/check_published.py sets.json --mg 8 --dntp 1.4
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lampcrispr.design import Settings as LampSettings       # noqa: E402
from lampcrispr.thermo import dg_end, gc_percent, max_homopolymer, tm  # noqa: E402

# welk Tm-venster hoort bij welke primer
VENSTER = {"F3": "tm_outer", "B3": "tm_outer",
           "F2": "tm_mid", "B2": "tm_mid",
           "F1c": "tm_inner", "B1c": "tm_inner",
           "LF": "tm_loop", "LB": "tm_loop"}


def afstanden(r: dict) -> dict:
    """Afstanden uit de regio-coordinaten, zoals het programma ze definieert."""
    d = {
        "gat F3-F2": r["F2"][0] - r["F3"][1],
        "F2-F1c": r["F1"][1] - r["F2"][0],
        "B1c-B2": r["B2"][1] - r["B1"][0],
        "gat B2-B3": r["B3"][0] - r["B2"][1],
        "F2-B2": r["B2"][1] - r["F2"][0],
        "core F1c-B1c": r["B1"][0] - r["F1"][1],
        "F3-B3": r["B3"][1] - r["F3"][0],
    }
    d["loopruimte F"] = r["F1"][0] - r["F2"][1]
    d["loopruimte B"] = r["B2"][0] - r["B1"][1]
    return d


def toets_afstanden(d: dict, st: LampSettings) -> list[tuple]:
    regels = [
        ("gat F3-F2", d["gat F3-F2"], st.gap_f3_f2),
        ("F2-F1c", d["F2-F1c"], st.f2_to_f1),
        ("B1c-B2", d["B1c-B2"], st.f2_to_f1),
        ("gat B2-B3", d["gat B2-B3"], st.gap_f3_f2),
        ("F2-B2", d["F2-B2"], st.amplicon),
        ("core F1c-B1c", d["core F1c-B1c"], st.core),
        ("F3-B3", d["F3-B3"], (0, st.max_f3_b3)),
    ]
    return [(nm, w, v, v[0] <= w <= v[1]) for nm, w, v in regels]


def toets_oligos(oligos: dict, st: LampSettings, cond: dict) -> list[tuple]:
    uit = []
    for nm, s in oligos.items():
        if not s or nm in ("FIP", "BIP"):
            continue
        veld = VENSTER.get(nm)
        if not veld:
            continue
        venster = getattr(st, veld)
        t = tm(s, cond["dnac"], cond["na"], cond["mg"], cond["dntp"])
        gc = gc_percent(s)
        hp = max_homopolymer(s)
        # Bij F1c/B1c telt het 5'-eind (dat vormt de lus in FIP/BIP); bij de
        # rest het 3'-eind, dat verlengd wordt. Zo toetst het programma ook.
        if nm in ("F1c", "B1c"):
            dg = dg_end(s, three_prime=False)
            dg_ok = dg <= st.dg_end5_max
        else:
            dg = dg_end(s)
            dg_ok = dg <= st.dg_end_max
        uit.append((nm, len(s), t, gc, dg, hp,
                    venster[0] <= t <= venster[1],
                    st.gc[0] <= gc <= st.gc[1],
                    dg_ok,
                    hp <= st.max_homopolymer))
    return uit


def main(argv=None) -> int:
    p = argparse.ArgumentParser()
    p.add_argument("sets")
    p.add_argument("--na", type=float, default=50.0)
    p.add_argument("--mg", type=float, default=0.0)
    p.add_argument("--dntp", type=float, default=0.0)
    p.add_argument("--dnac", type=float, default=250.0)
    p.add_argument("--quiet", action="store_true")
    a = p.parse_args(argv)
    cond = {"na": a.na, "mg": a.mg, "dntp": a.dntp, "dnac": a.dnac}

    st = LampSettings()
    sets = json.load(open(a.sets))
    print(f"{len(sets)} gepubliceerde sets, getoetst bij "
          f"Na+ {a.na:.0f} mM, Mg2+ {a.mg:.1f} mM, dNTP {a.dntp:.1f} mM\n")

    fouten = Counter()
    tm_waarden = {k: [] for k in ("F3", "B3", "F2", "B2", "F1c", "B1c", "LF", "LB")}
    afst_waarden = {}
    volledig_ok = 0

    for s in sets:
        d = afstanden(s["regios"])
        ta = toets_afstanden(d, st)
        to = toets_oligos(s["oligos"], st, cond)
        for nm, w, v, ok in ta:
            if not ok:
                fouten[nm] += 1
            afst_waarden.setdefault(nm, []).append(w)
        for row in to:
            nm = row[0]
            tm_waarden[nm].append(row[2])
            if not row[6]:
                fouten[f"Tm {nm}"] += 1
            if not row[7]:
                fouten[f"GC {nm}"] += 1
            if not row[8]:
                fouten[("5'dG " if nm in ("F1c", "B1c") else "3'dG ") + nm] += 1
            if not row[9]:
                fouten[f"homopolymeer {nm}"] += 1
        alles = all(x[3] for x in ta) and all(all(r[6:]) for r in to)
        volledig_ok += alles
        if not a.quiet:
            vlag = "voldoet volledig" if alles else "wijkt af"
            print(f"  {s['accessie']:14s} {vlag:17s} {s['titel'][:52]}")
            if not alles:
                mis = [f"{nm} {w} (venster {v[0]}-{v[1]})"
                       for nm, w, v, ok in ta if not ok]
                mis += [f"Tm {r[0]} {r[2]:.1f}" for r in to if not r[6]]
                mis += [f"GC {r[0]} {r[3]:.0f}%" for r in to if not r[7]]
                print("      " + "; ".join(mis[:6]))

    print(f"\n{volledig_ok} van de {len(sets)} sets voldoet aan alle criteria\n")
    print("Vaakst overschreden criteria:")
    for nm, c in fouten.most_common(12):
        print(f"   {nm:16s} {c:3d}x  ({100*c/len(sets):.0f}% van de sets)")

    print("\nWat de gepubliceerde sets feitelijk doen:")
    for nm in ("gat F3-F2", "F2-F1c", "B1c-B2", "gat B2-B3", "F2-B2",
               "core F1c-B1c", "F3-B3", "loopruimte F", "loopruimte B"):
        v = afst_waarden.get(nm) or [d.get(nm) for d in
                                     (afstanden(x["regios"]) for x in sets)]
        v = [x for x in v if x is not None]
        if not v:
            continue
        v.sort()
        print(f"   {nm:16s} min {v[0]:4d}  mediaan {v[len(v)//2]:4d}  max {v[-1]:4d}")

    print("\nTm-verdeling per primer (huidige condities):")
    for nm, v in tm_waarden.items():
        if not v:
            continue
        v.sort()
        venster = getattr(st, VENSTER[nm])
        print(f"   {nm:4s} min {v[0]:5.1f}  mediaan {v[len(v)//2]:5.1f}  "
              f"max {v[-1]:5.1f}   venster hier {venster[0]:.0f}-{venster[1]:.0f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
