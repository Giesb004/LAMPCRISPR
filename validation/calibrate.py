#!/usr/bin/env python3
"""Meet de verdelingen waar de LAMP-score op geijkt is.

De score in `lampcrispr/design.py` werkt met banden: binnen de band kost een
maat niets, daarbuiten loopt de straf lineair op. De banden hier zijn p25-p75
van de gepubliceerde praktijk, de randen p5-p95. Dit script rekent die
getallen opnieuw uit, zodat de waarden in `Settings` naar een meting te
herleiden zijn in plaats van naar een vuistregel.

    python3 validation/calibrate.py validation/published_sets.json
    python3 validation/calibrate.py validation/published_sets.json --python

Met --python komt de uitvoer eruit als de regels die in Settings horen.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lampcrispr.design import Settings                                # noqa: E402
from lampcrispr.thermo import (dg_end, dimer_count, dimer_dg,        # noqa: E402
                               gc_percent, hairpin_3p_dg,
                               hairpin_count, hairpin_dg, tm)

ROL = {"F3": "outer", "B3": "outer", "F2": "mid", "B2": "mid",
       "F1c": "inner", "B1c": "inner", "LF": "loop", "LB": "loop"}
BUIS = ("F3", "B3", "FIP", "BIP", "LF", "LB")


def kwantiel(v: list[float], p: float) -> float:
    """Lineair geinterpoleerd kwantiel; hetzelfde recept als numpy's default."""
    v = sorted(v)
    i = (len(v) - 1) * p
    lo = int(i)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


def band(v: list[float]) -> tuple[float, float, float, float]:
    """(vrij_lo, vrij_hi, rand_lo, rand_hi) = (p25, p75, p5, p95)."""
    return (round(kwantiel(v, .25), 1), round(kwantiel(v, .75), 1),
            round(kwantiel(v, .05), 1), round(kwantiel(v, .95), 1))


def verzamel(pad: str) -> dict[str, list[float]]:
    st = Settings()
    pub = json.load(open(pad))
    uit: dict[str, list[float]] = {}

    def voeg(k, x):
        uit.setdefault(k, []).append(float(x))

    for p in pub:
        for naam, s in (p.get("oligos") or {}).items():
            if naam not in ROL or not s:
                continue
            r = ROL[naam]
            voeg(f"tm_{r}", st.tm_of(s, r))
            voeg(f"len_{r}", len(s))
            voeg("gc", gc_percent(s))
            # bij de reactietemperatuur en over st.dg_end_len nt, zoals
            # de zoeker ze ook rekent
            if naam in ("F1c", "B1c"):
                voeg("dg5_inner", dg_end(s, st.dg_end_len, False, st.dg_temp))
            else:
                voeg("dg3", dg_end(s, st.dg_end_len, True, st.dg_temp))

        o = p.get("oligos") or {}
        if all(o.get(k) for k in ("F1c", "F2", "B1c", "B2")):
            # Hoeveel ligt de binnenste primer boven de middelste, binnen
            # dezelfde set? De F1c:F1-steel van de dumbbell moet bij 65 C
            # dicht blijven; een absolute band zegt daar niets over, want
            # binnen de band is elke plek even goed.
            # elke primer op zijn eigen werkconcentratie, want juist dat
            # verschil (factor 8 tussen FIP/BIP en F3/B3) maakt de ladder
            voeg("tm_gap_f", st.tm_of(o["F1c"], "inner") - st.tm_of(o["F2"], "mid"))
            voeg("tm_gap_b", st.tm_of(o["B1c"], "inner") - st.tm_of(o["B2"], "mid"))
            if o.get("F3") and o.get("B3"):
                # De sterkste relatie van allemaal: in 41 sets ligt F3 nooit
                # boven F1c (0/41) en B3 vrijwel nooit boven B1c (1/41).
                voeg("tm_gap_of", st.tm_of(o["F1c"], "inner") - st.tm_of(o["F3"], "outer"))
                voeg("tm_gap_ob", st.tm_of(o["B1c"], "inner") - st.tm_of(o["B3"], "outer"))
            # Symmetrie binnen een paar. NEB: "the Tm of core LAMP primer
            # pairs such as F2/B2, F1c/B1c, and F3/B3 should be closely
            # related". De absolute banden zeggen daar niets over: F1c op
            # 59,4 en B1c op 63,2 vallen allebei binnen de inner-band.
            voeg("tm_sym_inner",
                 abs(st.tm_of(o["F1c"], "inner") - st.tm_of(o["B1c"], "inner")))
            voeg("tm_sym_mid",
                 abs(st.tm_of(o["F2"], "mid") - st.tm_of(o["B2"], "mid")))
            if o.get("F3") and o.get("B3"):
                voeg("tm_sym_outer",
                     abs(st.tm_of(o["F3"], "outer") - st.tm_of(o["B3"], "outer")))
            if o.get("LF") and o.get("LB"):
                voeg("tm_sym_loop",
                     abs(st.tm_of(o["LF"], "loop") - st.tm_of(o["LB"], "loop")))
            if o.get("LF"):
                voeg("tm_gap_lf", st.tm_of(o["LF"], "loop") - st.tm_of(o["F2"], "mid"))
            if o.get("LB"):
                voeg("tm_gap_lb", st.tm_of(o["LB"], "loop") - st.tm_of(o["B2"], "mid"))

        r = p.get("regios") or {}
        if {"F1", "F2", "F3", "B1", "B2", "B3"} <= set(r):
            # De literatuurmaat voor F2->F1c loopt van het 5'-eind van F2 tot
            # het 5'-eind van de F1c-REGIO op het template (niet tot het verre
            # eind van de primer): dat is wat de 40-60 nt van Eiken meet.
            voeg("f2f1_f", r["F1"][0] - r["F2"][0])
            voeg("f2f1_b", r["B2"][1] - r["B1"][1])
            voeg("gap_f", r["F2"][0] - r["F3"][1])
            voeg("gap_b", r["B3"][0] - r["B2"][1])
            voeg("amplicon", r["B2"][1] - r["F2"][0])
            voeg("f3b3", r["B3"][1] - r["F3"][0])
            voeg("core", r["B1"][0] - r["F1"][1])
            voeg("loop_room", r["F1"][0] - r["F2"][1])
            voeg("loop_room", r["B2"][0] - r["B1"][1])

        buis = {k: v for k, v in (p.get("oligos") or {}).items()
                if k in BUIS and v}
        if len(buis) >= 4:
            # alles bij de reactietemperatuur, niet bij 37 C
            T = st.dg_temp
            paren = list(itertools.combinations_with_replacement(sorted(buis), 2))
            ds = [dimer_dg(buis[a], buis[b], temp_c=T)[1] for a, b in paren]
            voeg("dimer", min(ds))
            voeg("dimer_load",
                 sum(d for d in ds if d <= st.dimer_load_drempel) / len(ds))
            voeg("hairpin", min(hairpin_dg(v, temp_c=T) for v in buis.values()))
            voeg("hairpin_3p",
                 min(hairpin_3p_dg(v, temp_c=T) for v in buis.values()))
            voeg("hairpin_count",
                 sum(hairpin_count(v, st.structuur_drempel, temp_c=T)
                     for v in buis.values()))
            voeg("dimer_count",
                 sum(dimer_count(buis[a], buis[b], st.structuur_drempel,
                                 temp_c=T) for a, b in paren))
    return uit


# welke gemeten reeks hoort bij welk veld in Settings
VELDEN = [
    ("band_tm_outer", "tm_outer"), ("band_tm_mid", "tm_mid"),
    ("band_tm_inner", "tm_inner"), ("band_tm_loop", "tm_loop"),
    ("band_len_outer", "len_outer"), ("band_len_mid", "len_mid"),
    ("band_len_inner", "len_inner"), ("band_len_loop", "len_loop"),
    ("band_gc", "gc"),
    ("band_f2f1_f", "f2f1_f"), ("band_f2f1_b", "f2f1_b"),
    ("band_gap_f", "gap_f"), ("band_gap_b", "gap_b"),
    ("band_loop_room", "loop_room"), ("band_amplicon", "amplicon"),
    ("band_f3b3", "f3b3"),
]
# De core en het gat F3-F2 kunnen niet onder nul, en nul is er de beste
# waarde: daar hoort geen ondergrens-straf bij. De band loopt dus van 0 tot
# p75, met de rand op p95.
VANAF_NUL = [("band_core", "core")]
# De Tm-sprong van mid naar inner heeft geen bovengrens: groter is niet
# aantoonbaar slechter, en hoe hoog F1c mag worden begrenst band_tm_inner al.
# De band loopt dus van p25 tot open, met de rand op p5.
EENZIJDIG_OMHOOG = [("band_tm_gap_f", "tm_gap_f"),
                    ("band_tm_gap_b", "tm_gap_b"),
                    ("band_tm_gap_of", "tm_gap_of"),
                    ("band_tm_gap_ob", "tm_gap_ob"),
                    ("band_tm_gap_lf", "tm_gap_lf"),
                    ("band_tm_gap_lb", "tm_gap_lb")]
# Voor dimeren en haarspelden geldt: minder negatief is altijd goed, dus de
# band loopt van de mediaan (p50) tot 0 en de rand ligt op p5.
EENZIJDIG = [("band_dimer", "dimer"), ("band_dimer_load", "dimer_load"),
             ("band_hairpin", "hairpin"), ("band_hairpin_3p", "hairpin_3p")]
# Eindstabiliteit: negatiever is beter, maar alleen tot waar de praktijk gaat.
# Band van p75 (de minst stabiele helft) omlaag open, rand op p95.
VANAF_P75 = [("band_dg3", "dg3"), ("band_dg5", "dg5_inner")]
# Tellingen: nul is het beste, de band loopt van 0 tot p75 met de rand op p95.
TELLINGEN = [("band_hairpin_count", "hairpin_count"),
             ("band_dimer_count", "dimer_count"),
             # Symmetrie: nul is het beste, band van 0 tot p75, rand op p95.
             ("band_tm_sym_inner", "tm_sym_inner"),
             ("band_tm_sym_mid", "tm_sym_mid"),
             ("band_tm_sym_outer", "tm_sym_outer"),
             ("band_tm_sym_loop", "tm_sym_loop")]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("sets", nargs="?",
                    default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                         "published_sets.json"))
    ap.add_argument("--python", action="store_true",
                    help="druk de regels af zoals ze in Settings horen")
    args = ap.parse_args()

    data = verzamel(args.sets)
    st = Settings()

    if not args.python:
        print(f"{'reeks':14s} {'n':>4s} {'p5':>8s} {'p25':>8s} {'p50':>8s} "
              f"{'p75':>8s} {'p95':>8s} {'min':>8s} {'max':>8s}")
        for k in sorted(data):
            v = data[k]
            print(f"{k:14s} {len(v):4d} " + " ".join(
                f"{kwantiel(v, p):8.1f}" for p in (.05, .25, .5, .75, .95))
                + f" {min(v):8.1f} {max(v):8.1f}")
        print()

    regels = []
    for veld, reeks in VELDEN:
        if reeks not in data:
            continue
        regels.append((veld, band(data[reeks])))
    for veld, reeks in VANAF_NUL:
        if reeks not in data:
            continue
        v = data[reeks]
        regels.append((veld, (0.0, round(kwantiel(v, .75), 1),
                              0.0, round(kwantiel(v, .95), 1))))
    for veld, reeks in EENZIJDIG_OMHOOG:
        if reeks not in data:
            continue
        v = data[reeks]
        regels.append((veld, (round(kwantiel(v, .25), 1), 99.0,
                              round(kwantiel(v, .05), 1), 99.0)))
    for veld, reeks in TELLINGEN:
        if reeks not in data:
            continue
        v = data[reeks]
        regels.append((veld, (0.0, round(kwantiel(v, .75), 1),
                              0.0, round(kwantiel(v, .95), 1))))
    for veld, reeks in VANAF_P75:
        if reeks not in data:
            continue
        v = data[reeks]
        regels.append((veld, (-99.0, round(kwantiel(v, .75), 1),
                              -99.0, round(kwantiel(v, .95), 1))))
    for veld, reeks in EENZIJDIG:
        if reeks not in data:
            continue
        v = data[reeks]
        regels.append((veld, (round(kwantiel(v, .5), 1), 0.0,
                              round(kwantiel(v, .05), 1), 0.0)))

    # Velden waar we bewust van de meting afwijken, met de reden erbij. De
    # gepubliceerde praktijk zegt wat mensen doen; waar NEB het gemeten heeft,
    # wint de meting.
    BEWUST_ANDERS = {
        "band_amplicon":
            "NEB meet dat F2-B2 boven 160 bp trager is (tot 8 min) en minder "
            "gevoelig; wij volgen 120-160 in plaats van p25-p75 (145-164).",
        "band_tm_loop":
            "NEB meet dat loop-primers met Tm 64-66 C sneller en gevoeliger "
            "zijn dan 60-66; de praktijk zet ze lager. Vertaald naar onze "
            "werkconcentratie is dat de inner-band min 1,78 C.",
        "band_gap_f":
            "NEB geeft 0-60 als standaard en noemt 40-60 optimum, de praktijk "
            "mediaan 3. Zonder meting die dat beslecht sturen we binnen 0-60 "
            "niet.",
        "band_gap_b": "idem band_gap_f.",
        "band_tm_gap_lf":
            "De absolute loop-band legt NEB's eis al vast; dit is alleen nog "
            "een rem op een loop-primer onder zijn eigen middelste primer.",
        "band_tm_gap_lb": "idem band_tm_gap_lf.",
    }

    afwijking = 0
    for veld, nieuw in regels:
        huidig = tuple(getattr(st, veld)) if hasattr(st, veld) else None
        merk = ""
        if huidig is not None and tuple(round(x, 1) for x in huidig) != nieuw:
            if veld in BEWUST_ANDERS:
                merk = f"   (bewust {huidig}: {BEWUST_ANDERS[veld]})"
            else:
                merk = f"   <-- staat nu op {huidig}"
                afwijking += 1
        if args.python:
            print(f"    {veld}: tuple = {nieuw}{merk}")
        else:
            print(f"  {veld:18s} = {nieuw}{merk}")
    if afwijking:
        print(f"\n{afwijking} veld(en) wijken af van wat in Settings staat.")
        return 1
    print("\nSettings komt overeen met de meting, op de bewuste afwijkingen na.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
