#!/usr/bin/env python3
"""Geeft de LAMP-score van dit programma aan 41 gepubliceerde sets.

De score hoort te zeggen hoe goed een set is als LAMP-set. De enige harde
toets die we daarvoor hebben, is of sets die aantoonbaar werken er laag
uitkomen. Dit script rekent de score van elke gepubliceerde set uit met
precies dezelfde banden als de zoeker, en laat per set zien welke termen
meebetalen.

    python3 validation/score_published.py
    python3 validation/score_published.py --per-term

Let op wat dit wel en niet is. Het vergelijkt gepubliceerde sets met de
schaal van de score, niet met de sets die het programma op hetzelfde target
zou vinden - daarvoor zouden de doelsequenties nodig zijn, en die staan niet
in published_sets.json (alleen het accessienummer). Een lage score hier
betekent dus: deze set zou in onze ranglijst bovenaan kunnen staan, niet:
deze set wint van alles wat wij zelf vinden.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lampcrispr.design import ROL_VAN, Settings, band_pen                # noqa: E402
from lampcrispr.thermo import (dimer_count, dimer_dg, gc_percent,      # noqa: E402
                               hairpin_3p_dg, hairpin_count,
                               hairpin_dg, tm)

BUIS = ("F3", "B3", "FIP", "BIP", "LF", "LB")
PRIMER = {"F3": "F3", "B3": "B3", "F2": "F2", "B2": "B2",
          "F1c": "F1", "B1c": "B1", "LF": "LF", "LB": "LB"}


def score(p: dict, st: Settings) -> tuple[float, dict] | None:
    """Dezelfde termen als design() en duplex_penalty(), op een hele set."""
    r = p.get("regios") or {}
    o = p.get("oligos") or {}
    if not {"F1", "F2", "F3", "B1", "B2", "B3"} <= set(r):
        return None
    term: dict[str, float] = {}

    for naam, veld in PRIMER.items():
        s = o.get(naam)
        if not s:
            continue
        rol = ROL_VAN[veld]
        t = st.tm_of(s, rol)
        term["Tm"] = term.get("Tm", 0.0) + band_pen(
            t, *getattr(st, "band_tm_" + rol), st.w_tm)
        term["lengte"] = term.get("lengte", 0.0) + band_pen(
            len(s), *getattr(st, "band_len_" + rol), st.w_len)
        term["GC"] = term.get("GC", 0.0) + band_pen(
            gc_percent(s), *st.band_gc, st.w_gc)

    if all(o.get(k) for k in ("F1c", "F2", "B1c", "B2")):
        # elke primer op zijn eigen werkconcentratie
        ti = lambda x: st.tm_of(x, "inner")    # noqa: E731
        tm_ = lambda x: st.tm_of(x, "mid")     # noqa: E731
        to = lambda x: st.tm_of(x, "outer")    # noqa: E731
        tl = lambda x: st.tm_of(x, "loop")     # noqa: E731
        term["Tm-symmetrie"] = (
            band_pen(abs(ti(o["F1c"]) - ti(o["B1c"])), *st.band_tm_sym_inner,
                     st.w_tm_sym)
            + band_pen(abs(tm_(o["F2"]) - tm_(o["B2"])), *st.band_tm_sym_mid,
                       st.w_tm_sym))
        if o.get("F3") and o.get("B3"):
            term["Tm-symmetrie"] += band_pen(
                abs(to(o["F3"]) - to(o["B3"])), *st.band_tm_sym_outer,
                st.w_tm_sym)
        if o.get("LF") and o.get("LB"):
            term["Tm-symmetrie"] += band_pen(
                abs(tl(o["LF"]) - tl(o["LB"])), *st.band_tm_sym_loop,
                st.w_tm_sym)

        term["Tm-ladder"] = (
            band_pen(ti(o["F1c"]) - tm_(o["F2"]), *st.band_tm_gap_f, st.w_tm_gap)
            + band_pen(ti(o["B1c"]) - tm_(o["B2"]), *st.band_tm_gap_b,
                       st.w_tm_gap))
        if o.get("F3") and o.get("B3"):
            term["Tm-ladder"] += (
                band_pen(ti(o["F1c"]) - to(o["F3"]), *st.band_tm_gap_of,
                         st.w_tm_gap)
                + band_pen(ti(o["B1c"]) - to(o["B3"]), *st.band_tm_gap_ob,
                           st.w_tm_gap))
        if o.get("LF"):
            term["Tm-ladder"] += band_pen(tl(o["LF"]) - tm_(o["F2"]),
                                          *st.band_tm_gap_lf, st.w_tm_gap)
        if o.get("LB"):
            term["Tm-ladder"] += band_pen(tl(o["LB"]) - tm_(o["B2"]),
                                          *st.band_tm_gap_lb, st.w_tm_gap)

    term["F2-F1c"] = (band_pen(r["F1"][0] - r["F2"][0], *st.band_f2f1_f, st.w_f2f1)
                      + band_pen(r["B2"][1] - r["B1"][1], *st.band_f2f1_b, st.w_f2f1))
    term["gat F3/B3"] = (band_pen(r["F2"][0] - r["F3"][1], *st.band_gap_f, st.w_gap)
                         + band_pen(r["B3"][0] - r["B2"][1], *st.band_gap_b, st.w_gap))
    term["lusruimte"] = (band_pen(r["F1"][0] - r["F2"][1], *st.band_loop_room,
                                  st.w_loop_room)
                         + band_pen(r["B2"][0] - r["B1"][1], *st.band_loop_room,
                                    st.w_loop_room))
    term["amplicon"] = band_pen(r["B2"][1] - r["F2"][0], *st.band_amplicon,
                                st.w_amplicon)
    term["F3-B3"] = band_pen(r["B3"][1] - r["F3"][0], *st.band_f3b3, st.w_f3b3)
    term["core"] = band_pen(r["B1"][0] - r["F1"][1], *st.band_core, st.w_core)

    buis = {k: v for k, v in o.items() if k in BUIS and v}
    if len(buis) >= 4:
        T = st.dg_temp                      # alles bij de reactietemperatuur
        paren = list(itertools.combinations_with_replacement(sorted(buis), 2))
        ds = [dimer_dg(buis[a], buis[b], temp_c=T)[1] for a, b in paren]
        last = sum(d for d in ds if d <= st.dimer_load_drempel) / len(ds)
        n_dim = sum(dimer_count(buis[a], buis[b], st.structuur_drempel, temp_c=T)
                    for a, b in paren)
        n_hp = sum(hairpin_count(v, st.structuur_drempel, temp_c=T)
                   for v in buis.values())
        term["dimeer"] = (band_pen(min(ds), *st.band_dimer, st.w_dimer)
                          + band_pen(last, *st.band_dimer_load, st.w_dimer_load)
                          + band_pen(n_dim, *st.band_dimer_count,
                                     st.w_dimer_count))
        term["haarspeld"] = (
            band_pen(min(hairpin_dg(v, temp_c=T) for v in buis.values()),
                     *st.band_hairpin, st.w_hairpin)
            + band_pen(n_hp, *st.band_hairpin_count, st.w_hairpin_count))
        term["3'-haarspeld"] = band_pen(
            min(hairpin_3p_dg(v, temp_c=T) for v in buis.values()),
            *st.band_hairpin_3p, st.w_hairpin_3p)
    return round(sum(term.values()), 3), term


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("sets", nargs="?",
                    default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                         "published_sets.json"))
    ap.add_argument("--per-term", action="store_true",
                    help="laat zien welke termen de score opmaken")
    args = ap.parse_args()

    st = Settings()
    pub = json.load(open(args.sets))
    uit = []
    for p in pub:
        res = score(p, st)
        if res:
            uit.append((res[0], res[1], p["titel"][:48]))
    uit.sort(key=lambda t: (t[0], t[2]))

    print(f"{len(uit)} van de {len(pub)} sets zijn volledig genoeg om te scoren.\n")
    print(f"  {'score':>7s}  set")
    for sc, _, titel in uit:
        print(f"  {sc:7.2f}  {titel}")

    v = sorted(x[0] for x in uit)
    def q(p):
        i = (len(v) - 1) * p; lo = int(i); hi = min(lo + 1, len(v) - 1)
        return v[lo] + (v[hi] - v[lo]) * (i - lo)
    print(f"\n  mediaan {q(.5):.2f}   p25 {q(.25):.2f}   p75 {q(.75):.2f}   "
          f"min {v[0]:.2f}   max {v[-1]:.2f}")

    if args.per_term:
        namen = sorted({k for _, t, _ in uit for k in t})
        print(f"\n  gemiddelde bijdrage per term:")
        for n in namen:
            g = sum(t.get(n, 0.0) for _, t, _ in uit) / len(uit)
            mx = max(t.get(n, 0.0) for _, t, _ in uit)
            print(f"    {n:12s} gemiddeld {g:6.2f}   hoogste {mx:6.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
