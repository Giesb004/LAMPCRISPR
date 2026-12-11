#!/usr/bin/env python3
"""Vergelijkt ALLES wat aan een LAMP-set te meten valt met de praktijk.

Waarom dit bestaat
------------------
Drie keer achter elkaar kwam dezelfde soort fout boven water, en telkens pas
doordat iemand naar een uitkomst keek:

* de Tm-ladder (F1c hoort boven F2 en ver boven F3) stond nergens in de score;
* de kwaliteit van LF en LB telde helemaal niet mee;
* de Tm van F1c en B1c mocht 3,8 C uit elkaar liggen zonder dat het iets kostte.

Alle drie dezelfde oorzaak: de score werkt met **absolute banden** per rol, en
die zien geen **verschillen**. En alle drie op dezelfde manier gemist: door de
tool af te vinken tegen een document. Een document noemt wat iemand belangrijk
vond opschrijven, niet wat jouw zoeker stiekem doet.

Dit script keert dat om. Het meet elke eigenschap die je aan een set kunt
meten - per primer, per paar, per afstand, per structuur - zowel over de 41
gepubliceerde sets als over de sets die onze eigen zoeker oplevert, en meldt
elke eigenschap waarop wij buiten de gepubliceerde praktijk vallen. Of die
eigenschap in een document staat doet er niet toe.

    python3 validation/audit.py
    python3 validation/audit.py --alles        # ook wat in orde is
    python3 validation/audit.py --top 10       # meer sets per target

Een melding is geen bewijs van een fout: afwijken mag, als het een bewuste
keuze is met een reden. De lijst BEWUST hieronder legt die keuzes vast. Wat
daar niet in staat en toch afwijkt, is een gat.
"""

from __future__ import annotations

import argparse
import itertools
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import json                                                      # noqa: E402

from lampcrispr import crispr as cr                              # noqa: E402
from lampcrispr.design import Settings                           # noqa: E402
from lampcrispr.pipeline import run_with_notes                   # noqa: E402
from lampcrispr.thermo import (dimer_count, dimer_dg, gc_percent,  # noqa: E402
                               gc_run_3p, dg_end, hairpin_3p_dg,
                               hairpin_count, hairpin_dg,
                               max_homopolymer)

ROL = {"F3": "outer", "B3": "outer", "F2": "mid", "B2": "mid",
       "F1c": "inner", "B1c": "inner", "LF": "loop", "LB": "loop"}
BUIS = ("F3", "B3", "FIP", "BIP", "LF", "LB")

# Afwijkingen die een bewuste keuze zijn, met de reden. Alles wat hier niet
# in staat en toch afwijkt, hoort gerepareerd of hierin opgenomen te worden.
BEWUST = {
    "core":
        "crRNA-in-de-core dwingt PAM+protospacer in de core; de prijs staat "
        "in band_core en in de amplicon-term.",
    "amplicon":
        "idem: de core-nt'en zitten in het amplicon. Bij loop-plaatsing valt "
        "dit wel binnen NEB's 120-160.",
    "gat F3->F2": "NEB geeft 0-60 als standaard en noemt 40-60 optimum, de "
                  "praktijk mediaan 3; zonder meting sturen we daar niet.",
    "gat B2->B3": "idem gat F3->F2.",
    "Tm loop": "NEB meet dat loop-primers op 64-66 C sneller zijn; de "
               "praktijk zet ze lager. Meting wint van praktijk.",
    "Tm LF - Tm F2": "volgt uit de hogere loop-band hierboven.",
    "Tm LB - Tm B2": "volgt uit de hogere loop-band hierboven.",
    "Tm LF - Tm F1c": "volgt uit de hogere loop-band hierboven.",
    "Tm LB - Tm B1c": "volgt uit de hogere loop-band hierboven.",
}


# Voor sommige maten is één kant gewoon beter, en dan is "buiten de praktijk"
# aan die kant geen gebrek maar winst. -1 = lager is beter, +1 = hoger is
# beter, 0 = allebei de kanten tellen.
def richting(maat: str) -> int:
    if maat.startswith(("haarspeld", "3'-haarspeld", "ergste")):
        return +1          # minder negatief = minder structuur = beter
    if maat.startswith("dimeerlast"):
        return +1
    if maat.startswith("aantal "):
        return -1          # minder structuren is beter
    if maat.startswith(("3'-dG", "5'-dG")):
        return -1          # negatiever = stabieler eind = beter (NEB)
    if maat.startswith(("homopolymeer", "G/C-reeks")):
        return -1
    return 0               # Tm, lengte, GC, afstanden: allebei de kanten


# De praktijk is één meetlat; NEB's eigen metingen zijn een tweede, en die is
# op sommige punten strenger. {maat: (lo, hi, bron)} - None = geen grens.
NEB_GEMETEN = {
    "amplicon": (120, 160,
                 "fig. 4 en 5: boven 160 bp tot 8 min trager en minder "
                 "gevoelig"),
    "gat F3->F2": (0, 60, "standaardinstelling van hun ontwerptool"),
    "gat B2->B3": (0, 60, "standaardinstelling van hun ontwerptool"),
    "lengte F3": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte B3": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte F2": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte B2": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte F1c": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte B1c": (18, 22, "tekst: 18-22 bp is de ideale lengte"),
    "lengte FIP": (36, 50, "twee functionele bindingsregio's"),
    "lengte BIP": (36, 50, "twee functionele bindingsregio's"),
    "GC F3": (40, 60, "tekst: GC 40-60%"),
    "GC B3": (40, 60, "tekst: GC 40-60%"),
    "GC F2": (40, 60, "tekst: GC 40-60%"),
    "GC B2": (40, 60, "tekst: GC 40-60%"),
    "GC F1c": (40, 60, "tekst: GC 40-60%"),
    "GC B1c": (40, 60, "tekst: GC 40-60%"),
    "G/C-reeks 3' F3": (None, 3, "hoogstens 3 G/C achter elkaar aan het 3'-eind"),
    "G/C-reeks 3' B3": (None, 3, "hoogstens 3 G/C achter elkaar aan het 3'-eind"),
    "G/C-reeks 3' F2": (None, 3, "hoogstens 3 G/C achter elkaar aan het 3'-eind"),
    "G/C-reeks 3' B2": (None, 3, "hoogstens 3 G/C achter elkaar aan het 3'-eind"),
}
# Waar we bewust van NEB afwijken, met de reden.
NEB_BEWUST = {
    "amplicon": "alleen bij core-plaatsing: PAM+protospacer dwingen de core "
                "op ~26 nt en die zitten in het amplicon. Bij loop-plaatsing "
                "halen we 120-160 wel.",
    "lengte": "23% van 302 gepubliceerde primers is langer dan 22 nt; op een "
              "AT-rijk target haal je het Tm-venster anders niet.",
    "GC": "de praktijk heeft p5 33% en p95 65%; 40-60 als harde grens zou "
          "gepubliceerde sets afkeuren.",
}


def kwantiel(v, p):
    v = sorted(v)
    if not v:
        return float("nan")
    i = (len(v) - 1) * p
    lo = int(i)
    hi = min(lo + 1, len(v) - 1)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


# --------------------------------------------------------------------------
# alle meetbare eigenschappen van een set
# --------------------------------------------------------------------------

def eigenschappen(oligos: dict, regios: dict, st: Settings) -> dict:
    """Elke scalaire maat die je aan een set kunt meten, als {naam: waarde}.

    `oligos` is {rolnaam: sequentie} met F3/B3/F2/B2/F1c/B1c en optioneel
    LF/LB; `regios` is {F1,F2,F3,B1,B2,B3: [start, eind)} op de plus-streng.
    Dezelfde functie draait over gepubliceerde sets en over onze eigen, zodat
    er geen maat kan zijn die maar aan een van beide kanten gemeten wordt.
    """
    uit: dict[str, float] = {}
    T = st.dg_temp
    aanwezig = [k for k in ROL if oligos.get(k)]

    # --- per primer -------------------------------------------------------
    for k in aanwezig:
        s = oligos[k]
        rol = ROL[k]
        uit[f"Tm {k}"] = st.tm_of(s, rol)
        uit[f"lengte {k}"] = len(s)
        uit[f"GC {k}"] = gc_percent(s)
        uit[f"homopolymeer {k}"] = max_homopolymer(s)
        if k in ("F1c", "B1c"):
            uit[f"5'-dG {k}"] = dg_end(s, st.dg_end_len, False, T)
        else:
            uit[f"3'-dG {k}"] = dg_end(s, st.dg_end_len, True, T)
            uit[f"G/C-reeks 3' {k}"] = gc_run_3p(s)
        uit[f"haarspeld {k}"] = hairpin_dg(s, temp_c=T)
        uit[f"3'-haarspeld {k}"] = hairpin_3p_dg(s, temp_c=T)

    # --- elk paar primers: Tm-, lengte- en GC-verschil ---------------------
    # Dit is het deel dat drie keer gemist is. Alle 28 paren, niet alleen de
    # paren waar een document toevallig iets over zegt.
    for a, b in itertools.combinations([k for k in ROL if k in aanwezig], 2):
        uit[f"Tm {a} - Tm {b}"] = st.tm_of(oligos[a], ROL[a]) - \
            st.tm_of(oligos[b], ROL[b])
        uit[f"lengte {a} - lengte {b}"] = len(oligos[a]) - len(oligos[b])
        uit[f"GC {a} - GC {b}"] = gc_percent(oligos[a]) - gc_percent(oligos[b])

    # --- afstanden --------------------------------------------------------
    r = regios
    if {"F1", "F2", "F3", "B1", "B2", "B3"} <= set(r):
        uit["gat F3->F2"] = r["F2"][0] - r["F3"][1]
        uit["gat B2->B3"] = r["B3"][0] - r["B2"][1]
        uit["F2->F1c (5'-5')"] = r["F1"][0] - r["F2"][0]
        uit["B2->B1c (5'-5')"] = r["B2"][1] - r["B1"][1]
        uit["lusruimte F"] = r["F1"][0] - r["F2"][1]
        uit["lusruimte B"] = r["B2"][0] - r["B1"][1]
        uit["core"] = r["B1"][0] - r["F1"][1]
        uit["amplicon"] = r["B2"][1] - r["F2"][0]
        uit["F3-B3"] = r["B3"][1] - r["F3"][0]
        uit["lusruimte F - lusruimte B"] = uit["lusruimte F"] - uit["lusruimte B"]
        uit["F2->F1c - B2->B1c"] = uit["F2->F1c (5'-5')"] - uit["B2->B1c (5'-5')"]

    # --- structuren over de oligo's die je bestelt ------------------------
    buis = {}
    if all(oligos.get(k) for k in ("F1c", "F2")):
        buis["FIP"] = oligos["F1c"] + oligos["F2"]
    if all(oligos.get(k) for k in ("B1c", "B2")):
        buis["BIP"] = oligos["B1c"] + oligos["B2"]
    for k in ("F3", "B3", "LF", "LB"):
        if oligos.get(k):
            buis[k] = oligos[k]
    if len(buis) >= 4:
        paren = list(itertools.combinations_with_replacement(sorted(buis), 2))
        ds = [dimer_dg(buis[a], buis[b], temp_c=T)[1] for a, b in paren]
        uit["ergste 3'-dimeer"] = min(ds)
        uit["dimeerlast per paar"] = sum(
            d for d in ds if d <= st.dimer_load_drempel) / len(ds)
        uit["aantal dimeren < drempel"] = sum(
            dimer_count(buis[a], buis[b], st.structuur_drempel, temp_c=T)
            for a, b in paren)
        uit["ergste haarspeld (buis)"] = min(hairpin_dg(v, temp_c=T)
                                             for v in buis.values())
        uit["ergste 3'-haarspeld (buis)"] = min(hairpin_3p_dg(v, temp_c=T)
                                                for v in buis.values())
        uit["aantal haarspelden < drempel"] = sum(
            hairpin_count(v, st.structuur_drempel, temp_c=T)
            for v in buis.values())
        uit["lengte FIP"] = len(buis.get("FIP", ""))
        uit["lengte BIP"] = len(buis.get("BIP", ""))
    return uit


def uit_publicaties(pad: str, st: Settings) -> dict[str, list[float]]:
    data: dict[str, list[float]] = {}
    for p in json.load(open(pad)):
        o = {k: v for k, v in (p.get("oligos") or {}).items() if v}
        r = p.get("regios") or {}
        for k, v in eigenschappen(o, r, st).items():
            data.setdefault(k, []).append(float(v))
    return data


def uit_eigen_zoeker(targets: dict[str, str], st: Settings, top: int,
                     plaatsingen) -> dict[tuple[str, str], list[float]]:
    data: dict[tuple[str, str], list[float]] = {}
    for naam, seq in targets.items():
        for plaats in plaatsingen:
            sets, _ = run_with_notes(seq, Settings(), cr.Settings(), top=top,
                                     require_crrna=True, placement=plaats)
            for s in sets:
                o = {"F3": s.f3.seq, "B3": s.b3.seq, "F2": s.f2.seq,
                     "B2": s.b2.seq, "F1c": s.f1.seq, "B1c": s.b1.seq}
                if s.lf:
                    o["LF"] = s.lf.seq
                if s.lb:
                    o["LB"] = s.lb.seq
                r = {"F1": [s.f1.start, s.f1.end], "F2": [s.f2.start, s.f2.end],
                     "F3": [s.f3.start, s.f3.end], "B1": [s.b1.start, s.b1.end],
                     "B2": [s.b2.start, s.b2.end], "B3": [s.b3.start, s.b3.end]}
                for k, v in eigenschappen(o, r, st).items():
                    data.setdefault((plaats, k), []).append(float(v))
    return data


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=5,
                    help="sets per target per plaatsing (standaard 5)")
    ap.add_argument("--alles", action="store_true",
                    help="toon ook de maten die in orde zijn")
    ap.add_argument("--sets", default=os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "published_sets.json"))
    ap.add_argument("targets", nargs="*",
                    help="extra FASTA-targets naast het demotarget")
    args = ap.parse_args()

    st = Settings()
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    def laad(p):
        s = "".join(l.strip() for l in open(p) if not l.startswith(">"))
        return re.sub(r"[^ACGTacgt]", "", s).upper()

    targets = {"demo": laad(os.path.join(wortel, "examples",
                                         "demo_target.fasta"))}
    for extra in args.targets:
        targets[os.path.basename(extra)] = laad(extra)

    pub = uit_publicaties(args.sets, st)
    plaatsingen = ("core", "loop-replace")
    eigen = uit_eigen_zoeker(targets, st, args.top, plaatsingen)

    print(f"Audit: {len(pub)} maten over {len(json.load(open(args.sets)))} "
          f"gepubliceerde sets, tegen onze zoeker op {len(targets)} "
          f"target(s) x {len(plaatsingen)} plaatsingen x {args.top} sets.\n")
    print("Een maat is verdacht als onze mediaan buiten de gepubliceerde")
    print("p5-p95 valt, aan de kant die slechter is. Bij maten waar een kant")
    print("gewoon beter is - minder structuur, stabielere einden - telt alleen")
    print("de andere kant. Een melding is geen bewijs van een fout, wel een")
    print("plek om te kijken.\n")

    meldingen = []
    for plaats in plaatsingen:
        rijen = []
        for maat in sorted(pub):
            onze = eigen.get((plaats, maat))
            if not onze or len(pub[maat]) < 10:
                continue
            p5, p95 = kwantiel(pub[maat], .05), kwantiel(pub[maat], .95)
            onze_med = kwantiel(onze, .5)
            r = richting(maat)
            if r > 0:      # hoger is beter: alleen te laag telt
                buiten = onze_med < p5
            elif r < 0:    # lager is beter: alleen te hoog telt
                buiten = onze_med > p95
            else:
                buiten = onze_med < p5 or onze_med > p95
            if buiten or args.alles:
                rijen.append((buiten, maat, onze_med, kwantiel(pub[maat], .5),
                              p5, p95))
        rijen.sort(key=lambda t: (not t[0], t[1]))
        print("=" * 78)
        print(f"plaatsing = {plaats}")
        print("=" * 78)
        kop = (f"  {'maat':34s} {'onze mediaan':>12s} {'gepubliceerd':>12s} "
               f"{'p5':>7s} {'p95':>7s}")
        print(kop)
        for buiten, maat, om, pm, p5, p95 in rijen:
            merk = ""
            if buiten:
                basis = maat.split(" - ")[0] if " - " in maat else maat
                reden = BEWUST.get(maat) or BEWUST.get(basis)
                merk = "  BEWUST" if reden else "  <-- BUITEN DE PRAKTIJK"
                if not reden:
                    meldingen.append((plaats, maat, om, pm, p5, p95))
            print(f"  {maat:34s} {om:12.1f} {pm:12.1f} {p5:7.1f} {p95:7.1f}{merk}")
        if not rijen:
            print("  (niets buiten de praktijk)")
        print()

    # --- tweede meetlat: NEB's eigen getallen -------------------------
    print("=" * 78)
    print("Tegen NEB's eigen specificaties (technical note 2025)")
    print("=" * 78)
    neb_fout = []
    for plaats in plaatsingen:
        for maat, (lo, hi, bron) in sorted(NEB_GEMETEN.items()):
            onze = eigen.get((plaats, maat))
            if not onze:
                continue
            med = kwantiel(onze, .5)
            buiten = (lo is not None and med < lo) or \
                     (hi is not None and med > hi)
            if not buiten:
                continue
            basis = maat.split()[0]
            reden = NEB_BEWUST.get(maat) or NEB_BEWUST.get(basis)
            merk = "BEWUST" if reden else "<-- BUITEN NEB"
            print(f"  [{plaats}] {maat}: wij {med:.1f}, NEB "
                  f"{lo if lo is not None else '-'}-{hi if hi is not None else '-'}"
                  f"  ({bron})  {merk}")
            if not reden:
                neb_fout.append((plaats, maat, med, lo, hi, bron))
    if not neb_fout:
        print("  Niets buiten NEB zonder vastgelegde reden.")
    print()

    print("=" * 78)
    if neb_fout:
        meldingen.extend((p, m, w, 0.0, lo or 0.0, hi or 0.0)
                         for p, m, w, lo, hi, _ in neb_fout)
    if meldingen:
        print(f"{len(meldingen)} maat(en) vallen buiten de gepubliceerde "
              f"praktijk zonder vastgelegde reden:")
        for plaats, maat, om, pm, p5, p95 in meldingen:
            print(f"  [{plaats}] {maat}: wij {om:.1f}, gepubliceerd {pm:.1f} "
                  f"(p5 {p5:.1f}, p95 {p95:.1f})")
        print("\nRepareer ze, of neem ze met een reden op in BEWUST bovenin.")
        return 1
    print("Geen enkele maat valt buiten de gepubliceerde praktijk zonder "
          "vastgelegde reden.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
