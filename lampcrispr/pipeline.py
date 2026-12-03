"""Koppelt LAMP-design en crRNA-zoeken, en herordent sets op bruikbaarheid."""

from __future__ import annotations

from dataclasses import replace

from . import crispr as cr
from .design import LampSet, Settings as LampSettings, design, diversify
from .thermo import dimer_dg, hairpin_dg


def effective_core_min(cr_st: cr.Settings) -> int:
    """Kleinste core waarin PAM + protospacer nog past.

    Met de kortste spacer, niet de langste: een spacer van 20 nt past in 26,
    en die drie nt tellen mee omdat de core in de dumbbell-steel terechtkomt.
    Gepubliceerde sets houden daar mediaan 8 nt en maximaal 32, dus ook 26 is
    al de bovenkant van de praktijk.
    """
    return len(cr_st.pam) + cr_st.spacer_len[0] + 2


def _widen(w: tuple[float, float], d: float) -> tuple[float, float]:
    return (w[0] - d, w[1] + d)


# De standaardinstellingen laten primers tot 25 nt toe (loops tot 26), dus de
# verruiming begint daarboven. De lengtevloer van 18 nt zakt pas in de laatste
# stappen, want daaronder wordt een primer op een humane achtergrond slecht
# specifiek; liever dan helemaal geen set.
RELAX_STAGES = [
    ("strikt", {}),
    ("primers tot 28 nt",
     dict(len_f3=(18, 28), len_f2=(18, 28), len_f1=(18, 28),
          len_loop=(17, 28))),
    ("Tm-vensters +/-2 C, GC 25-75%, primers tot 30 nt, ruimer amplicon",
     dict(gc=(25.0, 75.0), len_f3=(17, 30), len_f2=(17, 30),
          len_f1=(17, 30), len_loop=(16, 30), f2_to_f1=(38, 72),
          amplicon=(110, 220), tm_outer=None, tm_mid=None, tm_inner=None)),
    ("loop-primers niet vereist, soepeler 3'-eind",
     dict(gc=(25.0, 75.0), len_f3=(17, 30), len_f2=(17, 30),
          len_f1=(17, 30), len_loop=(16, 30), f2_to_f1=(38, 72),
          amplicon=(110, 220), tm_outer=None, tm_mid=None, tm_inner=None,
          want_loops=0, dg_end_max=-2.5, max_homopolymer=5)),
]


def _apply_stage(base: LampSettings, over: dict) -> LampSettings:
    kw = dict(over)
    for field in ("tm_outer", "tm_mid", "tm_inner"):
        if field in kw and kw[field] is None:
            kw[field] = _widen(getattr(base, field), 2.0)
    return replace(base, **kw)


PLACEMENTS = {
    "core": "crRNA in de core; de core wordt groot genoeg gemaakt voor "
            "PAM+spacer. LF en LB blijven allebei bruikbaar, maar het "
            "amplicon wordt er groter van.",
    "loop-replace": "crRNA in een loop-regio, over de loop-primer heen. Die "
                    "ene primer laat je weg; de core hoeft niet te groeien, "
                    "dus dit geeft het kortste amplicon.",
}

# Vervallen: "loop-keep", crRNA naast de loop-primer met beide primers erin.
# Om ze naast elkaar te laten passen moest de loop naar 75-83 nt van 5'-eind
# tot 5'-eind, ruim boven de 40-60 nt van Eiken en boven de p95 van 60 in 41
# gepubliceerde sets. Het leverde daarbij de minste crRNA-plekken van de drie
# (mediaan 2 tegen 3 voor core en 6 voor loop-replace), dus de optie werd op
# beide punten verslagen door de andere twee.


def run(seq: str, lamp_st: LampSettings | None = None,
        cr_st: cr.Settings | None = None, top: int = 5,
        require_crrna: bool = True, placement: str = "core",
        auto_relax: bool = True) -> list[LampSet]:
    sets, _ = run_with_notes(seq, lamp_st, cr_st, top, require_crrna,
                             placement, auto_relax)
    return sets


def run_with_notes(seq: str, lamp_st: LampSettings | None = None,
                   cr_st: cr.Settings | None = None, top: int = 5,
                   require_crrna: bool = True, placement: str = "core",
                   auto_relax: bool = True) -> tuple[list[LampSet], list[str]]:
    """Ontwerp sets; verruim de eisen stap voor stap als er niets te vinden is.

    Nodig voor AT- of GC-rijke targets, waar het standaard GC- en Tm-venster
    van Primer Explorer geen enkele primer toelaat.
    """
    if placement not in PLACEMENTS:
        raise KeyError(f"onbekende plaatsing: {placement}; keuze uit "
                       f"{', '.join(PLACEMENTS)}")
    base = lamp_st or LampSettings()
    cr_st = cr_st or cr.Settings()
    stages = RELAX_STAGES if auto_relax else RELAX_STAGES[:1]
    notes: list[str] = []
    wens = max(1, cr_st.min_sites)
    for label, over in stages:
        st = _apply_stage(base, over) if over else base
        sets, gehaald = _run_once(seq, st, cr_st, top, require_crrna, placement)
        if not sets:
            continue
        if over:
            notes.append(f"eisen verruimd om iets te vinden: {label}")
        # Binnen een stap zakt _run_once zelf terug op het hoogste aantal
        # crRNA-plekken dat haalbaar is. Minder keuze inleveren is een kleinere
        # concessie dan de Tm- en GC-vensters loslaten, dus dat gaat voor de
        # volgende verruimingsstap.
        if require_crrna and gehaald < wens:
            notes.append(
                f"niet meer dan {gehaald} crRNA-"
                f"{'plek' if gehaald == 1 else 'plekken'} haalbaar per set, "
                f"terwijl er {wens} gevraagd waren")
        return sets, notes
    return [], notes


def constrain(lamp_st: LampSettings, cr_st: cr.Settings,
              placement: str) -> LampSettings:
    """Pas de afstandseisen aan zodat het crRNA er ook echt in past.

    Het F2-F1c venster wordt hier niet meer opgerekt voor de loop-primers: op
    de gepubliceerde waarden (55-90 nt) blijft er vanzelf 20-45 nt loop-ruimte
    over. Oprekken zou een venster dat iemand zelf krapper zet stil overrulen.
    """
    need = effective_core_min(cr_st)
    if placement == "core":
        # De core moet PAM+spacer kunnen herbergen, anders ontwerpt het
        # algoritme prachtige sets waar het crRNA simpelweg niet in past.
        if lamp_st.core[0] < need:
            lamp_st = replace(lamp_st,
                              core=(need, max(lamp_st.core[1], need + 30)))
        return lamp_st

    # Loop-plaatsing: een van beide loop-regio's moet groot genoeg zijn.
    # Het crRNA komt over de loop-primer heen, dus alleen het crRNA zelf
    # hoeft te passen. De langste spacer is hier de maat: de ruimte moet het
    # grootst mogelijke crRNA kunnen herbergen.
    room = len(cr_st.pam) + cr_st.spacer_len[1] + 2
    lamp_st = replace(lamp_st, loop_room_any=max(lamp_st.loop_room_any, room))
    # De F2-F1c afstand omvat beide primers plus die loop-ruimte, dus het
    # Primer Explorer-venster moet mee omhoog; reken met de langste primers,
    # anders valt elke realistische set buiten het venster.
    d_need = lamp_st.len_f2[1] + room + lamp_st.len_f1[1]
    if lamp_st.f2_to_f1[1] < d_need:
        lamp_st = replace(lamp_st, f2_to_f1=(lamp_st.f2_to_f1[0], d_need))
    return lamp_st


def check_duplexes(s: LampSet, st: LampSettings) -> dict:
    """Kijk of de oligo's die je bestelt aan elkaar of aan zichzelf plakken.

    Gerekend met de echte oligo's, dus FIP en BIP als geheel: dat is wat er in
    de buis zit. De uitkomst wordt gemeld en weegt mee in de score, maar keurt
    nooit af: de mediaan van 41 gepubliceerde, werkende sets zit al op -7,5
    kcal/mol, dus wie daarop afkeurt gooit werkende sets weg.
    """
    buis = {"F3": s.f3.seq, "B3": s.b3.seq, "FIP": s.fip, "BIP": s.bip}
    if s.lf:
        buis["LF"] = s.lf.seq
    if s.lb:
        buis["LB"] = s.lb.seq

    ergste_3p, paar_3p = 0.0, ""
    for i, a in enumerate(buis):
        for b in list(buis)[i:]:
            _, p3 = dimer_dg(buis[a], buis[b])
            if p3 < ergste_3p:
                ergste_3p, paar_3p = p3, f"{a}+{b}"
    ergste_hp, hp_naam = 0.0, ""
    for naam, oligo in buis.items():
        h = hairpin_dg(oligo)
        if h < ergste_hp:
            ergste_hp, hp_naam = h, naam
    return {"dimer_dg": round(ergste_3p, 2), "dimer_paar": paar_3p,
            "hairpin_dg": round(ergste_hp, 2), "hairpin_oligo": hp_naam,
            "dimer_waarschuwing": ergste_3p < st.dimer_warn_dg,
            "hairpin_waarschuwing": ergste_hp < st.hairpin_warn_dg}


def _run_once(seq: str, lamp_st: LampSettings, cr_st: cr.Settings, top: int,
              require_crrna: bool,
              placement: str) -> tuple[list[LampSet], int]:
    """Ontwerp en rangschik sets; geef ook het gehaalde aantal crRNA-plekken.

    De eis uit `min_sites` wordt na het scoren toegepast, niet tijdens: zo
    hoeft de hele zoektocht niet opnieuw te draaien als het gevraagde aantal
    niet haalbaar is. Blijkt dat zo, dan zakt hij hier terug naar het hoogste
    aantal dat wel ergens gehaald wordt, en meldt de aanroeper dat.
    """
    lamp_st = constrain(lamp_st, cr_st, placement)
    allow_core = placement == "core"
    allow_loops = placement != "core"

    sets = design(seq, lamp_st)

    scored: list[tuple[float, LampSet]] = []
    for s in sets:
        sites = cr.annotate_for_lampset(seq, s, cr_st, allow_loops,
                                        allow_core)
        s.crispr = sites
        s.crispr_best = sites[0] if sites else None
        if require_crrna and not sites:
            continue
        pen = s.penalty
        # Korter amplificeert sneller, dus binnen het toegestane venster
        # krijgt een kleiner F2-B2 de voorkeur.
        pen += (s.b2.end - s.f2.start - lamp_st.amplicon[0]) * 0.01
        # De core telt hierboven al mee als deel van het amplicon. Daarbovenop
        # straffen we pas boven de gepubliceerde bovengrens van 32 nt: binnen
        # dat bereik is geen core-lengte aantoonbaar beter dan een andere, en
        # door daar niet te sturen blijft de crRNA-keuze intact. Ligt de
        # kleinst mogelijke core al boven die grens (lange spacer of PAM), dan
        # wint de vloer, want daaronder bestaat geen set.
        core_vloer = effective_core_min(cr_st) if placement == "core" else 0
        core_drempel = max(core_vloer, lamp_st.core_soft_max)
        pen += max(0, (s.core[1] - s.core[0]) - core_drempel) * lamp_st.core_penalty
        if sites:
            pen -= sites[0].score * 0.35
            # meer bruikbare plekken is een robuuster ontwerp
            pen -= min(len(sites), 5) * 0.15
        else:
            pen += 10.0
        scored.append((round(pen, 3), s))

    # Pas nu de eis op het aantal crRNA-plekken, en zak terug naar het
    # hoogste aantal dat ergens haalbaar is.
    gehaald = max(1, cr_st.min_sites)
    if require_crrna and scored:
        beschikbaar = max(len(s.crispr) for _, s in scored)
        gehaald = min(gehaald, beschikbaar)
        scored = [(p, s) for p, s in scored if len(s.crispr) >= gehaald]

    scored.sort(key=lambda t: t[0])
    for pen, s in scored:
        s.penalty = pen

    # Eerst uitdunnen op plek, zodat elke getoonde set een eigen keuze is en
    # geen verschoven variant van de vorige.
    kandidaten = diversify([s for _, s in scored], top * 3,
                           lamp_st.min_separation)

    # Dimeren en hairpins zijn te duur om over duizenden sets te rekenen, dus
    # pas hier, over de overgebleven kandidaten; daarna nog een keer sorteren.
    uit = []
    for s in kandidaten:
        s.duplex = check_duplexes(s, lamp_st)
        straf = (max(0.0, -s.duplex["dimer_dg"] + lamp_st.dimer_penalty_from) * 0.25
                 + max(0.0, -s.duplex["hairpin_dg"] + lamp_st.hairpin_penalty_from) * 0.25)
        s.penalty = round(s.penalty + straf, 3)
        uit.append(s)
    uit.sort(key=lambda x: x.penalty)
    return uit[:top], gehaald
