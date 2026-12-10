"""Koppelt LAMP-design en crRNA-zoeken, en herordent sets op bruikbaarheid."""

from __future__ import annotations

from dataclasses import replace

from . import crispr as cr
from .design import (LampSet, Settings as LampSettings, band_pen,
                     crrna_key, design, diversify, score_terms)
from .thermo import (dimer_count, dimer_dg, hairpin_3p_dg,
                     hairpin_count, hairpin_dg)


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

    # Loop-plaatsing: hier wordt het LAMP-ontwerp niet aangepast. Een eerdere
    # versie eiste dat een van beide lussen minstens PAM+spacer groot was
    # (loop_room_any). Gemeten over 1500 kandidaten leverde die eis 76% en 88%
    # sets met een crRNA-plek op, tegen 73% en 83% zonder - drie tot vijf
    # procentpunt, en daarvoor week het ontwerp af van standaard LAMP. Dat is
    # de ruil niet waard: bij loop-plaatsing ontwerpen we gewoon LAMP en
    # kijken daarna waar een crRNA past.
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

    T = st.dg_temp
    ergste_3p, paar_3p = 0.0, ""
    last, n_paren, n_dimeren = 0.0, 0, 0
    for i, a in enumerate(buis):
        for b in list(buis)[i:]:
            _, p3 = dimer_dg(buis[a], buis[b], temp_c=T)
            n_paren += 1
            if p3 <= st.dimer_load_drempel:
                last += p3
            n_dimeren += dimer_count(buis[a], buis[b],
                                     st.structuur_drempel, temp_c=T)
            if p3 < ergste_3p:
                ergste_3p, paar_3p = p3, f"{a}+{b}"
    ergste_hp, hp_naam = 0.0, ""
    ergste_hp3, hp3_naam = 0.0, ""
    n_haarspelden = 0
    for naam, oligo in buis.items():
        h = hairpin_dg(oligo, temp_c=T)
        if h < ergste_hp:
            ergste_hp, hp_naam = h, naam
        h3 = hairpin_3p_dg(oligo, temp_c=T)
        if h3 < ergste_hp3:
            ergste_hp3, hp3_naam = h3, naam
        n_haarspelden += hairpin_count(oligo, st.structuur_drempel, temp_c=T)
    return {"dimer_dg": round(ergste_3p, 2), "dimer_paar": paar_3p,
            # De ergste dimeer alleen zegt weinig: gepubliceerde sets zitten
            # daar mediaan al op -7,5. Wat een set echt onderscheidt is
            # hoeveel paren er samen aan trekken, dus ook de last per paar.
            "dimer_last": round(last / n_paren, 2) if n_paren else 0.0,
            "dimer_paren": n_paren,
            "hairpin_dg": round(ergste_hp, 2), "hairpin_oligo": hp_naam,
            # Een haarspeld die het 3'-eind vastzet kan verlengd worden en
            # zichzelf vermenigvuldigen; dat is het gevaarlijke type.
            "hairpin_3p_dg": round(ergste_hp3, 2),
            "hairpin_3p_oligo": hp3_naam,
            "n_hairpins": n_haarspelden, "n_dimers": n_dimeren,
            "dg_temp": T,
            "dimer_waarschuwing": ergste_3p < st.dimer_warn_dg,
            "hairpin_waarschuwing": ergste_hp < st.hairpin_warn_dg}


def duplex_penalty(d: dict, st: LampSettings) -> float:
    """Straf voor dimeren en haarspelden, op de geijkte banden.

    Dit is een onderdeel van de LAMP-score, geen aparte stap achteraf: een set
    waarvan de oligo's aan elkaar plakken is een slechtere LAMP-set, ook als
    de Tm's en de afstanden kloppen.
    """
    return (band_pen(d["dimer_dg"], *st.band_dimer, st.w_dimer)
            + band_pen(d["dimer_last"], *st.band_dimer_load, st.w_dimer_load)
            + band_pen(d["hairpin_dg"], *st.band_hairpin, st.w_hairpin)
            + band_pen(d.get("hairpin_3p_dg", 0.0), *st.band_hairpin_3p,
                       st.w_hairpin_3p)
            + band_pen(d.get("n_hairpins", 0), *st.band_hairpin_count,
                       st.w_hairpin_count)
            + band_pen(d.get("n_dimers", 0), *st.band_dimer_count,
                       st.w_dimer_count))


def _run_once(seq: str, lamp_st: LampSettings, cr_st: cr.Settings, top: int,
              require_crrna: bool,
              placement: str) -> tuple[list[LampSet], int]:
    """Eerst de beste LAMP-sets, daarna pas het crRNA.

    De volgorde is bewust: de LAMP-reactie moet werken, en een crRNA-plek is
    een voorwaarde om een set te mogen tonen - geen reden om een mindere set
    hoger te zetten. Het crRNA filtert dus wel, maar rangschikt niet.

    Dat was eerder andersom, met gevolgen die je op het target niet zag: de
    crRNA-bonus bewoog ongeveer 5,5 punt terwijl de hele spreiding in
    LAMP-kwaliteit over alle kandidaten 0,97 punt was. De set werd daarmee
    vrijwel volledig door het crRNA gekozen.

    `min_sites` wordt na het ontwerpen toegepast, niet tijdens: zo hoeft de
    zoektocht niet opnieuw als het gevraagde aantal nergens haalbaar is. Dan
    zakt hij terug naar het hoogste aantal dat wel ergens gehaald wordt en
    meldt de aanroeper dat.
    """
    lamp_st = constrain(lamp_st, cr_st, placement)
    allow_core = placement == "core"
    allow_loops = placement != "core"

    # --- 1. LAMP ---------------------------------------------------------
    sets = design(seq, lamp_st)
    if not sets:
        return [], max(1, cr_st.min_sites)

    # --- 2. crRNA-plekken opzoeken en daarop filteren --------------------
    for s in sets:
        s.crispr = cr.annotate_for_lampset(seq, s, cr_st, allow_loops,
                                           allow_core)
        s.crispr_best = s.crispr[0] if s.crispr else None

    gehaald = max(1, cr_st.min_sites)
    bruikbaar = sets
    if require_crrna:
        beschikbaar = max((len(s.crispr) for s in sets), default=0)
        gehaald = max(1, min(gehaald, beschikbaar))
        bruikbaar = [s for s in sets if len(s.crispr) >= gehaald]
    if not bruikbaar:
        return [], gehaald

    # --- 3. De LAMP-score afmaken over de kop van de lijst ---------------
    # Dimeren en haarspelden horen bij de LAMP-kwaliteit, maar kosten ~5 ms
    # per set, dus ze gaan alleen over de beste `duplex_pool` kandidaten.
    pool = bruikbaar[:lamp_st.duplex_pool]
    for s in pool:
        s.duplex = check_duplexes(s, lamp_st)
        s.penalty = round(s.penalty + duplex_penalty(s.duplex, lamp_st), 3)
    pool.sort(key=lambda x: x.penalty)

    # --- 4. Uitdunnen, zodat elke getoonde set een eigen keuze is ---------
    # Niet op plek maar op crRNA: de beste regio mag de lijst vullen, maar
    # drie sets die hetzelfde crRNA aanbieden zijn geen drie keuzes.
    uit = diversify(pool, top, lamp_st.min_separation,
                    key=crrna_key if require_crrna else None)[:top]
    # De uitsplitsing van de score, zodat het getal navolgbaar is in plaats
    # van een orakel. Opnieuw uitgerekend, niet onthouden.
    for s in uit:
        s.score_terms = score_terms(s, lamp_st)
    return uit, gehaald
