"""Koppelt LAMP-design en crRNA-zoeken, en herordent sets op bruikbaarheid."""

from __future__ import annotations

from dataclasses import replace

from . import crispr as cr
from .design import LampSet, Settings as LampSettings, design, diversify


def effective_core_min(cr_st: cr.Settings) -> int:
    return len(cr_st.pam) + cr_st.spacer_len[1] + 2


def _widen(w: tuple[float, float], d: float) -> tuple[float, float]:
    return (w[0] - d, w[1] + d)


RELAX_STAGES = [
    ("strikt", {}),
    ("GC-venster 30-70%, primers tot 25 nt",
     dict(gc=(30.0, 70.0), len_f3=(17, 25), len_f2=(18, 25),
          len_f1=(18, 25), len_loop=(16, 26))),
    ("Tm-vensters +/-2 C, GC 25-75%, primers tot 28 nt, ruimer amplicon",
     dict(gc=(25.0, 75.0), len_f3=(17, 28), len_f2=(18, 28),
          len_f1=(18, 28), len_loop=(16, 28), f2_to_f1=(38, 72),
          amplicon=(110, 220), tm_outer=None, tm_mid=None, tm_inner=None)),
    ("loop-primers niet vereist, soepeler 3'-eind",
     dict(gc=(25.0, 75.0), len_f3=(17, 28), len_f2=(18, 28),
          len_f1=(18, 28), len_loop=(16, 28), f2_to_f1=(38, 72),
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
    "loop-keep": "crRNA in een loop-regio naast de loop-primer. De loop wordt "
                 "daarvoor groter gemaakt, maar LF en LB blijven allebei "
                 "staan.",
}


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
    for label, over in stages:
        st = _apply_stage(base, over) if over else base
        sets = _run_once(seq, st, cr_st, top, require_crrna, placement)
        if sets:
            if over:
                notes.append(f"eisen verruimd om iets te vinden: {label}")
            return sets, notes
    return [], notes


def constrain(lamp_st: LampSettings, cr_st: cr.Settings,
              placement: str) -> LampSettings:
    """Pas de afstandseisen aan zodat crRNA en loop-primers er echt in passen."""
    # Wie LF en LB allebei wil, heeft ruimte nodig: twee primers van ~22 nt
    # vullen het Primer Explorer-venster van 40-60 al bijna helemaal, en dan
    # blijft er geen 21 nt over voor een loop-primer. Het venster schuift dus
    # mee met wat je vraagt; dat kost amplicongrootte.
    if lamp_st.want_loops >= 2:
        d_need = (lamp_st.len_f2[1] + lamp_st.loop_room_target
                  + lamp_st.len_f1[1] + 10)
        if lamp_st.f2_to_f1[1] < d_need:
            lamp_st = replace(lamp_st,
                              f2_to_f1=(lamp_st.f2_to_f1[0], d_need))

    need = len(cr_st.pam) + cr_st.spacer_len[1] + 2
    if placement == "core":
        # De core moet PAM+spacer kunnen herbergen, anders ontwerpt het
        # algoritme prachtige sets waar het crRNA simpelweg niet in past.
        if lamp_st.core[0] < need:
            lamp_st = replace(lamp_st,
                              core=(need, max(lamp_st.core[1], need + 30)))
        return lamp_st

    # Loop-plaatsing: een van beide loop-regio's moet groot genoeg zijn.
    # Bij loop-keep moeten de loop-primer en het crRNA er naast elkaar in,
    # dus is de langste loop-primer de maat, niet de kortste.
    room = need if placement == "loop-replace" else lamp_st.len_loop[1] + need + 2
    lamp_st = replace(lamp_st, loop_room_any=max(lamp_st.loop_room_any, room))
    # De F2-F1c afstand omvat beide primers plus die loop-ruimte, dus het
    # Primer Explorer-venster moet mee omhoog; reken met de langste primers,
    # anders valt elke realistische set buiten het venster.
    d_need = lamp_st.len_f2[1] + room + lamp_st.len_f1[1]
    if lamp_st.f2_to_f1[1] < d_need:
        lamp_st = replace(lamp_st, f2_to_f1=(lamp_st.f2_to_f1[0], d_need))
    return lamp_st


def _run_once(seq: str, lamp_st: LampSettings, cr_st: cr.Settings, top: int,
              require_crrna: bool, placement: str) -> list[LampSet]:
    lamp_st = constrain(lamp_st, cr_st, placement)
    allow_core = placement == "core"
    allow_loops = placement != "core"
    keep_loops = placement == "loop-keep"

    sets = design(seq, lamp_st)

    scored: list[tuple[float, LampSet]] = []
    for s in sets:
        sites = cr.annotate_for_lampset(seq, s, cr_st, allow_loops,
                                        allow_core, keep_loops)
        s.crispr = sites
        s.crispr_best = sites[0] if sites else None
        if require_crrna and not sites:
            continue
        pen = s.penalty
        # Korter amplificeert sneller, dus binnen het toegestane venster
        # krijgt een kleiner F2-B2 de voorkeur.
        pen += (s.b2.end - s.f2.start - lamp_st.amplicon[0]) * 0.01
        if sites:
            pen -= sites[0].score * 0.35
            # meer bruikbare plekken is een robuuster ontwerp
            pen -= min(len(sites), 5) * 0.15
        else:
            pen += 10.0
        scored.append((round(pen, 3), s))

    scored.sort(key=lambda t: t[0])
    for pen, s in scored:
        s.penalty = pen
    # pas nu uitdunnen, zodat sets die elkaar sterk lijken niet allemaal
    # bovenaan komen, maar wel eerst eerlijk op hun eindscore zijn beoordeeld
    return diversify([s for _, s in scored], top)
