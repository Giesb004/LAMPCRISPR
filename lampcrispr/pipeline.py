"""Koppelt LAMP-design en crRNA-zoeken, en herordent sets op bruikbaarheid."""

from __future__ import annotations

from dataclasses import replace

from . import crispr as cr
from .design import LampSet, Settings as LampSettings, design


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


def run(seq: str, lamp_st: LampSettings | None = None,
        cr_st: cr.Settings | None = None, top: int = 5,
        require_crrna: bool = True, prefer_core: bool = True,
        allow_loops: bool = True, auto_relax: bool = True) -> list[LampSet]:
    sets, _ = run_with_notes(seq, lamp_st, cr_st, top, require_crrna,
                             prefer_core, allow_loops, auto_relax)
    return sets


def run_with_notes(seq: str, lamp_st: LampSettings | None = None,
                   cr_st: cr.Settings | None = None, top: int = 5,
                   require_crrna: bool = True, prefer_core: bool = True,
                   allow_loops: bool = True,
                   auto_relax: bool = True) -> tuple[list[LampSet], list[str]]:
    """Ontwerp sets; verruim de eisen stap voor stap als er niets te vinden is.

    Nodig voor AT- of GC-rijke targets, waar het standaard GC- en Tm-venster
    van Primer Explorer geen enkele primer toelaat.
    """
    base = lamp_st or LampSettings()
    cr_st = cr_st or cr.Settings()
    stages = RELAX_STAGES if auto_relax else RELAX_STAGES[:1]
    notes: list[str] = []
    for label, over in stages:
        st = _apply_stage(base, over) if over else base
        sets = _run_once(seq, st, cr_st, top, require_crrna, prefer_core,
                         allow_loops)
        if sets:
            if over:
                notes.append(f"eisen verruimd om iets te vinden: {label}")
            return sets, notes
    return [], notes


def _run_once(seq: str, lamp_st: LampSettings,
              cr_st: cr.Settings, top: int,
              require_crrna: bool, prefer_core: bool,
              allow_loops: bool) -> list[LampSet]:
    cr_st = cr_st or cr.Settings()

    # Wil je het crRNA in de core (tussen F1c en B1c), dan moet die core
    # per definitie PAM + protospacer kunnen herbergen. Anders ontwerpt het
    # algoritme prachtige sets waar het crRNA simpelweg niet in past.
    need = len(cr_st.pam) + cr_st.spacer_len[1] + 2
    if prefer_core and lamp_st.core[0] < need:
        lamp_st = replace(lamp_st,
                          core=(need, max(lamp_st.core[1], need + 30)))

    sets = design(seq, lamp_st)

    scored: list[tuple[float, LampSet]] = []
    for s in sets:
        sites = cr.annotate_for_lampset(seq, s, cr_st, allow_loops)
        s.crispr = sites
        s.crispr_best = sites[0] if sites else None
        if require_crrna and not sites:
            continue
        pen = s.penalty
        if sites:
            best = sites[0]
            pen -= best.score * 0.35
            if prefer_core and best.region != "core":
                pen += 2.0
            # meerdere opties in de core is een plus (robuuster design)
            n_core = sum(1 for x in sites if x.region == "core")
            pen -= min(n_core, 5) * 0.15
        else:
            pen += 10.0
        scored.append((round(pen, 3), s))

    scored.sort(key=lambda t: t[0])
    out = []
    for pen, s in scored[:top]:
        s.penalty = pen
        out.append(s)
    return out
