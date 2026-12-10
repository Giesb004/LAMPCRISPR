"""Tekstuele en JSON-rapportage van een LAMP+crRNA-design."""

from __future__ import annotations

import json

from .design import LampSet

# De regio's F1 en B1 liggen op de plus-streng, maar de primer die eruit volgt
# is het omgekeerd complement. Overal F1c/B1c noemen, net als in de webversie.
LABELS = {"F1": "F1c", "B1": "B1c"}


def label(naam: str) -> str:
    return LABELS.get(naam, naam)


def _row(label: str, start: int, end: int, strand: str, seq: str,
         tm: float | None, gc: float | None) -> str:
    tm_s = f"{tm:5.1f}" if tm is not None else "  -  "
    gc_s = f"{gc:5.1f}" if gc is not None else "  -  "
    return (f"  {label:<5} {start+1:>5}-{end:<5} {strand}  {len(seq):>2}nt  "
            f"Tm {tm_s}  GC {gc_s}%  {seq}")


def set_to_text(s: LampSet, index: int = 1, seq_name: str = "target",
                scaffold: str | None = None) -> str:
    L: list[str] = []
    L.append(f"=== LAMP-set {index}  ({seq_name})  score {s.penalty} ===")
    a0, a1 = s.amplicon
    L.append(f"  F3-B3 amplicon: {a0+1}-{a1} ({a1-a0} bp)   "
             f"F2-B2: {s.b2.end - s.f2.start} bp   "
             f"core (F1c-B1c): {s.core[1]-s.core[0]} bp")
    L.append("")
    L.append("  -- bindingsregio's op de plus-streng --")
    for o in s.oligos():
        L.append(_row(label(o.name), o.start, o.end, o.strand, o.seq, o.tm, o.gc))
    L.append("")
    L.append("  -- te bestellen oligo's --")
    L.append(f"  F3   {s.f3.seq}")
    L.append(f"  B3   {s.b3.seq}")
    L.append(f"  FIP  {s.fip}   (F1c[{len(s.f1.seq)}] + F2[{len(s.f2.seq)}])")
    L.append(f"  BIP  {s.bip}   (B1c[{len(s.b1.seq)}] + B2[{len(s.b2.seq)}])")
    for lp, nm in ((s.lf, "LF"), (s.lb, "LB")):
        if lp is None:
            L.append(f"  {nm}   -- geen geschikte {nm} (loop-regio te klein of "
                     f"ongunstig) --")
        else:
            flag = "   ! Tm buiten ideaal venster" if lp.relaxed else ""
            L.append(f"  {nm}   {lp.seq}{flag}")
    d = getattr(s, "duplex", None) or {}
    if d:
        waarschuwing = ""
        if d.get("dimer_waarschuwing"):
            waarschuwing += "  ! ongebruikelijk sterk"
        L.append(f"  sterkste dimeer aan een 3'-eind: {d['dimer_dg']:6.2f} "
                 f"kcal/mol  ({d['dimer_paar']}){waarschuwing}")
        h = "  ! ongebruikelijk sterk" if d.get("hairpin_waarschuwing") else ""
        L.append(f"  sterkste haarspeld:              {d['hairpin_dg']:6.2f} "
                 f"kcal/mol  ({d['hairpin_oligo']}){h}")
        L.append("  (mediaan van 41 gepubliceerde sets: dimeer -7,5 / "
                 "haarspeld -5,2 kcal/mol)")
    termen = getattr(s, "score_terms", None)
    if termen:
        L.append("")
        L.append("  -- waar de LAMP-score vandaan komt --")
        for naam, waarde in sorted(termen.items(), key=lambda t: -t[1]):
            L.append(f"  {waarde:6.2f}  {naam}")
        L.append(f"  {s.penalty:6.2f}  TOTAAL  (0 = elk criterium binnen de "
                 f"gepubliceerde praktijk; 41 gepubliceerde sets: mediaan 4,7)")
    L.append("")
    L.append(_map(s))
    L.append("")
    L.append("  -- crRNA-kandidaten --")
    if not s.crispr:
        L.append("  geen PAM-plek gevonden in core/loop-regio's")
    for i, site in enumerate(s.crispr[:5], 1):
        L.append(f"  [{i}] {site.region:<6} streng {site.strand}  "
                 f"{site.start+1}-{site.end}  score {site.score}")
        L.append(f"      PAM {site.pam} + protospacer {site.protospacer} "
                 f"(GC {site.gc}%)")
        L.append(f"      crRNA-spacer 5'-{site.spacer_rna}-3'")
        if scaffold:
            L.append(f"      volledig crRNA 5'-{scaffold}{site.spacer_rna}-3'")
        if site.conflict:
            L.append(f"      ! conflict: laat primer {site.conflict} weg")
        if site.note:
            L.append(f"      {site.note}")
    return "\n".join(L)


def _map(s: LampSet, width: int = 72) -> str:
    a0, a1 = s.amplicon
    span = a1 - a0
    line = ["-"] * width

    def put(start: int, end: int, ch: str):
        i = int((start - a0) / span * width)
        j = max(i + 1, int((end - a0) / span * width))
        for k in range(i, min(j, width)):
            line[k] = ch

    put(s.f3.start, s.f3.end, "3")
    put(s.f2.start, s.f2.end, "2")
    put(s.f1.start, s.f1.end, "1")
    put(s.b1.start, s.b1.end, "1")
    put(s.b2.start, s.b2.end, "2")
    put(s.b3.start, s.b3.end, "3")
    if s.lf:
        put(s.lf.start, s.lf.end, "f")
    if s.lb:
        put(s.lb.start, s.lb.end, "b")
    best = s.crispr_best
    if best:
        put(best.start, best.end, "C")
    legend = ("  3=F3/B3  2=F2/B2  1=F1c/B1c  f=LF  b=LB  C=crRNA-target  "
              "-=vrij")
    return "  " + "".join(line) + "\n" + legend


def to_json(sets: list[LampSet], seq_name: str = "target") -> str:
    out = []
    for i, s in enumerate(sets, 1):
        out.append({
            "rank": i,
            "target": seq_name,
            "score": s.penalty,
            "amplicon": {"start": s.amplicon[0] + 1, "end": s.amplicon[1],
                         "length": s.amplicon[1] - s.amplicon[0]},
            "core": {"start": s.core[0] + 1, "end": s.core[1],
                     "length": s.core[1] - s.core[0]},
            "coordinates": "1-based, inclusief begin en eind",
            "regions": [{**o.to_dict(), "name": label(o.name),
                         "start": o.start + 1}
                        for o in s.oligos()],
            "primers": {
                "F3": s.f3.seq, "B3": s.b3.seq,
                "FIP": s.fip, "BIP": s.bip,
                "LF": s.lf.seq if s.lf else None,
                "LB": s.lb.seq if s.lb else None,
            },
            "crispr": [{**x.to_dict(), "start": x.start + 1}
                       for x in s.crispr[:10]],
            "duplex": getattr(s, "duplex", None) or {},
            "score_terms": getattr(s, "score_terms", None) or {},
        })
    return json.dumps(out, indent=2)
