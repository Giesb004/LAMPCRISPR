"""Sequentie-invoer opschonen, gelijk aan wat de webversie doet.

Mensen plakken sequenties met regelnummers erin, met spaties per tien basen,
of als RNA. Dat hoort gewoon te werken in plaats van stilletjes een rij N'en
op te leveren.
"""

from __future__ import annotations

IUPAC = set("ACGTURYSWKMBDHVN")


def clean_sequence(raw: str) -> tuple[str, list[str]]:
    """Maak er ACGTN van en vertel wat er onderweg is aangepast."""
    tekens = str(raw).upper()
    seq: list[str] = []
    u_gezien = False
    vervangen: set[str] = set()
    genegeerd: set[str] = set()

    for c in tekens:
        if c.isspace() or c.isdigit():
            continue                      # regelnummers en uitlijning
        if c == "U":
            seq.append("T")
            u_gezien = True
        elif c in "ACGTN":
            seq.append(c)
        elif c in IUPAC:
            seq.append("N")               # degeneratiecode: als onbekend tellen
            vervangen.add(c)
        else:
            genegeerd.add(c)

    waarschuwingen: list[str] = []
    if u_gezien:
        waarschuwingen.append("U gelezen als T (RNA-invoer)")
    if vervangen:
        waarschuwingen.append("degeneratiecodes als N gelezen: "
                              + " ".join(sorted(vervangen)))
    if genegeerd:
        waarschuwingen.append("onverwachte tekens weggelaten: "
                              + " ".join(sorted(genegeerd)))
    return "".join(seq), waarschuwingen


def read_fasta(path: str) -> list[tuple[str, str, list[str]]]:
    """Lees FASTA of platte sequentie; geeft (naam, sequentie, waarschuwingen)."""
    records: list[tuple[str, list[str]]] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                naam = line[1:].split()[0] if line[1:].split() else "seq"
                records.append((naam, []))
            else:
                if not records:
                    records.append(("seq", []))
                records[-1][1].append(line)

    uit = []
    for naam, stukken in records:
        seq, waarschuwingen = clean_sequence("".join(stukken))
        uit.append((naam, seq, waarschuwingen))
    return uit
