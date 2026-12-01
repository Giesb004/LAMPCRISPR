"""crRNA/protospacer-zoeker met IUPAC-PAM, voor Cas12a-achtige enzymen.

Cas12a: 5'-PAM-protospacer-3'  (PAM links van de spacer)
Cas9  : 5'-protospacer-PAM-3'  (PAM rechts van de spacer)
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

from .thermo import gc_percent, max_homopolymer, revcomp

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

# crRNA direct repeats (het "stemloop"-deel, 5' van de spacer).
SC_LB = "UAAUUUCUACUAAGUGUAGAU"   # LbCas12a, 21 nt
SC_AS = "UAAUUUCUACUCUUGUAGAU"    # AsCas12a, 20 nt

# Cas12b-sgRNA scaffold (AacCas12b-gebaseerd), 91 nt, spacer komt er 3' achter.
# Letterlijk uit Joung et al., STOPCovid, Materials and Methods:
# "AapCas12b Guide RNA targeting SARS-CoV-2 N gene" - PMC7273289.
SC_AAC = ("GUCUAGAGGACAGAAUUUUUCAACGGGUGUGCCAAUGGCCACUUUCCAGGUGGCAAAGCC"
          "CGUUGAGCUUCUCAAAUCUGAGAAGUGGCAC")

# Welke presets de webversie in het keuzemenu toont, in deze volgorde.
UI_ENZYMES = ["aapcas12b", "aaccas12b", "bthcas12b", "lbcas12a", "ascas12a"]

# Enzympresets. temp_max = hoogste temperatuur waarbij het enzym nog actief
# is; None betekent: niet thermostabiel, dus geen one-pot met LAMP.
ENZYMES = {
    # --- Cas12a: PAM 5' van de protospacer, korte crRNA-repeat ---
    "cas12a-nttn": {
        "pam": "NTTN", "side": 5, "spacer": (20, 23), "scaffold": SC_LB,
        "label": "Cas12a, ruime PAM (NTTN)", "temp_max": None,
        "note": "Ruime PAM-variant (o.a. enAsCas12a). Cas12a is niet "
                "thermostabiel: gebruik een twee-staps protocol (eerst LAMP, "
                "daarna de Cas-reactie bij 37 C).",
    },
    "cas12a-tttv": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_LB,
        "label": "Cas12a, strikte PAM (TTTV)", "temp_max": None,
        "note": "Klassieke Cas12a-PAM. Niet thermostabiel: twee-staps "
                "protocol.",
    },
    "lbcas12a": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_LB,
        "label": "LbCas12a (TTTV)", "temp_max": None,
        "note": "Lachnospiraceae bacterium ND2006. Niet thermostabiel: "
                "twee-staps protocol.",
    },
    "ascas12a": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_AS,
        "label": "AsCas12a (TTTV)", "temp_max": None,
        "note": "Acidaminococcus sp. BV3L6. Niet thermostabiel: twee-staps "
                "protocol.",
    },
    # --- Cas12b: thermostabiel, geschikt voor one-pot met LAMP ---
    "aapcas12b": {
        "pam": "TTN", "side": 5, "spacer": (20, 20), "scaffold": SC_AAC,
        "label": "AapCas12b - Alicyclobacillus acidiphilus (TTN)",
        "temp_max": 60.0,
        "note": "Thermostabiel, gebruikt in STOPCovid voor one-pot RT-LAMP. "
                "Activiteit valt weg boven ~60 C. Cas12b werkt met een lang, "
                "sgRNA van 111 nt: 91 nt scaffold + 20 nt spacer, zoals "
                "gepubliceerd in STOPCovid.",
    },
    "aaccas12b": {
        "pam": "TTN", "side": 5, "spacer": (20, 20), "scaffold": SC_AAC,
        "label": "AacCas12b - Alicyclobacillus acidoterrestris (TTN)",
        "temp_max": 60.0,
        "note": "Thermostabiel. Activiteit valt weg boven ~60 C. Het scaffold "
                "hier is het AacCas12b-scaffold uit STOPCovid; controleer het "
                "tegen het protocol van je leverancier.",
    },
    "bthcas12b": {
        "pam": "ATTN", "side": 5, "spacer": (19, 20), "scaffold": None,
        "label": "BthCas12b - Bacillus thermoamylovorans (ATTN)",
        "temp_max": 60.0,
        "note": "Strakkere PAM (ATTN). De verwerkte crRNA-spacer is 19 nt; "
                "20 nt wordt ook gebruikt. Het sgRNA-scaffold staat alleen in "
                "de supplementaire data van Teng et al. (2019) en is hier niet "
                "ingevuld: plak het zelf in het scaffold-veld.",
    },
    # --- Cas9: PAM 3' van de protospacer ---
    "spcas9": {
        "pam": "NGG", "side": 3, "spacer": (20, 20), "scaffold": None,
        "label": "SpCas9 (NGG)", "temp_max": None,
        "note": "PAM ligt 3' van de protospacer. Niet thermostabiel: "
                "twee-staps protocol.",
    },
}


@dataclass
class Settings:
    pam: str = "NTTN"
    pam_side: int = 5                      # 5 of 3
    spacer_len: tuple[int, int] = (20, 23)
    gc: tuple[float, float] = (25.0, 70.0)
    max_homopolymer: int = 4
    scaffold: str | None = "AAUUUCUACUAAGUGUAGAU"

    @classmethod
    def for_enzyme(cls, name: str) -> "Settings":
        key = name.lower()
        if key not in ENZYMES:
            raise KeyError(f"onbekend enzym: {name}; keuze uit "
                           f"{', '.join(sorted(ENZYMES))}")
        e = ENZYMES[key]
        return cls(pam=e["pam"], pam_side=e["side"],
                   spacer_len=e["spacer"], scaffold=e["scaffold"])


@dataclass
class Site:
    strand: str            # '+' of '-' t.o.v. de ingevoerde sequentie
    start: int             # plus-coordinaat, begin van PAM+protospacer-blok
    end: int               # plus-coordinaat, eind van het blok
    pam: str               # PAM, 5'->3' op de eigen streng
    protospacer: str       # protospacer (DNA), 5'->3' op de eigen streng
    spacer_rna: str        # crRNA-spacer (RNA), = protospacer
    gc: float
    region: str = ""       # 'core' | 'loopF' | 'loopB' | 'overig'
    conflict: str = ""     # welke primer je moet laten vallen
    score: float = 0.0
    note: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    def crrna(self, scaffold: str | None) -> str:
        return (scaffold or "") + self.spacer_rna


def _match_pam(seq: str, motif: str) -> bool:
    if len(seq) != len(motif):
        return False
    return all(b in IUPAC[m] for b, m in zip(seq, motif))


def _scan_strand(seq: str, strand: str, offset_map, st: Settings) -> list[Site]:
    out: list[Site] = []
    plen = len(st.pam)
    for slen in range(st.spacer_len[0], st.spacer_len[1] + 1):
        total = plen + slen
        for i in range(0, len(seq) - total + 1):
            block = seq[i:i + total]
            if "N" in block:
                continue
            if st.pam_side == 5:
                pam, proto = block[:plen], block[plen:]
            else:
                proto, pam = block[:slen], block[slen:]
            if not _match_pam(pam, st.pam):
                continue
            gc = gc_percent(proto)
            if not (st.gc[0] <= gc <= st.gc[1]):
                continue
            if max_homopolymer(proto) > st.max_homopolymer:
                continue
            a, b = offset_map(i, i + total)
            out.append(Site(strand, a, b, pam, proto,
                            proto.replace("T", "U"), round(gc, 1)))
    return out


def find_sites(seq: str, st: Settings | None = None,
               lo: int = 0, hi: int | None = None) -> list[Site]:
    """Zoek PAM+protospacer op beide strengen, volledig binnen [lo, hi)."""
    st = st or Settings()
    seq = seq.upper()
    hi = len(seq) if hi is None else hi
    window = seq[lo:hi]
    n = len(window)

    plus = _scan_strand(window, "+", lambda a, b: (lo + a, lo + b), st)
    rc = revcomp(window)
    minus = _scan_strand(rc, "-", lambda a, b: (lo + n - b, lo + n - a), st)

    sites = plus + minus
    for s in sites:
        s.score = round(_score(s, st), 3)
    sites.sort(key=lambda s: -s.score)
    return _dedupe(sites)


def _dedupe(sites: list[Site]) -> list[Site]:
    """Eén kandidaat per PAM-positie: dezelfde plek met een andere
    spacerlengte is geen tweede optie."""
    seen: set[tuple[str, int]] = set()
    out: list[Site] = []
    for s in sites:
        anchor = s.start if s.strand == "+" else s.end
        key = (s.strand, anchor)
        if key in seen:
            continue
        seen.add(key)
        out.append(s)
    return out


def _score(s: Site, st: Settings) -> float:
    sc = 10.0
    sc -= abs(s.gc - 50.0) * 0.06                 # GC richting 50%
    if st.pam_side == 5 and s.pam[1:3] == "TT":   # Cas12a
        if s.pam.startswith("T"):
            sc += 1.5                             # TTTN/TTT-achtig: sterkste PAM
        if len(s.pam) >= 4 and s.pam[3] in "ACG":
            sc += 0.5                             # ...V op positie 4
    if s.protospacer[:1] == "T":
        sc += 0.2
    if "TTTT" in s.protospacer:
        sc -= 1.0
    sc -= max(0, max_homopolymer(s.protospacer) - 3) * 0.4
    return sc


# --------------------------------------------------------------------------
# koppeling aan een LAMP-set
# --------------------------------------------------------------------------

def annotate_for_lampset(seq: str, lamp_set, st: Settings | None = None,
                         allow_loops: bool = True,
                         allow_core: bool = True,
                         keep_loops: bool = False) -> list[Site]:
    """Zoek crRNA-plekken in een LAMP-amplicon, gesorteerd op bruikbaarheid.

    allow_core / allow_loops bepalen welke regio's meedoen. Een plek in een
    loop-regio botst alleen echt met de loop-primer als ze elkaar overlappen;
    ligt het crRNA ernaast, dan kunnen beide. Met keep_loops=True vallen de
    overlappende plekken af, zodat LF en LB gegarandeerd blijven staan.
    """
    st = st or Settings()
    results: list[Site] = []

    if allow_core:
        c_lo, c_hi = lamp_set.core
        for s in find_sites(seq, st, c_lo, c_hi):
            s.region = "core"
            s.conflict = ""
            s.note = "tussen F1c en B1c; LF en LB blijven beide bruikbaar"
            results.append(s)

    if allow_loops:
        f_lo, f_hi = lamp_set.loop_f_region
        for s in find_sites(seq, st, f_lo, f_hi):
            s.region = "loopF"
            results.append(s)
        b_lo, b_hi = lamp_set.loop_b_region
        for s in find_sites(seq, st, b_lo, b_hi):
            s.region = "loopB"
            results.append(s)

    # Een loop-plek botst alleen met de loop-primer als ze overlappen.
    kept: list[Site] = []
    for s in results:
        if s.region in ("loopF", "loopB"):
            prim = lamp_set.lf if s.region == "loopF" else lamp_set.lb
            naam = "LF" if s.region == "loopF" else "LB"
            if prim is None:
                s.conflict = ""
                s.note = f"{s.region}-regio; er is geen {naam}-primer"
            elif s.start < prim.end and prim.start < s.end:
                if keep_loops:
                    continue            # zou de loop-primer kosten
                s.conflict = naam
                s.score -= 1.0
                s.note = f"overlapt de {naam}-primer; die moet je weglaten"
            else:
                s.conflict = ""
                s.note = (f"in de {s.region}-regio naast de {naam}-primer; "
                          f"beide blijven bruikbaar")
        s.score = round(s.score, 3)
        kept.append(s)

    kept.sort(key=lambda s: -s.score)
    return kept
