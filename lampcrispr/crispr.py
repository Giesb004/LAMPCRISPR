"""crRNA/protospacer-zoeker met IUPAC-PAM, voor Cas12a-achtige enzymen.

Cas12a: 5'-PAM-protospacer-3'  (PAM links van de spacer)
Cas9  : 5'-protospacer-PAM-3'  (PAM rechts van de spacer)
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

from .thermo import gc_percent, max_homopolymer, revcomp

# Watson-Crick-paren voor RNA. De spacer is RNA (T -> U), de scaffold ook.
RNA_PAAR = {"A": "U", "U": "A", "G": "C", "C": "G"}

# Hoeveel basen 5' van de PAM we meenemen als context. Nodig omdat de
# voorkeurs-PAM van Cas12b (ATTN) een base verder naar 5' kijkt dan het filter
# (TTN) afdwingt; zonder die context kan de score dat onderscheid niet zien.
FLANK5 = 2


def rna_pairing(spacer: str, other: str, seed_len: int = 6) -> tuple[int, int]:
    """Langste aaneengesloten Watson-Crick-paring tussen spacer en other.

    Geeft (langste paring overal, langste paring die de seed raakt), in nt.
    Paring is antiparallel: other wordt achterstevoren doorlopen.

    Waarom dit telt: Cas12a heeft de pseudoknoop van zijn direct repeat nodig
    om een werkend complex te vormen, en elk stuk RNA dat met die repeat kan
    paren verstoort dat - de spacer zelf inbegrepen. Creutzburg et al. (NAR
    2020, PMC7102956) vatten het samen als "base pairing of the direct repeat,
    other than with itself, was found to be detrimental to the activity of
    Cas12a", en wijzen de seed-regio aan als de plek waar dat het ergst is.
    """
    if not other:
        return (0, 0)
    beste = 0
    beste_seed = 0
    for i in range(len(spacer)):
        for j in range(len(other)):
            k = 0
            while (i + k < len(spacer) and j - k >= 0
                   and RNA_PAAR.get(spacer[i + k]) == other[j - k]):
                k += 1
            if k > beste:
                beste = k
            # raakt deze paring de seed (posities 1..seed_len, 1-gebaseerd)?
            if k and i < seed_len and k > beste_seed:
                beste_seed = k
    return (beste, beste_seed)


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
        "pam_prefer": "TTTV", "scaffold_is_repeat": True,
        "label": "Cas12a, ruime PAM (NTTN)", "temp_max": None,
        "note": "Ruime PAM-variant (o.a. enAsCas12a). Cas12a is niet "
                "thermostabiel: gebruik een twee-staps protocol (eerst LAMP, "
                "daarna de Cas-reactie bij 37 C).",
    },
    "cas12a-tttv": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_LB,
        "pam_prefer": None, "scaffold_is_repeat": True,
        "label": "Cas12a, strikte PAM (TTTV)", "temp_max": None,
        "note": "Klassieke Cas12a-PAM. Niet thermostabiel: twee-staps "
                "protocol.",
    },
    "lbcas12a": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_LB,
        "pam_prefer": None, "scaffold_is_repeat": True,
        "label": "LbCas12a (TTTV)", "temp_max": None,
        "note": "Lachnospiraceae bacterium ND2006. Niet thermostabiel: "
                "twee-staps protocol.",
    },
    "ascas12a": {
        "pam": "TTTV", "side": 5, "spacer": (20, 23), "scaffold": SC_AS,
        "pam_prefer": None, "scaffold_is_repeat": True,
        "label": "AsCas12a (TTTV)", "temp_max": None,
        "note": "Acidaminococcus sp. BV3L6. Niet thermostabiel: twee-staps "
                "protocol.",
    },
    # --- Cas12b: thermostabiel, geschikt voor one-pot met LAMP ---
    "aapcas12b": {
        "pam": "TTN", "side": 5, "spacer": (20, 20), "scaffold": SC_AAC,
        # ATTN is de gepubliceerde PAM van de zusterorthologen BthCas12b
        # en BhCas12b v4; voor deze twee is TTN het gepubliceerde motief.
        # Daarom voorkeur, geen filter. Het scaffold is hier een sgRNA van
        # 91 nt en geen Cas12a-achtige direct repeat, dus paring met de
        # seed wordt gestraft en niet afgekeurd.
        "pam_prefer": "ATTN", "scaffold_is_repeat": False,
        "label": "AapCas12b - Alicyclobacillus acidiphilus (TTN)",
        "temp_max": 60.0,
        "note": "Thermostabiel, gebruikt in STOPCovid voor one-pot RT-LAMP. "
                "Activiteit valt weg boven ~60 C. Cas12b werkt met een lang, "
                "sgRNA van 111 nt: 91 nt scaffold + 20 nt spacer, zoals "
                "gepubliceerd in STOPCovid.",
    },
    "aaccas12b": {
        "pam": "TTN", "side": 5, "spacer": (20, 20), "scaffold": SC_AAC,
        # ATTN is de gepubliceerde PAM van de zusterorthologen BthCas12b
        # en BhCas12b v4; voor deze twee is TTN het gepubliceerde motief.
        # Daarom voorkeur, geen filter. Het scaffold is hier een sgRNA van
        # 91 nt en geen Cas12a-achtige direct repeat, dus paring met de
        # seed wordt gestraft en niet afgekeurd.
        "pam_prefer": "ATTN", "scaffold_is_repeat": False,
        "label": "AacCas12b - Alicyclobacillus acidoterrestris (TTN)",
        "temp_max": 60.0,
        "note": "Thermostabiel. Activiteit valt weg boven ~60 C. Het scaffold "
                "hier is het AacCas12b-scaffold uit STOPCovid; controleer het "
                "tegen het protocol van je leverancier.",
    },
    "bthcas12b": {
        "pam": "ATTN", "side": 5, "spacer": (19, 20), "scaffold": None,
        "pam_prefer": None, "scaffold_is_repeat": False,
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
        "pam_prefer": None, "scaffold_is_repeat": False,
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

    # Voorkeurs-PAM als IUPAC-motief, uitgelijnd op het 3'-eind van de PAM en
    # desnoods langer dan `pam` zelf (dan wordt de 5'-context meegelezen).
    # Alleen zinvol waar het filter ruimer is dan de voorkeur: bij een filter
    # dat al TTTV eist valt er niets meer te verkiezen.
    pam_prefer: str | None = None
    pam_prefer_bonus: float = 1.0

    # Is `scaffold` een Cas12a-achtige direct repeat (die zijn pseudoknoop moet
    # vormen) of een lang Cas12b-sgRNA? Alleen bij een direct repeat wordt
    # paring met de seed afgekeurd; voor een sgRNA van 91 nt is het bewijs er
    # niet en wordt alleen gestraft.
    scaffold_is_repeat: bool = True
    seed_len: int = 6                 # PAM-proximale seed, posities 1..6
    scaffold_seed_pair_max: int = 4   # meer paring met de repeat in de seed
                                      # dan dit -> afkeuren
    scaffold_pair_from: int = 5       # straf vanaf deze paringslengte buiten
                                      # de seed
    scaffold_pair_penalty: float = 0.6   # per nt daarboven

    # Hoeveel bruikbare crRNA-plekken een set minstens moet opleveren. Een set
    # met maar een plek is kwetsbaar: werkt dat ene crRNA nat niet, dan is de
    # hele set onbruikbaar. Hoger zetten laat de zoeker sets kiezen waar meer
    # PAM-posities in passen - bij een core-plaatsing groeit de core daarvoor
    # zo nodig. Haalbaar is het niet altijd; de pipeline zakt dan terug en
    # meldt dat.
    min_sites: int = 1

    @classmethod
    def for_enzyme(cls, name: str) -> "Settings":
        key = name.lower()
        if key not in ENZYMES:
            raise KeyError(f"onbekend enzym: {name}; keuze uit "
                           f"{', '.join(sorted(ENZYMES))}")
        e = ENZYMES[key]
        return cls(pam=e["pam"], pam_side=e["side"],
                   spacer_len=e["spacer"], scaffold=e["scaffold"],
                   pam_prefer=e.get("pam_prefer"),
                   scaffold_is_repeat=e.get("scaffold_is_repeat", True))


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
    flank5: str = ""       # basen direct 5' van de PAM, voor de PAM-voorkeur
    scaffold_pair: int = 0       # langste paring spacer x scaffold (nt)
    scaffold_pair_seed: int = 0  # idem, maar rakend aan de seed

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
            spacer_rna = proto.replace("T", "U")
            # Paring tussen de spacer en de scaffold. Bij een Cas12a-achtige
            # direct repeat is paring met de seed vrijwel dodelijk voor de
            # activiteit, dus die kandidaten vallen af; bij een lang
            # Cas12b-sgRNA wordt alleen gestraft (zie _score).
            par = paar = 0
            if st.scaffold:
                par, paar = rna_pairing(spacer_rna, st.scaffold, st.seed_len)
                if st.scaffold_is_repeat and paar > st.scaffold_seed_pair_max:
                    continue
            flank = seq[max(0, i - FLANK5):i] if st.pam_side == 5 else ""
            a, b = offset_map(i, i + total)
            out.append(Site(strand, a, b, pam, proto,
                            spacer_rna, round(gc, 1),
                            flank5=flank, scaffold_pair=par,
                            scaffold_pair_seed=paar))
    return out


def find_sites(seq: str, st: Settings | None = None,
               lo: int = 0, hi: int | None = None) -> list[Site]:
    """Zoek PAM+protospacer op beide strengen, volledig binnen [lo, hi)."""
    st = st or Settings()
    seq = seq.upper()
    hi = len(seq) if hi is None else hi
    # Het venster wordt aan beide kanten met FLANK5 verbreed, puur zodat de
    # 5'-context van een PAM op de regiogrens niet wegvalt; kandidaten die
    # daardoor buiten [lo, hi) zouden vallen worden hieronder weggefilterd.
    w_lo = max(0, lo - FLANK5)
    w_hi = min(len(seq), hi + FLANK5)
    window = seq[w_lo:w_hi]
    n = len(window)

    plus = _scan_strand(window, "+", lambda a, b: (w_lo + a, w_lo + b), st)
    rc = revcomp(window)
    minus = _scan_strand(rc, "-", lambda a, b: (w_lo + n - b, w_lo + n - a), st)

    sites = [x for x in plus + minus if lo <= x.start and x.end <= hi]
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


def pam_matches_prefer(s: Site, st: Settings) -> bool:
    """Past de PAM, met zijn 5'-context, op het voorkeursmotief?

    Het motief ligt uitgelijnd op het 3'-eind van de PAM en mag langer zijn dan
    de PAM zelf; de ontbrekende basen komen dan uit `flank5`. Is er te weinig
    context bewaard, dan is het antwoord nee - liever geen bonus dan een bonus
    op een gok.
    """
    motief = st.pam_prefer
    if not motief or st.pam_side != 5:
        return False
    venster = (s.flank5 + s.pam)[-len(motief):]
    if len(venster) < len(motief):
        return False
    return _match_pam(venster, motief)


def _score(s: Site, st: Settings) -> float:
    sc = 10.0
    sc -= abs(s.gc - 50.0) * 0.06                 # GC richting 50%
    # PAM-voorkeur. Eerder stond hier een bonus voor "PAM begint met T" plus
    # een bonus voor een V op positie 4. Bij een filter van TTTV zijn die
    # allebei per definitie waar: ze telden 2,0 punt op bij elke kandidaat en
    # rangschikten niets. Bij een filter van TTN gold de eerste bonus juist
    # alleen voor PAM = TTT, dus daar werd de T op de laatste positie beloond
    # terwijl geen enkele bron die voorkeur noemt. Nu komt de voorkeur uit het
    # enzym zelf, en alleen waar het filter ruimer is dan de voorkeur.
    if pam_matches_prefer(s, st):
        sc += st.pam_prefer_bonus
    if s.protospacer[:1] == "T":
        sc += 0.2
    if "TTTT" in s.protospacer:
        sc -= 1.0
    sc -= max(0, max_homopolymer(s.protospacer) - 3) * 0.4
    # Paring met de scaffold. In de seed is dit al afgekeurd bij een direct
    # repeat; wat hier overblijft is paring verderop, plus de seed-gevallen van
    # een lang sgRNA waar het bewijs te dun is om af te keuren.
    ergste = max(s.scaffold_pair_seed, s.scaffold_pair)
    if ergste >= st.scaffold_pair_from:
        sc -= (ergste - st.scaffold_pair_from + 1) * st.scaffold_pair_penalty
    return sc


# --------------------------------------------------------------------------
# koppeling aan een LAMP-set
# --------------------------------------------------------------------------

def annotate_for_lampset(seq: str, lamp_set, st: Settings | None = None,
                         allow_loops: bool = True,
                         allow_core: bool = True) -> list[Site]:
    """Zoek crRNA-plekken in een LAMP-amplicon, gesorteerd op bruikbaarheid.

    allow_core / allow_loops bepalen welke regio's meedoen. Een plek in een
    loop-regio botst alleen echt met de loop-primer als ze elkaar overlappen;
    ligt het crRNA ernaast, dan kunnen beide en blijft de primer staan.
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
