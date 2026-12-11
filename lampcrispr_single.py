#!/usr/bin/env python3
"""lampcrispr 0.1.0 - LAMP-primerdesign met een CRISPR-crRNA-plek.

Eén bestand, geen dependencies, Python 3.10+.

    python3 lampcrispr_single.py target.fasta --top 3
    python3 lampcrispr_single.py --seq ACGT... --enzyme lbcas12a
    python3 lampcrispr_single.py target.fasta --json

Automatisch samengevoegd uit de losse modules door build_single.py.
De klasse Settings uit design.py heet hier LampSettings, die uit crispr.py
CrisprSettings.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import asdict, dataclass, field, replace
from functools import lru_cache

R = 1.9872  # cal/(mol*K)


# ======================================================================
# thermo.py
# Thermodynamica voor oligo's: nearest-neighbour Tm, GC, 3'-eind stabiliteit.
#
# Parameters: SantaLucia (1998) "unified" nearest-neighbour set.
# Zoutcorrectie: SantaLucia & Hicks (2004), entropie-gebaseerd.
# ======================================================================





# dinucleotide -> (dH kcal/mol, dS cal/(mol*K))
NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}

# dinucleotide -> dG37 (kcal/mol)
NN_DG = {
    "AA": -1.00, "TT": -1.00,
    "AT": -0.88,
    "TA": -0.58,
    "CA": -1.45, "TG": -1.45,
    "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28,
    "GA": -1.30, "TC": -1.30,
    "CG": -2.17,
    "GC": -2.24,
    "GG": -1.84, "CC": -1.84,
}

DG_REF_C = 37.0   # de temperatuur waar NN_DG hierboven bij hoort
# Gemiddelde stapelingsentropie over de 16 dinucleotiden, voor het meeschuiven
# van drempels met de temperatuur.
MEAN_DS = sum(v[1] for v in NN.values()) / len(NN)


def dg_end_threshold(ref: float, n: int, temp_c: float = DG_REF_C) -> float:
    """Schuif een eind-dG drempel mee met de reactietemperatuur.

    De -4,0 kcal/mol van Primer Explorer en NEB hoort bij 37 C. Bij 65 C is
    hetzelfde eind ongeveer 3,1 kcal/mol minder stabiel (n-1 stapelingen maal
    de gemiddelde entropie maal 28 graden), dus dezelfde eis luidt daar
    ongeveer -0,9. Zonder die correctie zou de drempel bij 65 C de helft van
    de gepubliceerde primers afkeuren: hun 3'-einden hebben daar mediaan -4,0.

    De voorspelling klopt met de meting: over 220 gepubliceerde primers
    verschuift het 3'-eind van mediaan -7,0 bij 37 C naar -4,0 bij 65 C, een
    verschuiving van 3,0 tegen de 3,1 die deze formule geeft.
    """
    if temp_c == DG_REF_C:
        return ref
    return ref - (temp_c - DG_REF_C) * (n - 1) * MEAN_DS / 1000.0


@lru_cache(maxsize=1 << 12)
def nn_dg(pair: str, temp_c: float = DG_REF_C) -> float:
    """Stapelingsenergie van een dinucleotide bij `temp_c`.

    dG(T) = dH - T*dS, met dH in kcal/mol en dS in cal/(mol*K) uit de
    SantaLucia-tabel hierboven. Bij 37 C komt dit op 0,02 kcal/mol na uit op
    NN_DG; die tabel is de afgeronde literatuurwaarde en wordt daarom bij
    precies 37 C gebruikt, zodat eerdere getallen reproduceerbaar blijven.

    Dit is belangrijker dan het lijkt. Een LAMP-reactie draait op 65 C, niet
    op 37. Per gestapeld basenpaar scheelt dat ongeveer 0,6 kcal/mol, dus een
    dimeer van zes stapelingen is bij 65 C zo'n 3,6 kcal/mol minder stabiel
    dan het dG37 suggereert. NEB rekent hun secundaire structuren dan ook bij
    65 C (technical note 2025, figuur 10).
    """
    if temp_c == DG_REF_C:
        return NN_DG.get(pair, 0.0)
    h, sdg = NN.get(pair, (0.0, 0.0))
    return h - (temp_c + 273.15) * sdg / 1000.0


INIT_GC = (0.1, -2.8)   # initiatie met terminale G/C
INIT_AT = (2.3, 4.1)    # initiatie met terminale A/T

COMPLEMENT = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv",
                           "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


@lru_cache(maxsize=1 << 18)
def gc_percent(seq: str) -> float:
    seq = seq.upper()
    if not seq:
        return 0.0
    return 100.0 * sum(1 for b in seq if b in "GC") / len(seq)


@lru_cache(maxsize=1 << 18)
def enthalpy_entropy(seq: str) -> tuple[float, float]:
    seq = seq.upper()
    dh = ds = 0.0
    for i in range(len(seq) - 1):
        pair = seq[i:i + 2]
        if pair not in NN:  # degeneratie / N -> negeer stack
            continue
        h, s = NN[pair]
        dh += h
        ds += s
    for terminal in (seq[0], seq[-1]):
        h, s = INIT_GC if terminal in "GC" else INIT_AT
        dh += h
        ds += s
    return dh, ds


@lru_cache(maxsize=1 << 18)
def tm(seq: str, dnac_nM: float = 250.0, na_mM: float = 50.0,
       mg_mM: float = 0.0, dntp_mM: float = 0.0) -> float:
    """Smelttemperatuur (°C) volgens nearest-neighbour.

    Mg2+ wordt via de gangbare vuistregel omgerekend naar een
    monovalent equivalent: [Na+]eq = [Na+] + 120*sqrt([Mg2+] - [dNTP]).
    """
    seq = seq.upper()
    if len(seq) < 2:
        return float("nan")
    dh, ds = enthalpy_entropy(seq)

    na_eq = na_mM
    free_mg = max(mg_mM - dntp_mM, 0.0)
    if free_mg > 0:
        na_eq += 120.0 * math.sqrt(free_mg)
    na = max(na_eq, 1e-3) / 1000.0  # mol/L

    ds_corr = ds + 0.368 * (len(seq) - 1) * math.log(na)
    ct = dnac_nM * 1e-9
    return (dh * 1000.0) / (ds_corr + R * math.log(ct)) - 273.15


def dg_end(seq: str, n: int = 5, three_prime: bool = True,
           temp_c: float = DG_REF_C) -> float:
    """dG (kcal/mol) van de laatste n nt aan het 3'- of 5'-eind.

    Som van de nearest-neighbour stacks, zonder initiatietermen. De drempel
    van -4 kcal/mol van Primer Explorer en NEB hoort bij 37 C; bij een andere
    `temp_c` hoort een andere drempel, geijkt op de praktijk.
    """
    seq = seq.upper()
    sub = seq[-n:] if three_prime else seq[:n]
    return sum(nn_dg(sub[i:i + 2], temp_c) for i in range(len(sub) - 1))


@lru_cache(maxsize=1 << 18)
def gc_run_3p(seq: str, window: int = 6) -> int:
    """Langste reeks G/C in de laatste `window` nt van het 3'-eind.

    NEB raadt een GC-klem in de laatste zes basen aan, maar waarschuwt tegen
    meer dan drie G's of C's achter elkaar aan dat eind: dat geeft minder
    robuuste sets en lastiger synthese. Op 220 gepubliceerde primers met een
    vrij 3'-eind heeft 5% er meer dan drie.
    """
    staart = seq.upper()[-window:]
    best = nu = 0
    for c in staart:
        nu = nu + 1 if c in "GC" else 0
        if nu > best:
            best = nu
    return best


@lru_cache(maxsize=1 << 18)
def max_homopolymer(seq: str) -> int:
    best = run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best if seq else 0


@lru_cache(maxsize=1 << 17)
def max_self_complement(seq: str, min_len: int = 4) -> int:
    """Langste zelf-complementaire match (ruwe hairpin/dimer-indicator)."""
    rc = revcomp(seq)
    n = len(seq)
    best = 0
    # langste gemeenschappelijke substring van seq en zijn revcomp
    prev = [0] * (n + 1)
    for i in range(1, n + 1):
        cur = [0] * (n + 1)
        for j in range(1, n + 1):
            if seq[i - 1] == rc[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best = cur[j]
        prev = cur
    return best if best >= min_len else 0


# ---------------------------------------------------------------------------
# Dimeren en hairpins
# ---------------------------------------------------------------------------
# Twee oligo's kunnen aan elkaar plakken. Hoe erg dat is hangt niet af van het
# aantal basen maar van de vrije energie: vier GC-paren zijn ruim twee keer zo
# stabiel als vier AT-paren. Daarom wordt hier de dG37 van de best passende
# uitlijning berekend met dezelfde nearest-neighbour parameters als de Tm.

def _stack_dg(a: str, b: str, temp_c: float = DG_REF_C) -> float:
    """dG bij `temp_c` van een uitlijning waarin a[i] tegenover b[i] staat.

    b is al omgedraaid, zodat posities recht tegenover elkaar liggen. Alleen
    aaneengesloten stukken echte paren tellen mee; een mismatch breekt de
    stapeling af.
    """
    paar = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
    beste = 0.0
    huidig = 0.0
    vorig_paar = False
    for i in range(len(a)):
        if (a[i], b[i]) in paar:
            if vorig_paar:
                huidig += nn_dg(a[i - 1] + a[i], temp_c)
                beste = min(beste, huidig)
            else:
                huidig = 0.0
            vorig_paar = True
        else:
            vorig_paar = False
            huidig = 0.0
    return beste


def dimer_dg(a: str, b: str, three_prime_window: int = 5,
             temp_c: float = DG_REF_C) -> tuple[float, float]:
    """Sterkste dimeer tussen a en b.

    Geeft (dG van de sterkste uitlijning, dG van de sterkste uitlijning die
    het 3'-eind van a of b betrekt). Dat tweede getal is het belangrijkst: een
    dimeer waarbij een 3'-eind vastzit kan verlengd worden en kost je reactie.
    """
    a = a.upper()
    b_rev = b.upper()[::-1]
    beste = 0.0
    beste_3p = 0.0
    for verschuiving in range(-(len(b_rev) - 1), len(a)):
        stuk_a = []
        stuk_b = []
        posities = []
        for i in range(len(a)):
            j = i - verschuiving
            if 0 <= j < len(b_rev):
                stuk_a.append(a[i])
                stuk_b.append(b_rev[j])
                posities.append((i, len(b_rev) - 1 - j))
        if len(stuk_a) < 2:
            continue
        dg = _stack_dg("".join(stuk_a), "".join(stuk_b), temp_c)
        if dg < beste:
            beste = dg
        # betrekt deze uitlijning een 3'-eind?
        raakt_3p = any(i >= len(a) - three_prime_window
                       or j >= len(b) - three_prime_window
                       for i, j in posities)
        if raakt_3p and dg < beste_3p:
            beste_3p = dg
    return round(beste, 2), round(beste_3p, 2)


def hairpin_3p_dg(seq: str, min_lus: int = 3, temp_c: float = DG_REF_C,
                  window: int = 3) -> float:
    """Sterkste haarspeld waarvan de stam het 3'-eind betrekt.

    NEB (technical note 2025, figuur 8): een haarspeld midden in een primer is
    meestal onschuldig, maar een die het 3'-eind vastzet kan door de
    polymerase verlengd worden en zichzelf vermenigvuldigen. Ook een stam die
    een of twee basen van het eind afligt kan dat nog. Vandaar `window`: het
    3'-eind telt mee zodra de stam binnen `window` nt van het eind komt.
    """
    seq = seq.upper()
    paar = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
    beste = 0.0
    n = len(seq)
    for i in range(n):
        for j in range(i + min_lus + 1, n):
            dg = 0.0
            k = 0
            while i - k >= 0 and j + k < n and (seq[i - k], seq[j + k]) in paar:
                if k > 0:
                    dg += nn_dg(seq[i - k] + seq[i - k + 1], temp_c)
                    if dg < beste and (j + k) >= n - window:
                        beste = dg
                k += 1
    return round(beste, 2)


def hairpin_count(seq: str, drempel: float, min_lus: int = 3,
                  temp_c: float = DG_REF_C) -> int:
    """Aantal haarspelden met een stam onder `drempel`.

    NEB's figuur 10 onderscheidt een goede van een slechte primerset niet op
    de sterkste structuur maar op het **aantal** structuren onder -3 en -4
    kcal/mol bij 65 C. Een set kan een opvallende haarspeld hebben en verder
    schoon zijn, of overal een beetje plakken; dat tweede is wat zij zien bij
    de sets met een oplopende basislijn.

    Geteld worden verschillende stam-posities (i, j): elke combinatie van een
    linker- en rechterhelft telt een keer, ongeacht hoe lang de stam doorloopt.
    """
    seq = seq.upper()
    paar = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
    n = len(seq)
    aantal = 0
    for i in range(n):
        for j in range(i + min_lus + 1, n):
            dg = 0.0
            k = 0
            while i - k >= 0 and j + k < n and (seq[i - k], seq[j + k]) in paar:
                if k > 0:
                    dg += nn_dg(seq[i - k] + seq[i - k + 1], temp_c)
                    if dg <= drempel:
                        aantal += 1
                        break
                k += 1
    return aantal


def dimer_count(a: str, b: str, drempel: float,
                temp_c: float = DG_REF_C) -> int:
    """Aantal uitlijningen tussen a en b met een dG onder `drempel`."""
    a = a.upper()
    b_rev = b.upper()[::-1]
    aantal = 0
    for verschuiving in range(-(len(b_rev) - 1), len(a)):
        stuk_a = []
        stuk_b = []
        for i in range(len(a)):
            j = i - verschuiving
            if 0 <= j < len(b_rev):
                stuk_a.append(a[i])
                stuk_b.append(b_rev[j])
        if len(stuk_a) < 2:
            continue
        if _stack_dg("".join(stuk_a), "".join(stuk_b), temp_c) <= drempel:
            aantal += 1
    return aantal


def hairpin_dg(seq: str, min_lus: int = 3,
               temp_c: float = DG_REF_C) -> float:
    """Sterkste haarspeld in een oligo: dG van de stam bij `temp_c`."""
    seq = seq.upper()
    paar = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
    beste = 0.0
    n = len(seq)
    for i in range(n):
        for j in range(i + min_lus + 1, n):
            # stam vanaf i naar links en vanaf j naar rechts
            dg = 0.0
            k = 0
            while i - k >= 0 and j + k < n and (seq[i - k], seq[j + k]) in paar:
                if k > 0:
                    dg += nn_dg(seq[i - k] + seq[i - k + 1], temp_c)
                    if dg < beste:
                        beste = dg
                k += 1
    return round(beste, 2)


# ======================================================================
# seqio.py
# Sequentie-invoer opschonen, gelijk aan wat de webversie doet.
#
# Mensen plakken sequenties met regelnummers erin, met spaties per tien basen,
# of als RNA. Dat hoort gewoon te werken in plaats van stilletjes een rij N'en
# op te leveren.
# ======================================================================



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


# ======================================================================
# design.py
# LAMP-primerdesign (F3, F2/F1c -> FIP, B1c/B2 -> BIP, B3, LF, LB).
#
# Coordinaten zijn altijd half-open [start, end) op de plus-streng van het
# ingevoerde target. Regio-ordening op de plus-streng:
#
#     F3 ---- F2 --(LF)-- F1 ==core== B1 --(LB)-- B2 ---- B3
#
# Primers:
#     F3  = plus[F3]
#     FIP = revcomp(plus[F1]) + plus[F2]        (= F1c + F2)
#     BIP = plus[B1] + revcomp(plus[B2])        (= B1c + B2)
#     B3  = revcomp(plus[B3])
#     LF  = revcomp(plus[F2.end : F1.start])    (subwindow)
#     LB  = plus[B1.end : B2.start]             (subwindow)
# ======================================================================






# De Tm-vensters hieronder zijn geijkt bij 50 mM Na+, geen Mg2+, 250 nM oligo.
# Verandert iemand die condities, dan schuift elke Tm mee en zouden de vensters
# ineens iets anders betekenen: met 8 mM Mg2+ stijgt elke Tm ruim 10 graden, en
# met onveranderde vensters kiest de zoeker dan 10 graden zwakkere primers
# zonder dat er iets zichtbaar misgaat. Daarom schuiven de vensters mee met de
# condities, even hard als de Tm van een representatieve LAMP-primer.
def band_pen(v: float, vrij_lo: float, vrij_hi: float,
             rand_lo: float, rand_hi: float, gewicht: float = 1.0) -> float:
    """Straf met een vlakke bodem.

    Binnen [vrij_lo, vrij_hi] kost de maat niets; op rand_lo of rand_hi kost
    hij precies `gewicht`, en daarbuiten loopt hij in hetzelfde tempo door.
    De vrije band is p25-p75 van 41 gepubliceerde sets, de rand p5-p95 (zie
    validation/calibrate.py).

    Zo stuurt de score niet op een punt maar op een gebied. Een puntoptimum
    met gewicht 1,0 per graad - wat hier eerder stond - maakte het Tm-verschil
    tot op 0,1 C belangrijker dan elk ander criterium bij elkaar, terwijl geen
    enkele studie zegt dat het midden van een venster beter is dan de rand.
    """
    if vrij_lo <= v <= vrij_hi:
        return 0.0
    if v < vrij_lo:
        span = vrij_lo - rand_lo
        return gewicht * (vrij_lo - v) / span if span > 0 else 0.0
    span = rand_hi - vrij_hi
    return gewicht * (v - vrij_hi) / span if span > 0 else 0.0


REF_OLIGO = "ACGTGACCTGATCGAATCGGTT"   # 22 nt, 50% GC

# Primers in een LAMP-reactie zitten er niet in gelijke hoeveelheden in. De
# standaardverhouding van NEB en Eiken is 8 : 2 : 1 - FIP/BIP 1,6 uM, LF/LB
# 0,4 uM, F3/B3 0,2 uM - omdat ze verschillend werk doen: FIP/BIP drijven elke
# ronde, loop-primers versnellen, en F3/B3 verdringen alleen bij de start.
#
# Die factor 8 verschuift de Tm. Op een gemeenschappelijke 250 nM rekenen, wat
# hier eerder gebeurde, maakt de ladder in de buis ongeveer 3 C vlakker dan hij
# is: over 41 gepubliceerde sets is F1c - F3 dan +3,5 C, en op de echte
# concentraties +6,3 C. De vensters en banden hieronder zijn daarom geijkt op
# de werkconcentratie per rol.
CONC_FACTOR = {"outer": 0.8, "mid": 6.4, "inner": 6.4, "loop": 1.6}


def conc_for(st: "LampSettings", rol: str) -> float:
    """Werkconcentratie van een rol, als veelvoud van de basisconcentratie."""
    return st.dnac_nM * CONC_FACTOR[rol]


def windows_for_temp(st: "LampSettings", reaction_temp: float) -> dict:
    """Tm-vensters bij een andere reactietemperatuur dan 65 C.

    De eis is dat primers annealen bij de reactietemperatuur, niet dat ze er
    precies op smelten: een primer met een Tm ruim boven de reactie anneal t
    prima. Bij afkoelen zakt daarom alleen de ondergrens mee en blijft de
    bovengrens staan, zodat primers van normale lengte toegestaan blijven. Het
    optimum blijft op de 65 C-waarde staan (tm_opt_shift), anders zou de
    strafterm alsnog de kortste primers voortrekken.

    Dat sluit aan op wat gepubliceerde assays doen: de sets die bij 56 tot 60 C
    draaien hebben een mediane primerlengte van 19 nt en een mediane Tm van
    56,6 C, tegen 20 nt en 56,9 C bij 63 tot 65 C. Ze verzwakken hun primers
    dus niet. Bij opwarmen schuift wel alles mee: boven 65 C heb je stabielere
    primers nodig.
    """
    d = reaction_temp - 65.0
    velden = ("tm_outer", "tm_mid", "tm_inner", "tm_loop", "tm_loop_relaxed")
    if d > 0:
        uit = {f: (getattr(st, f)[0] + d, getattr(st, f)[1] + d) for f in velden}
        uit["tm_opt_shift"] = 0.0
        return uit
    uit = {f: (getattr(st, f)[0] + d, getattr(st, f)[1]) for f in velden}
    # alleen de ondergrens zakt, dus het midden zakt met d/2: terugzetten
    uit["tm_opt_shift"] = -d / 2.0
    return uit


def salt_shift(st: "LampSettings") -> float:
    """Hoeveel de Tm-schaal verschoven is t.o.v. waar de vensters bij horen."""
    return (tm(REF_OLIGO, st.dnac_nM, st.na_mM, st.mg_mM, st.dntp_mM)
            - tm(REF_OLIGO, st.cal_dnac_nM, st.cal_na_mM, st.cal_mg_mM,
                 st.cal_dntp_mM))


def effective_windows(st: "LampSettings") -> dict:
    """De Tm-vensters waar design() echt mee rekent, condities meegerekend."""
    d = salt_shift(st)
    velden = ("tm_outer", "tm_mid", "tm_inner", "tm_loop", "tm_loop_relaxed")
    return {f: (round(getattr(st, f)[0] + d, 2), round(getattr(st, f)[1] + d, 2))
            for f in velden}


def _with_salt_windows(st: "LampSettings") -> "LampSettings":
    d = salt_shift(st)
    if abs(d) < 0.005:
        return st
    return replace(st, cal_na_mM=st.na_mM, cal_mg_mM=st.mg_mM,
                   cal_dntp_mM=st.dntp_mM, cal_dnac_nM=st.dnac_nM,
                   **effective_windows(st))


# --------------------------------------------------------------------------
# instellingen
# --------------------------------------------------------------------------

@dataclass
class LampSettings:
    # lengtes (min, max)
    # Ondergrens 18 nt: een 16-mer komt in een humaan genoom naar verwachting
    # ~1,4 keer voor (4^16 = 4,3e9 tegen 6,2e9 posities op beide strengen), een
    # 18-mer 0,09 keer. Korter dan 18 nt wordt daarmee een specificiteitsrisico
    # bij een humane achtergrond, en de 41 gepubliceerde sets hebben er een
    # mediaan van 20.
    # Bovengrens 25 nt: 68 van de 302 gepubliceerde primers (23%) is langer
    # dan 22 nt, bij F1c 14/41 en bij LB 12/29. Langer maken is de gangbare
    # manoeuvre op een AT-rijk target, waar 22 nt het Tm-venster niet haalt.
    len_f3: tuple[int, int] = (18, 25)
    len_f2: tuple[int, int] = (18, 25)
    len_f1: tuple[int, int] = (18, 25)
    len_loop: tuple[int, int] = (18, 26)

    # Tm-vensters (°C), geijkt op 41 gepubliceerde LAMP-sets bij exact de
    # condities hieronder (50 mM Na+, geen Mg2+, 250 nM oligo). Verander je
    # die condities, dan moeten deze vensters mee: met 8 mM Mg2+ stijgt elke
    # Tm ongeveer 10 °C. De eerder gebruikte Primer Explorer-getallen
    # (58-63 / 63-67) horen bij een andere Tm-conventie en keurden vrijwel
    # elke gepubliceerde set af.
    # Elk venster bij de werkconcentratie van die rol, zodat de getallen de Tm
    # in de buis zijn. Gepubliceerde praktijk (p5-p95): outer 51,3-57,3,
    # mid 53,8-62,3, loop 55,2-60,8, inner 58,0-64,8.
    tm_outer: tuple[float, float] = (50.0, 60.0)   # F3, B3   bij 0,2 uM
    tm_mid: tuple[float, float] = (52.0, 64.0)     # F2, B2   bij 1,6 uM
    tm_inner: tuple[float, float] = (56.0, 67.0)   # F1c, B1c bij 1,6 uM
    tm_loop: tuple[float, float] = (54.0, 63.0)    # LF, LB   bij 0,4 uM
    tm_loop_relaxed: tuple[float, float] = (48.0, 68.0)  # nood-venster
    # De strafterm trekt naar het midden van het venster. Zakt bij een lagere
    # reactietemperatuur alleen de ondergrens (zie windows_for_temp), dan
    # verschuift dat midden en zou de zoeker alsnog de zwakste primers
    # voortrekken. Deze verschuiving zet het optimum terug op de waarde die bij
    # 65 C hoort.
    tm_opt_shift: float = 0.0

    gc: tuple[float, float] = (30.0, 70.0)   # 302 gepubliceerde primers: p5 33, p95 65
    max_homopolymer: int = 4          # 5+ identieke basen wordt afgekeurd
    # NEB: hoogstens 3 G's of C's achter elkaar aan het 3'-eind. Niet
    # afkeuren maar straffen: 5% van de gepubliceerde primers heeft er meer.
    gc_run_3p_max: int = 3
    gc_run_3p_penalty: float = 0.25
    # 3'-eind dG37 moet hier onder liggen. -4,0 is de drempel van Primer
    # Explorer en de NEB-tool; op de 220 gepubliceerde primers met een vrij
    # 3'-eind faalt er precies een (1 van de 41 sets), en op een willekeurig
    # target verdwijnt 3-6% van de kandidaten zonder dat er een set wegvalt.
    # De temperatuur waarbij alle dG's gerekend worden. Een LAMP-reactie draait
    # op 65 C, niet op 37: per gestapeld basenpaar scheelt dat ~0,6 kcal/mol,
    # dus een dimeer van zes stapelingen is bij 65 C zo'n 3,6 kcal/mol minder
    # stabiel dan zijn dG37. NEB rekent hun secundaire structuren ook bij 65 C.
    # Dit veld volgt de reactietemperatuur.
    dg_temp: float = 65.0
    # Drempel bij 37 C, zoals Primer Explorer en NEB hem opgeven; hij schuift
    # mee met dg_temp (zie dg_end_threshold).
    dg_end_max: float = -4.0
    # NEB rekent dit over de laatste 6 nt, niet 5. Op 220 gepubliceerde
    # primers met een vrij 3'-eind faalt dan niemand meer op -4,0 (tegen 1 bij
    # 5 nt), dus de eis wordt iets milder; het is wel wat NEB specificeert.
    dg_end_len: int = 6
    # Het 5'-eind van F1c/B1c wordt in FIP/BIP het eind dat de lus vormt, dus
    # daar telt stabiliteit; bij de andere primers is het 3'-eind het eind dat
    # verlengd wordt, en dat dekt de regel hierboven al af. Primer Explorer en
    # de NEB-tool hanteren hier -4,0. Op 82 gepubliceerde F1c/B1c-primers haalt
    # 100% die drempel en blijven alle 41 sets overeind; dezelfde eis op alle
    # primers zou 8 van de 41 sets wegstrepen.
    dg_end5_max: float = -4.0

    # afstanden (nt)
    f2_to_f1: tuple[int, int] = (55, 90)      # F1.end - F2.start; gepubliceerd
                                              # p5-p95 is 59-85, niet 40-60
    gap_f3_f2: tuple[int, int] = (0, 60)      # F2.start - F3.end
    amplicon: tuple[int, int] = (120, 200)    # B2.end - F2.start
    core: tuple[int, int] = (0, 100)          # B1.start - F1.end
    loop_room_any: int = 0    # minstens een loop-regio zo groot (0 = geen eis)
    max_f3_b3: int = 300                      # B3.end - F3.start

    # condities voor Tm-berekening
    dnac_nM: float = 250.0
    na_mM: float = 50.0
    mg_mM: float = 0.0
    dntp_mM: float = 0.0

    # condities waarbij de Tm-vensters hierboven geijkt zijn; wijkt de reactie
    # hiervan af, dan schuiven de vensters mee (zie salt_shift hierboven)
    cal_dnac_nM: float = 250.0
    cal_na_mM: float = 50.0
    cal_mg_mM: float = 0.0
    cal_dntp_mM: float = 0.0

    # zoekruimte-limieten
    max_half_sets: int = 1500
    per_anchor: int = 25
    per_pos: int = 8                  # lengtevarianten per ankerpositie
    max_sets: int = 1500   # kandidaten die doorgaan naar de crRNA-stap
    dedupe_grid: int = 4   # rastermaat voor de voorselectie (nt)
    # 0 = geen afstandseis tussen getoonde sets. De beste regio mag de hele
    # lijst vullen; wie varianten op afstand wil, zet dit hoger. Bijna-gelijke
    # sets worden sowieso al weggedund door dedupe_grid hieronder.
    min_separation: int = 0
    # Drempels voor dimeren en hairpins, gemeten als p90 over 41 gepubliceerde
    # sets: daaronder zit 10% van wat aantoonbaar werkt. Melden, niet afkeuren.
    dimer_warn_dg: float = -12.0
    hairpin_warn_dg: float = -7.0
    # Hoeveel van de LAMP-ranglijst nog door de dimeerweging gaat. Dat is te
    # duur voor duizenden sets (ongeveer 5 ms per set), dus alleen over de
    # kop van de lijst; de banden hieronder bepalen daar de straf.
    duplex_pool: int = 400
    # De core is de regio tussen F1c en B1c: in de dumbbell het enkelstrengs
    # stuk tussen de twee haarspelden, NIET de steel (dat is de F1c:F1-duplex,
    # dus de F1c-primer zelf). Geen studie meet de F1c-B1c afstand tegen
    # amplificatiesnelheid, dus stuurt band_core hieronder puur op de
    # gepubliceerde praktijk: mediaan 8 nt, p75 12, p95 28, maximaal 32.
    loop_penalty: float = 6.0         # straf per ontbrekende loop-primer
    want_loops: int = 2               # 2 = LF en LB gewenst, 1 = minstens een, 0 = optioneel

    # ---- geijkte banden ------------------------------------------------
    # (vrij_lo, vrij_hi, rand_lo, rand_hi), zie band_pen hierboven. De
    # getallen komen uit validation/calibrate.py, dat ze opnieuw uitrekent
    # over validation/published_sets.json en meldt zodra ze hier afwijken.
    # Elk gewicht is zo gekozen dat een maat op de rand van de gepubliceerde
    # praktijk ongeveer een punt kost, zodat de score leest als "op hoeveel
    # criteria zit deze set aan de rand van wat mensen publiceren".
    band_tm_outer: tuple = (52.4, 56.4, 51.3, 57.3)
    band_tm_mid: tuple = (55.6, 60.0, 53.8, 62.3)
    band_tm_inner: tuple = (59.3, 63.7, 58.0, 64.8)
    # NEB meet dit (figuur 6 en 7): loop-primers met een Tm van 64-66 C zijn
    # sneller dan 60-66 - 8,8 tegen 13,8 minuten op een van hun genen - en
    # gevoeliger. Dat is dezelfde Tm als F1c/B1c, terwijl de gepubliceerde
    # praktijk ze eronder zet. Hier wint de meting van de praktijk. Vertaald
    # naar onze schaal: dezelfde sequentiestabiliteit als de inner-band, min
    # 1,78 C omdat LF/LB op 0,4 uM zitten en F1c/B1c op 1,6 uM.
    band_tm_loop: tuple = (57.5, 61.9, 56.2, 63.0)
    w_tm: float = 0.5
    band_len_outer: tuple = (18.0, 20.0, 17.0, 23.0)
    band_len_mid: tuple = (19.0, 21.0, 17.1, 24.0)
    band_len_inner: tuple = (20.2, 23.0, 19.0, 25.0)
    band_len_loop: tuple = (18.8, 24.0, 17.0, 25.0)
    w_len: float = 0.25
    # De Tm-ladder binnen een set. De absolute banden hierboven zeggen hier
    # niets over: binnen een band is elke plek even goed, dus een set met F1c
    # op 57,0 en F2 op 57,3 scoort even goed als een met F1c 60 en F2 54. In
    # de praktijk doet niemand dat. Over 41 gepubliceerde sets ligt F1c
    # mediaan 3,7 C boven F2 en B1c 4,4 C boven B2; maar 7% respectievelijk 2%
    # zit op nul of lager. Reden: de F1c:F1-duplex is de steel van de
    # dumbbell en moet bij 65 C dicht blijven, terwijl F2 alleen een gewone
    # primer is. Omhoog is er geen grens - groter is niet aantoonbaar
    # slechter, en hoe hoog F1c mag worden begrenst band_tm_inner al.
    band_tm_gap_f: tuple = (1.8, 99.0, -0.5, 99.0)
    band_tm_gap_b: tuple = (1.8, 99.0, 0.3, 99.0)
    # F1c/B1c boven F3/B3 is de sterkste relatie in de hele dataset: over 41
    # sets ligt F3 nooit boven F1c (0/41) en B3 vrijwel nooit boven B1c
    # (1/41). De absolute vensters overlappen 6 C, dus ze dwingen dit niet af.
    band_tm_gap_of: tuple = (6.2, 99.0, 3.4, 99.0)
    band_tm_gap_ob: tuple = (5.8, 99.0, 4.2, 99.0)
    # LF/LB horen boven hun middelste primer te liggen: 77% respectievelijk
    # 93% van de gepubliceerde sets doet dat. Ten opzichte van F1c/B1c is er
    # geen regel (33% ligt erboven), dus die kant blijft open.
    # De absolute loop-band hierboven legt NEB's eis al vast; dit is alleen nog
    # een rem op het geval dat een loop-primer onder zijn eigen middelste
    # primer zakt.
    band_tm_gap_lf: tuple = (0.0, 99.0, -3.0, 99.0)
    band_tm_gap_lb: tuple = (0.0, 99.0, -3.0, 99.0)
    w_tm_gap: float = 0.5
    # Symmetrie binnen een paar. NEB: "the Tm of core LAMP primer pairs such
    # as F2/B2, F1c/B1c, and F3/B3 should be closely related". De absolute
    # banden zeggen daar niets over - F1c op 59,4 en B1c op 63,2 vallen
    # allebei binnen de inner-band - maar in 41 gepubliceerde sets liggen
    # F1c en B1c mediaan 1,2 C uit elkaar en maar 1 van de 41 zit op 3,8 of
    # meer. Dit is een verschil tussen twee halve sets en wordt daarom pas
    # bij het combineren gerekend, niet in de halve set zelf.
    band_tm_sym_inner: tuple = (0.0, 1.8, 0.0, 3.1)
    band_tm_sym_mid: tuple = (0.0, 2.7, 0.0, 4.0)
    band_tm_sym_outer: tuple = (0.0, 1.2, 0.0, 2.4)
    band_tm_sym_loop: tuple = (0.0, 1.7, 0.0, 3.7)
    w_tm_sym: float = 0.5
    band_gc: tuple = (42.1, 57.1, 33.3, 64.7)
    w_gc: float = 0.25
    # Eindstabiliteit is een graduele eigenschap, geen drempel. NEB: "the more
    # negative the dG is, the more often primers anneal to the template".
    # De harde drempel hierboven laat bij 65 C vrijwel alles door, dus zonder
    # deze band stuurde niets de zoeker naar stabiele einden - en dat zag je
    # terug: onze B3-einden kwamen uit op mediaan -2,9 tegen -3,6 gepubliceerd.
    # Band loopt van p75 omlaag open (stabieler mag altijd), rand op p95.
    band_dg3: tuple = (-99.0, -3.4, -99.0, -3.0)
    band_dg5: tuple = (-99.0, -3.7, -99.0, -2.7)
    w_dg_end: float = 0.5
    # F2->F1c op de literatuurmaat: van het 5'-eind van F2 tot het 5'-eind van
    # de F1c-REGIO op het template. Dat is de 40-60 nt van Eiken. De interne
    # maat (f2_to_f1 hierboven) loopt tot het verre eind van F1c en blijft het
    # zoekvenster; deze band is waar de score op stuurt.
    band_f2f1_f: tuple = (41.0, 54.0, 40.0, 60.0)
    band_f2f1_b: tuple = (50.0, 60.0, 41.0, 61.0)
    w_f2f1: float = 1.0
    # Hier stuurt de praktijk, niet de tekst van NEB. Zij geven 0-60 als
    # standaardinstelling van hun tool en noemen in de tekst 40-60 "optimum",
    # maar zonder figuur erbij - anders dan bij F2-B2, waar ze het meten. De
    # 41 gepubliceerde sets zijn wel een meting: mediaan 3 nt, p75 12, p95 19.
    # Een bewering zonder data verliest het van een verdeling met data.
    #
    # Dit heeft eerder even op (0, 60) gestaan, met als redenering "we weten
    # niet wie gelijk heeft, dus sturen we niet". Dat was fout: zonder rem
    # liepen de gaten op tot mediaan 52 nt en trok dat F3-B3 naar 274 nt, ver
    # buiten de gepubliceerde p95 van 235. validation/audit.py ving dat.
    band_gap_f: tuple = (0.0, 12.0, 0.0, 19.0)
    band_gap_b: tuple = (2.0, 12.0, 0.0, 20.0)
    w_gap: float = 0.5
    band_loop_room: tuple = (23.0, 37.8, 20.0, 42.0)
    w_loop_room: float = 0.5
    # Hier wint NEB van onze p25-p75. Hun technical note (2025) meet dit: over
    # 14 primersets op 3 genen loopt de tijd tot detectie op zodra F2-B2 boven
    # de 160 bp komt, met een verschil tot 8 minuten, en de gevoeligheid zakt
    # mee. Dat is directe meting tegen onze 145-164 uit de praktijk; de
    # praktijk zegt wat mensen doen, NEB wat sneller is.
    band_amplicon: tuple = (120.0, 160.0, 110.0, 176.0)
    w_amplicon: float = 1.0
    band_f3b3: tuple = (194.0, 216.0, 187.0, 235.0)
    # Zwaarder dan de andere afstanden, want sinds het gat F3->F2 binnen
    # 0-60 niet meer gestuurd wordt is dit het enige dat die gaten begrenst.
    # Met 0,5 liep F3-B3 bij core-plaatsing op tot mediaan 275 nt, ver buiten
    # de gepubliceerde p95 van 235.
    w_f3b3: float = 1.5
    # De core kan niet onder nul en nul is er de beste waarde, dus geen
    # ondergrens-straf. Boven p75 (12 nt) loopt hij op; op p95 (28) kost hij
    # een punt. Bij crRNA-in-de-core dwingt de vloer je naar 26-32 nt, en dat
    # hoort dus ook ongeveer een punt te kosten: het is een echte afwijking
    # van de praktijk, geen gratis keuze.
    band_core: tuple = (0.0, 12.0, 0.0, 28.0)
    w_core: float = 1.0
    # Dimeren en haarspelden: minder negatief is altijd beter, dus de band
    # loopt van de mediaan van de praktijk tot 0 en de rand ligt op p5.
    # Alles hieronder bij dg_temp (65 C), niet bij 37. Zie nn_dg in thermo.py.
    band_dimer: tuple = (-4.5, 0.0, -7.4, 0.0)
    w_dimer: float = 0.75
    # Last per paar: het gemiddelde over alle paren onder dimer_load_drempel.
    dimer_load_drempel: float = -2.0
    band_dimer_load: tuple = (-2.4, 0.0, -3.0, 0.0)
    w_dimer_load: float = 0.75
    # De sterkste haarspeld telt mee, maar licht: waar hij zit is belangrijker
    # dan hoe sterk hij is.
    band_hairpin: tuple = (-3.1, 0.0, -5.0, 0.0)
    w_hairpin: float = 0.25
    # NEB (figuur 8): een haarspeld midden in een primer is meestal
    # onschuldig, maar een die het 3'-eind vastzet kan door de polymerase
    # verlengd worden en zichzelf vermenigvuldigen. Vandaar het zwaardere
    # gewicht hier dan op de sterkste haarspeld in het algemeen.
    band_hairpin_3p: tuple = (-2.3, 0.0, -3.0, 0.0)
    w_hairpin_3p: float = 0.75
    # NEB (figuur 10): wat een set met een oplopende basislijn onderscheidt is
    # niet de sterkste structuur maar het AANTAL structuren onder -3 en -4
    # kcal/mol bij 65 C. Daarom tellen we ze ook.
    structuur_drempel: float = -3.0
    band_hairpin_count: tuple = (0.0, 2.0, 0.0, 4.0)
    w_hairpin_count: float = 0.5
    band_dimer_count: tuple = (0.0, 16.0, 0.0, 22.0)
    w_dimer_count: float = 0.5

    def tm_of(self, seq: str, rol: str = "mid") -> float:
        """Tm bij de werkconcentratie van die rol (zie CONC_FACTOR)."""
        return tm(seq, conc_for(self, rol), self.na_mM, self.mg_mM,
                  self.dntp_mM)


# --------------------------------------------------------------------------
# oligo-kandidaten
# --------------------------------------------------------------------------

@dataclass
class Oligo:
    name: str
    start: int           # plus-streng coordinaat
    end: int
    strand: str          # '+' = primer is gelijk aan plus-streng, '-' = revcomp
    seq: str             # de primer zelf, 5'->3'
    tm: float
    gc: float
    dg3: float
    penalty: float = 0.0
    relaxed: bool = False   # buiten het ideale Tm/GC-venster gevonden

    @property
    def length(self) -> int:
        return self.end - self.start

    def to_dict(self) -> dict:
        d = asdict(self)
        d["length"] = self.length
        return d


ROL_VAN = {"F3": "outer", "B3": "outer", "F2": "mid", "B2": "mid",
           "F1": "inner", "B1": "inner", "LF": "loop", "LB": "loop"}

# De Tm-vensters zoals ze in LampSettings staan, dus voor eventuele zout- of
# temperatuurcorrectie. Verschilt het meegegeven venster hiervan, dan is dat
# een verschuiving en schuift de geijkte band evenveel mee.
_IJK_VENSTER = {"outer": (50.0, 60.0), "mid": (52.0, 64.0),
                "inner": (56.0, 67.0), "loop": (54.0, 63.0)}


def _candidates(seq: str, name: str, strand: str, lengths: tuple[int, int],
                tm_window: tuple[float, float], st: LampSettings,
                lo: int = 0, hi: int | None = None) -> list[Oligo]:
    hi = len(seq) if hi is None else hi
    tm_lo, tm_hi = tm_window
    # De banden zijn gemeten bij de ijkcondities en bij 65 C. Schuift het
    # venster (ander zout, andere reactietemperatuur), dan schuift de band
    # evenveel mee; het midden van het ongeschoven venster is de maatstaf.
    rol = ROL_VAN[name]
    tm_mid_cal = (_IJK_VENSTER[rol][0] + _IJK_VENSTER[rol][1]) / 2
    gc_lo, gc_hi = st.gc
    out: list[Oligo] = []
    for length in range(lengths[0], lengths[1] + 1):
        for start in range(lo, hi - length + 1):
            region = seq[start:start + length]
            if "N" in region:
                continue
            primer = region if strand == "+" else revcomp(region)
            gc = gc_percent(primer)
            if not (gc_lo <= gc <= gc_hi):
                continue
            if max_homopolymer(primer) > st.max_homopolymer:
                continue
            t = st.tm_of(primer, rol)
            if not (tm_lo <= t <= tm_hi):
                continue
            dg3 = dg_end(primer, st.dg_end_len, three_prime=True,
                         temp_c=st.dg_temp)
            # De 3'-eis geldt alleen waar het 3'-eind ook echt verlengd wordt:
            # F3/B3, F2/B2 en LF/LB. Bij F1c/B1c ligt dat eind in FIP/BIP
            # midden in het molecuul en gebeurt er nooit iets mee; daar telt
            # juist het 5'-eind, dat de lus vormt. Zo doet Primer Explorer het
            # ook. De eis wel op F1c leggen was de grootste bron van botsingen
            # met de gepubliceerde praktijk: 6 van de 41 sets tegen 1 set op de
            # 3'-einden die wel verlengd worden.
            dg5 = dg_end(primer, st.dg_end_len, three_prime=False,
                         temp_c=st.dg_temp)
            if name in ("F1", "B1"):
                if dg5 > dg_end_threshold(st.dg_end5_max, st.dg_end_len,
                                          st.dg_temp):
                    continue
            elif dg3 > dg_end_threshold(st.dg_end_max, st.dg_end_len,
                                        st.dg_temp):
                continue
            b_tm = getattr(st, "band_tm_" + rol)
            b_len = getattr(st, "band_len_" + rol)
            # Het optimum schuift mee met de reactietemperatuur (tm_opt_shift)
            # en met de zoutconditie, net als het venster zelf.
            verschuif = (tm_lo + tm_hi) / 2 + st.tm_opt_shift - tm_mid_cal
            pen = band_pen(t, b_tm[0] + verschuif, b_tm[1] + verschuif,
                           b_tm[2] + verschuif, b_tm[3] + verschuif, st.w_tm)
            pen += band_pen(length, *b_len, st.w_len)
            pen += band_pen(gc, *st.band_gc, st.w_gc)
            # eindstabiliteit als graduele term naast de harde drempel
            if name in ("F1", "B1"):
                pen += band_pen(dg5, *st.band_dg5, st.w_dg_end)
            else:
                pen += band_pen(dg3, *st.band_dg3, st.w_dg_end)
            if name not in ("F1", "B1"):
                # alleen waar het 3'-eind ook echt verlengd wordt
                over = gc_run_3p(primer) - st.gc_run_3p_max
                if over > 0:
                    pen += over * st.gc_run_3p_penalty
            sc = max_self_complement(primer, 5)
            if sc:
                pen += (sc - 4) * 0.8
            out.append(Oligo(name, start, start + length, strand, primer,
                             round(t, 2), round(gc, 1), round(dg3, 2),
                             round(pen, 3)))
    return out


# --------------------------------------------------------------------------
# halve sets (F-kant en B-kant)
# --------------------------------------------------------------------------

@dataclass
class HalfSet:
    outer: Oligo   # F3 of B3
    mid: Oligo     # F2 of B2
    inner: Oligo   # F1 of B1
    penalty: float


def _best_per_anchor(cands: list[Oligo], key, keep: int) -> dict[int, list[Oligo]]:
    """Groepeer kandidaten per ankerpositie en houd de beste `keep` over."""
    byk: dict[int, list[Oligo]] = {}
    for o in cands:
        byk.setdefault(key(o), []).append(o)
    for lst in byk.values():
        lst.sort(key=lambda o: o.penalty)
        del lst[keep:]
    return byk


def _outer_lookup(byk: dict[int, list[Oligo]], anchors: range,
                  gap: tuple[int, int], forward: bool,
                  band: tuple = (0.0, 12.0, 0.0, 19.0),
                  gewicht: float = 0.5) -> dict[int, Oligo]:
    """Beste buitenste primer (F3/B3) per positie van de middenprimer.

    Per F2-positie overleeft hier precies een F3 - op de demo mediaan een uit
    249 kandidaten. Dat kan omdat F3/B3 maar van twee dingen afhangen: hun
    eigen kwaliteit en het gat naar F2/B2. De andere twee termen waar F3 in
    voorkomt (de F3-B3 lengte en de dimeren) zijn set-criteria die hier nog
    niet bekend zijn; dat is de prijs van deze voorselectie.

    Het gat wordt met dezelfde band gewogen als in de setscore. Hier stond
    eerder een losse regel (0,02 per nt boven 20) die daar niet mee strookte:
    op de demo koos die bij 67% van de ankers een andere F3, mediaan 0,50
    strafpunt slechter gemeten op de band zelf.
    """
    g_lo, g_hi = gap
    out: dict[int, Oligo] = {}
    for anchor in anchors:
        best: Oligo | None = None
        rng = (range(anchor - g_hi, anchor - g_lo + 1) if forward
               else range(anchor + g_lo, anchor + g_hi + 1))
        for pos in rng:
            for o in byk.get(pos, ()):
                gap_len = (anchor - pos) if forward else (pos - anchor)
                pen = o.penalty + band_pen(gap_len, *band, gewicht)
                if best is None or pen < best.penalty:
                    best = Oligo(o.name, o.start, o.end, o.strand, o.seq,
                                 o.tm, o.gc, o.dg3, round(pen, 3))
        if best is not None:
            out[anchor] = best
    return out


def _cap_halves(out: dict[int, list[HalfSet]], limit: int) -> dict[int, list[HalfSet]]:
    """Houd de globaal beste `limit` halve sets over.

    Bij lage reactietemperaturen slagen veel meer primers voor het Tm-venster,
    waardoor het aantal combinaties in de join ontploft. Deze bovengrens houdt
    de rekentijd vlak; de weggegooide helften zijn de slechtst scorende.
    """
    total = sum(len(v) for v in out.values())
    if total <= limit:
        return out
    flat = [(h.penalty, k, i)
            for k, lst in out.items() for i, h in enumerate(lst)]
    flat.sort()
    keep = {(k, i) for _, k, i in flat[:limit]}
    new: dict[int, list[HalfSet]] = {}
    for k, lst in out.items():          # oorspronkelijke volgorde bewaren
        sub = [h for i, h in enumerate(lst) if (k, i) in keep]
        if sub:
            new[k] = sub
    return new


def _build_f_half(seq: str, st: LampSettings) -> dict[int, list[HalfSet]]:
    keep = st.per_pos
    f1_by_end = _best_per_anchor(
        _candidates(seq, "F1", "-", st.len_f1, st.tm_inner, st),
        lambda o: o.end, keep)
    f2_by_start = _best_per_anchor(
        _candidates(seq, "F2", "+", st.len_f2, st.tm_mid, st),
        lambda o: o.start, keep)
    f3_by_end = _best_per_anchor(
        _candidates(seq, "F3", "+", st.len_f3, st.tm_outer, st),
        lambda o: o.end, keep)
    f3_best = _outer_lookup(f3_by_end, range(0, len(seq) + 1),
                            st.gap_f3_f2, forward=True,
                            band=st.band_gap_f, gewicht=st.w_gap)

    d_lo, d_hi = st.f2_to_f1
    out: dict[int, list[HalfSet]] = {}
    for e1, f1_list in f1_by_end.items():
        for s2 in range(e1 - d_hi, e1 - d_lo + 1):
            f3 = f3_best.get(s2)
            if f3 is None:
                continue
            for f2 in f2_by_start.get(s2, ()):
                for f1 in f1_list:
                    if f2.end > f1.start:
                        continue
                    loop_room = f1.start - f2.end
                    pen = (f1.penalty + f2.penalty + f3.penalty
                           + band_pen(loop_room, *st.band_loop_room,
                                      st.w_loop_room)
                           # literatuurmaat: 5'-eind F2 tot 5'-eind F1c-regio
                           + band_pen(f1.start - f2.start, *st.band_f2f1_f,
                                      st.w_f2f1)
                           + band_pen(f1.tm - f2.tm, *st.band_tm_gap_f,
                                      st.w_tm_gap)
                           + band_pen(f1.tm - f3.tm, *st.band_tm_gap_of,
                                      st.w_tm_gap))
                    # het gat F3->F2 zit al in f3.penalty, zie _outer_lookup
                    out.setdefault(s2, []).append(
                        HalfSet(f3, f2, f1, round(pen, 3)))
    for lst in out.values():
        lst.sort(key=lambda h: h.penalty)
        del lst[st.per_anchor:]
    return _cap_halves(out, st.max_half_sets)


def _build_b_half(seq: str, st: LampSettings) -> dict[int, list[HalfSet]]:
    keep = st.per_pos
    b1_by_start = _best_per_anchor(
        _candidates(seq, "B1", "+", st.len_f1, st.tm_inner, st),
        lambda o: o.start, keep)
    b2_by_end = _best_per_anchor(
        _candidates(seq, "B2", "-", st.len_f2, st.tm_mid, st),
        lambda o: o.end, keep)
    b3_by_start = _best_per_anchor(
        _candidates(seq, "B3", "-", st.len_f3, st.tm_outer, st),
        lambda o: o.start, keep)
    b3_best = _outer_lookup(b3_by_start, range(0, len(seq) + 1),
                            st.gap_f3_f2, forward=False,
                            band=st.band_gap_b, gewicht=st.w_gap)

    d_lo, d_hi = st.f2_to_f1
    out: dict[int, list[HalfSet]] = {}
    for s1, b1_list in b1_by_start.items():
        for e2 in range(s1 + d_lo, s1 + d_hi + 1):
            b3 = b3_best.get(e2)
            if b3 is None:
                continue
            for b2 in b2_by_end.get(e2, ()):
                for b1 in b1_list:
                    if b2.start < b1.end:
                        continue
                    loop_room = b2.start - b1.end
                    pen = (b1.penalty + b2.penalty + b3.penalty
                           + band_pen(loop_room, *st.band_loop_room,
                                      st.w_loop_room)
                           + band_pen(b2.end - b1.end, *st.band_f2f1_b,
                                      st.w_f2f1)
                           + band_pen(b1.tm - b2.tm, *st.band_tm_gap_b,
                                      st.w_tm_gap)
                           + band_pen(b1.tm - b3.tm, *st.band_tm_gap_ob,
                                      st.w_tm_gap))
                    # het gat B2->B3 zit al in b3.penalty, zie _outer_lookup
                    out.setdefault(e2, []).append(
                        HalfSet(b3, b2, b1, round(pen, 3)))
    for lst in out.values():
        lst.sort(key=lambda h: h.penalty)
        del lst[st.per_anchor:]
    return _cap_halves(out, st.max_half_sets)


# --------------------------------------------------------------------------
# loop-primers
# --------------------------------------------------------------------------

def _best_loop(seq: str, lo: int, hi: int, name: str, strand: str,
               st: LampSettings, cache: dict | None = None) -> Oligo | None:
    """Beste loop-primer binnen [lo, hi).

    De loop-regio heeft een vaste lengte, dus hier valt weinig te kiezen:
    lukt het ideale Tm-venster niet, dan wordt een ruimer venster gebruikt en
    het resultaat gemarkeerd met relaxed=True.
    """
    if cache is not None:
        key = (lo, hi, name, strand)
        if key not in cache:
            cache[key] = _best_loop(seq, lo, hi, name, strand, st, None)
        return cache[key]

    if hi - lo < st.len_loop[0]:
        return None
    cands = _candidates(seq, name, strand, st.len_loop, st.tm_loop, st, lo, hi)
    if cands:
        cands.sort(key=lambda o: o.penalty)
        return cands[0]

    relaxed = LampSettings(**{**st.__dict__, "gc": (25.0, 75.0),
                          "dg_end_max": -2.0, "max_homopolymer": 5})
    cands = _candidates(seq, name, strand, st.len_loop,
                        st.tm_loop_relaxed, relaxed, lo, hi)
    if not cands:
        return None
    cands.sort(key=lambda o: o.penalty)
    best = cands[0]
    best.relaxed = True
    best.penalty = round(best.penalty + 1.0, 3)
    return best


# --------------------------------------------------------------------------
# complete set
# --------------------------------------------------------------------------

@dataclass
class LampSet:
    f3: Oligo
    f2: Oligo
    f1: Oligo
    b1: Oligo
    b2: Oligo
    b3: Oligo
    lf: Oligo | None
    lb: Oligo | None
    penalty: float
    crispr: list = field(default_factory=list)
    crispr_best: object | None = None
    duplex: dict = field(default_factory=dict)
    score_terms: dict = field(default_factory=dict)

    # ---- afgeleide primers -------------------------------------------
    @property
    def fip(self) -> str:
        return self.f1.seq + self.f2.seq      # F1c + F2

    @property
    def bip(self) -> str:
        return self.b1.seq + self.b2.seq      # B1c + B2

    @property
    def amplicon(self) -> tuple[int, int]:
        return (self.f3.start, self.b3.end)

    @property
    def core(self) -> tuple[int, int]:
        return (self.f1.end, self.b1.start)

    @property
    def loop_f_region(self) -> tuple[int, int]:
        return (self.f2.end, self.f1.start)

    @property
    def loop_b_region(self) -> tuple[int, int]:
        return (self.b1.end, self.b2.start)

    def oligos(self) -> list[Oligo]:
        out = [self.f3, self.f2, self.f1, self.b1, self.b2, self.b3]
        if self.lf:
            out.append(self.lf)
        if self.lb:
            out.append(self.lb)
        return out


def design(seq: str, st: LampSettings | None = None) -> list[LampSet]:
    st = _with_salt_windows(st or LampSettings())
    seq = seq.upper()
    loop_cache: dict = {}
    f_half = _build_f_half(seq, st)
    b_half = _build_b_half(seq, st)
    if not f_half or not b_half:
        return []

    a_lo, a_hi = st.amplicon
    c_lo, c_hi = st.core
    sets: list[LampSet] = []

    for e2b, b_list in b_half.items():
        for s2f in range(e2b - a_hi, e2b - a_lo + 1):
            f_list = f_half.get(s2f)
            if not f_list:
                continue
            for b in b_list:
                for f in f_list:
                    core_len = b.inner.start - f.inner.end
                    if not (c_lo <= core_len <= c_hi):
                        continue
                    if b.outer.end - f.outer.start > st.max_f3_b3:
                        continue
                    if st.loop_room_any:
                        # minstens een van beide loops moet groot genoeg zijn
                        room_f = f.inner.start - f.mid.end
                        room_b = b.mid.start - b.inner.end
                        if max(room_f, room_b) < st.loop_room_any:
                            continue
                    lf = _best_loop(seq, f.mid.end, f.inner.start, "LF", "-",
                                    st, loop_cache)
                    lb = _best_loop(seq, b.inner.end, b.mid.start, "LB", "+",
                                    st, loop_cache)
                    # De loop-primers tellen mee met hun eigen kwaliteit
                    # (Tm, lengte, GC, plus 1,0 als hun Tm uit het noodvenster
                    # komt) en met hun plek in de ladder. Dat ontbrak: een LB
                    # van 53,7 C onder een B2 van 55,3 kostte niets, terwijl
                    # maar 7% van de gepubliceerde sets dat doet.
                    lus_pen = 0.0
                    if lf is not None:
                        lus_pen += lf.penalty + band_pen(
                            lf.tm - f.mid.tm, *st.band_tm_gap_lf, st.w_tm_gap)
                    if lb is not None:
                        lus_pen += lb.penalty + band_pen(
                            lb.tm - b.mid.tm, *st.band_tm_gap_lb, st.w_tm_gap)
                    # Symmetrie tussen de twee helften: hier pas bekend.
                    sym = (band_pen(abs(f.inner.tm - b.inner.tm),
                                    *st.band_tm_sym_inner, st.w_tm_sym)
                           + band_pen(abs(f.mid.tm - b.mid.tm),
                                      *st.band_tm_sym_mid, st.w_tm_sym)
                           + band_pen(abs(f.outer.tm - b.outer.tm),
                                      *st.band_tm_sym_outer, st.w_tm_sym))
                    if lf is not None and lb is not None:
                        sym += band_pen(abs(lf.tm - lb.tm),
                                        *st.band_tm_sym_loop, st.w_tm_sym)
                    pen = (f.penalty + b.penalty + lus_pen + sym
                           + band_pen(b.mid.end - f.mid.start,
                                      *st.band_amplicon, st.w_amplicon)
                           + band_pen(b.outer.end - f.outer.start,
                                      *st.band_f3b3, st.w_f3b3)
                           + band_pen(core_len, *st.band_core, st.w_core))
                    n_loops = (lf is not None) + (lb is not None)
                    if n_loops < st.want_loops:
                        pen += st.loop_penalty * (st.want_loops - n_loops)
                    sets.append(LampSet(f.outer, f.mid, f.inner,
                                        b.inner, b.mid, b.outer,
                                        lf, lb, round(pen, 3)))

    # Hier alleen bijna-identieke sets weggooien, via een raster zodat het
    # lineair blijft. Streng uitdunnen gebeurt pas na de crRNA-stap: een set
    # die hier zou wegvallen kan daar alsnog de beste blijken, bijvoorbeeld
    # omdat juist daar een PAM in de core ligt.
    sets.sort(key=lambda s: s.penalty)
    return _dedupe_grid(sets, st.dedupe_grid, st.max_sets)


def _anchors(s: LampSet) -> tuple[int, ...]:
    return (s.f3.start, s.f2.start, s.f1.end, s.b1.start, s.b2.end, s.b3.end)


def _dedupe_grid(sets: list[LampSet], bucket: int,
                 limit: int) -> list[LampSet]:
    """Houd per rastervak de best scorende set over; lineair in het aantal."""
    seen: set[tuple[int, ...]] = set()
    out: list[LampSet] = []
    for s in sets:
        key = tuple(a // bucket for a in _anchors(s))
        if key in seen:
            continue
        seen.add(key)
        out.append(s)
        if len(out) >= limit:
            break
    return out


_VENSTER_VAN = {"outer": "tm_outer", "mid": "tm_mid",
                "inner": "tm_inner", "loop": "tm_loop"}


def _oligo_terms(o: Oligo, rol: str, st: LampSettings) -> dict:
    """De drie banden die de straf van een losse primer opmaken."""
    # Een loop-primer uit het noodvenster is met dat ruimere venster gescoord,
    # dus dan is dat ook de maatstaf voor de verschuiving van de band.
    if rol == "loop" and getattr(o, "relaxed", False):
        venster = st.tm_loop_relaxed
    else:
        venster = getattr(st, _VENSTER_VAN[rol])
    mid_ijk = (_IJK_VENSTER[rol][0] + _IJK_VENSTER[rol][1]) / 2
    verschuif = (venster[0] + venster[1]) / 2 + st.tm_opt_shift - mid_ijk
    b_tm = getattr(st, "band_tm_" + rol)
    uit = {
        "Tm": band_pen(o.tm, b_tm[0] + verschuif, b_tm[1] + verschuif,
                       b_tm[2] + verschuif, b_tm[3] + verschuif, st.w_tm),
        "lengte": band_pen(o.end - o.start, *getattr(st, "band_len_" + rol),
                           st.w_len),
        "GC": band_pen(o.gc, *st.band_gc, st.w_gc),
    }
    # Het eind dat verlengd wordt: 3' bij alles behalve F1c/B1c, 5' daar.
    if rol == "inner":
        uit["eindstabiliteit"] = band_pen(
            dg_end(o.seq, st.dg_end_len, False, st.dg_temp), *st.band_dg5,
            st.w_dg_end)
    else:
        uit["eindstabiliteit"] = band_pen(o.dg3, *st.band_dg3, st.w_dg_end)
    if rol != "inner":
        over = gc_run_3p(o.seq) - st.gc_run_3p_max
        if over > 0:
            uit["G/C-reeks aan het 3'-eind"] = over * st.gc_run_3p_penalty
    sc = max_self_complement(o.seq, 5)
    if sc:
        uit["zelfcomplement"] = (sc - 4) * 0.8
    return uit


def score_terms(s: "LampSet", st: LampSettings) -> dict[str, float]:
    """Waar de LAMP-score van een set vandaan komt, term voor term.

    Dit rekent de score opnieuw uit in plaats van hem te onthouden, zodat de
    uitsplitsing niet uit de pas kan lopen met de zoeker. De som is gelijk aan
    `s.penalty` op afrondruis na: de zoeker rondt per tussenstap af op drie
    decimalen, hier gebeurt dat een keer aan het eind, wat tot ongeveer 0,005
    kan schelen. Een test bewaakt die grens.

    """
    st = _with_salt_windows(st)
    uit: dict[str, float] = {}

    def tel(waar: str, hoeveel: float) -> None:
        if hoeveel:
            uit[waar] = round(uit.get(waar, 0.0) + hoeveel, 6)

    rollen = [(s.f3, "outer"), (s.b3, "outer"), (s.f2, "mid"), (s.b2, "mid"),
               (s.f1, "inner"), (s.b1, "inner")]
    if s.lf is not None:
        rollen.append((s.lf, "loop"))
    if s.lb is not None:
        rollen.append((s.lb, "loop"))
    for o, rol in rollen:
        for naam, waarde in _oligo_terms(o, rol, st).items():
            tel(naam + " van de primers", waarde)
        if getattr(o, "relaxed", False):
            tel("loop-primer uit het noodvenster", 1.0)

    tel("gat F3->F2 en B2->B3",
        band_pen(s.f2.start - s.f3.end, *st.band_gap_f, st.w_gap)
        + band_pen(s.b3.start - s.b2.end, *st.band_gap_b, st.w_gap))
    tel("Tm-verschil tussen voor- en achterkant",
        band_pen(abs(s.f1.tm - s.b1.tm), *st.band_tm_sym_inner, st.w_tm_sym)
        + band_pen(abs(s.f2.tm - s.b2.tm), *st.band_tm_sym_mid, st.w_tm_sym)
        + band_pen(abs(s.f3.tm - s.b3.tm), *st.band_tm_sym_outer, st.w_tm_sym)
        + (band_pen(abs(s.lf.tm - s.lb.tm), *st.band_tm_sym_loop, st.w_tm_sym)
           if s.lf is not None and s.lb is not None else 0.0))
    tel("Tm-ladder binnen de set",
        band_pen(s.f1.tm - s.f2.tm, *st.band_tm_gap_f, st.w_tm_gap)
        + band_pen(s.b1.tm - s.b2.tm, *st.band_tm_gap_b, st.w_tm_gap)
        + band_pen(s.f1.tm - s.f3.tm, *st.band_tm_gap_of, st.w_tm_gap)
        + band_pen(s.b1.tm - s.b3.tm, *st.band_tm_gap_ob, st.w_tm_gap)
        + (band_pen(s.lf.tm - s.f2.tm, *st.band_tm_gap_lf, st.w_tm_gap)
           if s.lf is not None else 0.0)
        + (band_pen(s.lb.tm - s.b2.tm, *st.band_tm_gap_lb, st.w_tm_gap)
           if s.lb is not None else 0.0))
    tel("F2->F1c afstand",
        band_pen(s.f1.start - s.f2.start, *st.band_f2f1_f, st.w_f2f1)
        + band_pen(s.b2.end - s.b1.end, *st.band_f2f1_b, st.w_f2f1))
    tel("ruimte voor de loop-primers",
        band_pen(s.f1.start - s.f2.end, *st.band_loop_room, st.w_loop_room)
        + band_pen(s.b2.start - s.b1.end, *st.band_loop_room, st.w_loop_room))
    tel("amplicon F2-B2",
        band_pen(s.b2.end - s.f2.start, *st.band_amplicon, st.w_amplicon))
    tel("F3-B3 lengte",
        band_pen(s.b3.end - s.f3.start, *st.band_f3b3, st.w_f3b3))
    tel("core F1c-B1c",
        band_pen(s.core[1] - s.core[0], *st.band_core, st.w_core))

    n_loops = (s.lf is not None) + (s.lb is not None)
    if n_loops < st.want_loops:
        tel("ontbrekende loop-primer",
            st.loop_penalty * (st.want_loops - n_loops))

    d = getattr(s, "duplex", None) or {}
    if d:
        tel("dimeren", band_pen(d["dimer_dg"], *st.band_dimer, st.w_dimer)
            + band_pen(d.get("dimer_last", 0.0), *st.band_dimer_load,
                       st.w_dimer_load)
            + band_pen(d.get("n_dimers", 0), *st.band_dimer_count,
                       st.w_dimer_count))
        tel("haarspelden",
            band_pen(d["hairpin_dg"], *st.band_hairpin, st.w_hairpin)
            + band_pen(d.get("n_hairpins", 0), *st.band_hairpin_count,
                       st.w_hairpin_count))
        tel("haarspeld aan een 3'-eind",
            band_pen(d.get("hairpin_3p_dg", 0.0), *st.band_hairpin_3p,
                     st.w_hairpin_3p))
    return {k: round(v, 3) for k, v in uit.items() if round(v, 3)}


def diversify(sets: list[LampSet], limit: int,
              min_separation: int = 0,
              key=None) -> list[LampSet]:
    """Kies `limit` sets die elk een eigen keuze zijn.

    Twee regels, in deze volgorde:

    * `min_separation` - een set telt pas als eigen optie als hij minstens
      zoveel nt verschoven ligt. Staat op 0: de beste regio mag de lijst
      vullen, want als een regio de beste is wil je die zien en niet een
      slechtere elders. Hoger zetten geeft juist spreiding over het target.
    * `key` - wat een set tot een eigen keuze maakt. De pijplijn geeft hier
      het gekozen crRNA mee. Zonder die regel leverde de beste regio drie
      sets op die 3 of 4 nt uit elkaar lagen en allemaal hetzelfde crRNA
      aanboden: formeel drie sets, in de praktijk een.

    Blijven er zo te weinig over, dan wordt aangevuld met de best scorende
    rest: liever drie sets waarvan twee op elkaar lijken dan maar een.
    """
    kept: list[LampSet] = []
    rest: list[LampSet] = []
    gezien: set = set()
    for s in sets:
        if min_separation and any(abs(s.f2.start - k.f2.start) < min_separation
                                  for k in kept):
            continue
        if key is not None:
            k = key(s)
            if k in gezien:
                rest.append(s)
                continue
            gezien.add(k)
        kept.append(s)
        if len(kept) >= limit:
            return kept
    for s in rest:
        kept.append(s)
        if len(kept) >= limit:
            break
    kept.sort(key=lambda x: x.penalty)
    return kept


def crrna_key(s: LampSet):
    """Welk crRNA biedt deze set aan? Twee sets met hetzelfde zijn een keuze."""
    c = getattr(s, "crispr_best", None)
    if c is None:
        return ("geen", id(s))
    return (c.start, c.end, c.strand)


# ======================================================================
# crispr.py
# crRNA/protospacer-zoeker met IUPAC-PAM, voor Cas12a-achtige enzymen.
#
# Cas12a: 5'-PAM-protospacer-3'  (PAM links van de spacer)
# Cas9  : 5'-protospacer-PAM-3'  (PAM rechts van de spacer)
# ======================================================================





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
class CrisprSettings:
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
    def for_enzyme(cls, name: str) -> "CrisprSettings":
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


def _scan_strand(seq: str, strand: str, offset_map, st: CrisprSettings) -> list[Site]:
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


def find_sites(seq: str, st: CrisprSettings | None = None,
               lo: int = 0, hi: int | None = None) -> list[Site]:
    """Zoek PAM+protospacer op beide strengen, volledig binnen [lo, hi)."""
    st = st or CrisprSettings()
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


def pam_matches_prefer(s: Site, st: CrisprSettings) -> bool:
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


def _score(s: Site, st: CrisprSettings) -> float:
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

def annotate_for_lampset(seq: str, lamp_set, st: CrisprSettings | None = None,
                         allow_loops: bool = True,
                         allow_core: bool = True) -> list[Site]:
    """Zoek crRNA-plekken in een LAMP-amplicon, gesorteerd op bruikbaarheid.

    allow_core / allow_loops bepalen welke regio's meedoen. Een plek in een
    loop-regio botst alleen echt met de loop-primer als ze elkaar overlappen;
    ligt het crRNA ernaast, dan kunnen beide en blijft de primer staan.
    """
    st = st or CrisprSettings()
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


# ======================================================================
# pipeline.py
# Koppelt LAMP-design en crRNA-zoeken, en herordent sets op bruikbaarheid.
# ======================================================================






def effective_core_min(cr_st: CrisprSettings) -> int:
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
        cr_st: CrisprSettings | None = None, top: int = 5,
        require_crrna: bool = True, placement: str = "core",
        auto_relax: bool = True) -> list[LampSet]:
    sets, _ = run_with_notes(seq, lamp_st, cr_st, top, require_crrna,
                             placement, auto_relax)
    return sets


def run_with_notes(seq: str, lamp_st: LampSettings | None = None,
                   cr_st: CrisprSettings | None = None, top: int = 5,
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
    cr_st = cr_st or CrisprSettings()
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


def constrain(lamp_st: LampSettings, cr_st: CrisprSettings,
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


def _run_once(seq: str, lamp_st: LampSettings, cr_st: CrisprSettings, top: int,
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
        s.crispr = annotate_for_lampset(seq, s, cr_st, allow_loops,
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


# ======================================================================
# report.py
# Tekstuele en JSON-rapportage van een LAMP+crRNA-design.
# ======================================================================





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
        T = d.get("dg_temp", 37.0)
        L.append(f"  -- secundaire structuren (dG bij {T:.0f} C) --")
        L.append(f"  sterkste dimeer aan een 3'-eind: {d['dimer_dg']:6.2f} "
                 f"kcal/mol  ({d['dimer_paar']}){waarschuwing}")
        L.append(f"  dimeerlast per paar:             {d.get('dimer_last', 0):6.2f} "
                 f"kcal/mol  (over {d.get('dimer_paren', 0)} paren)")
        h = "  ! ongebruikelijk sterk" if d.get("hairpin_waarschuwing") else ""
        L.append(f"  sterkste haarspeld:              {d['hairpin_dg']:6.2f} "
                 f"kcal/mol  ({d['hairpin_oligo']}){h}")
        if d.get("hairpin_3p_dg"):
            L.append(f"  daarvan aan een 3'-eind:         "
                     f"{d['hairpin_3p_dg']:6.2f} kcal/mol  "
                     f"({d['hairpin_3p_oligo']})  <- kan verlengd worden")
        L.append(f"  structuren onder -3 kcal/mol:    "
                 f"{d.get('n_hairpins', 0)} haarspelden, "
                 f"{d.get('n_dimers', 0)} dimeeruitlijningen")
        L.append("  (41 gepubliceerde sets bij 65 C, mediaan: dimeer -4,5 / "
                 "haarspeld -3,1 / 3'-haarspeld -2,3 /")
        L.append("   1 haarspeld en 10 dimeeruitlijningen onder -3)")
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


# ======================================================================
# cli.py
# Command line interface: lampcrispr.
# ======================================================================






def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="lampcrispr",
        description="Ontwerpt LAMP-primersets en zoekt een crRNA-plek "
                    "(PAM) tussen de primers.")
    p.add_argument("input", nargs="?",
                   help="FASTA-bestand; weglaten = sequentie via --seq of stdin")
    p.add_argument("--seq", help="sequentie direct op de command line")
    p.add_argument("--top", type=int, default=3, help="aantal sets (default 3)")
    p.add_argument("--json", action="store_true", help="JSON-uitvoer")

    g = p.add_argument_group("CRISPR")
    g.add_argument("--enzyme", default="aapcas12b",
                   help="preset (standaard aapcas12b): "
                        + ", ".join(sorted(ENZYMES)))
    g.add_argument("--pam", default=None, help="PAM-motief in IUPAC (bv. NTTN)")
    g.add_argument("--pam-side", type=int, choices=(5, 3), default=None,
                   help="PAM 5' (Cas12a) of 3' (Cas9) van de protospacer")
    g.add_argument("--spacer-len", default=None, metavar="MIN,MAX",
                   help="lengte protospacer, bv. 20,23")
    g.add_argument("--scaffold", default=None,
                   help="crRNA repeat/handle (RNA) die voor de spacer wordt "
                        "gezet; 'none' om niets te tonen")
    g.add_argument("--placement", default="core",
                   choices=["core", "loop-replace"],
                   help="waar het crRNA komt: core (core wordt vergroot, "
                        "LF en LB blijven) of loop-replace (in een loop-regio "
                        "over de loop-primer heen, die vervalt; kortste "
                        "amplicon)")
    g.add_argument("--min-sites", type=int, default=1, metavar="N",
                   help="eis minstens N bruikbare crRNA-plekken per set, "
                        "zodat je een reserve hebt als er een nat niet werkt; "
                        "de core groeit daarvoor zo nodig (standaard 1)")
    g.add_argument("--allow-no-crrna", action="store_true",
                   help="ook sets tonen zonder crRNA-plek")

    g = p.add_argument_group("LAMP")
    g.add_argument("--reaction-temp", type=float, default=None, metavar="C",
                   help="reactietemperatuur van de LAMP in graden C "
                        "(standaard 65); de Tm-vensters schuiven even veel "
                        "mee, losse --tm-* gaan daar overheen")
    g.add_argument("--amplicon", default=None, metavar="MIN,MAX",
                   help="F2-B2 afstand (default 120,200)")
    g.add_argument("--core", default=None, metavar="MIN,MAX",
                   help="F1c-B1c afstand (default 0,100); zet bv. 35,100 om "
                        "ruimte voor een crRNA in de core te forceren")
    g.add_argument("--tm-inner", default=None, metavar="MIN,MAX",
                   help="Tm-venster F1c/B1c (default 63,67)")
    g.add_argument("--tm-mid", default=None, metavar="MIN,MAX",
                   help="Tm-venster F2/B2 (default 58,63)")
    g.add_argument("--tm-outer", default=None, metavar="MIN,MAX",
                   help="Tm-venster F3/B3 (default 58,63)")
    g.add_argument("--gc", default=None, metavar="MIN,MAX",
                   help="GC%% van de primers (default 40,65)")
    g.add_argument("--no-relax", action="store_true",
                   help="eisen niet automatisch verruimen als er niets "
                        "gevonden wordt")
    g.add_argument("--want-loops", type=int, choices=(0, 1, 2), default=None,
                   help="hoeveel loop-primers je wilt (default 2)")
    g.add_argument("--na", type=float, default=None, help="[Na+] in mM (50)")
    g.add_argument("--mg", type=float, default=None, help="[Mg2+] in mM (0)")
    g.add_argument("--dnac", type=float, default=None,
                   help="oligoconcentratie in nM (250)")
    return p


def _pair(txt: str, cast=float):
    a, b = txt.split(",")
    return (cast(a), cast(b))


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)

    if args.seq:
        seq, waarschuwingen = clean_sequence(args.seq)
        records = [("cli-seq", seq, waarschuwingen)]
    elif args.input:
        records = read_fasta(args.input)
    else:
        data = sys.stdin.read()
        if data.lstrip().startswith(">"):
            stukken: list[tuple[str, list[str]]] = []
            for line in data.splitlines():
                if line.startswith(">"):
                    deel = line[1:].split()
                    stukken.append((deel[0] if deel else "seq", []))
                elif line.strip():
                    if not stukken:
                        stukken.append(("seq", []))
                    stukken[-1][1].append(line.strip())
            records = []
            for naam, regels in stukken:
                seq, waarschuwingen = clean_sequence("".join(regels))
                records.append((naam, seq, waarschuwingen))
        else:
            seq, waarschuwingen = clean_sequence(data)
            records = [("stdin", seq, waarschuwingen)]

    if not records:
        print("geen sequentie gevonden", file=sys.stderr)
        return 2

    # CRISPR-instellingen
    cr_st = CrisprSettings.for_enzyme(args.enzyme) if args.enzyme else CrisprSettings()
    if args.pam:
        cr_st.pam = args.pam.upper()
    if args.pam_side:
        cr_st.pam_side = args.pam_side
    if args.spacer_len:
        cr_st.spacer_len = _pair(args.spacer_len, int)
    if args.scaffold:
        cr_st.scaffold = None if args.scaffold.lower() == "none" else \
            args.scaffold.upper().replace("T", "U")
    cr_st.min_sites = max(1, args.min_sites)

    # LAMP-instellingen
    lamp_st = LampSettings()
    if args.reaction_temp is not None:
        # Zie windows_for_temp: bij afkoelen zakt alleen de ondergrens mee en
        # blijft de voorkeur op primers van normale lengte staan.
        for fld, val in windows_for_temp(lamp_st, args.reaction_temp).items():
            setattr(lamp_st, fld, val)
    for opt, field in (("amplicon", "amplicon"), ("core", "core")):
        val = getattr(args, opt)
        if val:
            setattr(lamp_st, field, _pair(val, int))
    for opt, field in (("tm_inner", "tm_inner"), ("tm_mid", "tm_mid"),
                       ("tm_outer", "tm_outer"), ("gc", "gc")):
        val = getattr(args, opt)
        if val:
            setattr(lamp_st, field, _pair(val, float))
    if args.want_loops is not None:
        lamp_st.want_loops = args.want_loops
    if args.na is not None:
        lamp_st.na_mM = args.na
    if args.mg is not None:
        lamp_st.mg_mM = args.mg
    if args.dnac is not None:
        lamp_st.dnac_nM = args.dnac

    temp = args.reaction_temp if args.reaction_temp is not None else 65.0
    # Alle dG's worden bij de reactietemperatuur gerekend, niet bij 37 C.
    lamp_st.dg_temp = temp
    if args.enzyme:
        info = ENZYMES[args.enzyme.lower()]
        tmax = info["temp_max"]
        if tmax is None:
            print(f"let op: {info['label']} is niet thermostabiel; een "
                  f"one-pot reactie bij {temp:.0f} C werkt niet. Ontwerp "
                  f"blijft geldig voor een twee-staps protocol.",
                  file=sys.stderr)
        elif temp > tmax:
            print(f"let op: {info['label']} is actief tot ~{tmax:.0f} C, maar "
                  f"de reactie staat op {temp:.0f} C. Verlaag de temperatuur "
                  f"voor een one-pot reactie.", file=sys.stderr)

    if temp < 65.0:
        # Zie windows_for_temp: afkoelen verruimt het venster alleen naar
        # beneden en het optimum blijft op de 65 C-waarde, dus de gekozen set
        # verandert niet. Dat is bedoeld - primers met een Tm boven de
        # reactietemperatuur annealen daar prima, en gepubliceerde assays bij
        # 56-60 C gebruiken dezelfde primerlengte en Tm als die bij 63-65 C.
        print(f"let op: bij {temp:.0f} C komt hetzelfde ontwerp uit de zoeker "
              f"als bij 65 C. De set is geschikt voor {temp:.0f} C, maar bij "
              f"een lagere temperatuur bindt alles steviger - ook mismatches "
              f"en primerdimeren.", file=sys.stderr)

    exit_code = 0
    for name, seq, waarschuwingen in records:
        for w in waarschuwingen:
            print(f"{name}: {w}", file=sys.stderr)
        if len(seq) < 150:
            print(f"{name}: sequentie te kort ({len(seq)} nt) voor LAMP",
                  file=sys.stderr)
            exit_code = 1
            continue

        sets, notes = run_with_notes(
                   seq, lamp_st, cr_st, top=args.top,
                   require_crrna=not args.allow_no_crrna,
                   placement=args.placement,
                   auto_relax=not args.no_relax)
        if not sets:
            print(f"{name}: geen geldige set gevonden. Probeer ruimere "
                  f"vensters (--tm-*, --gc, --amplicon) of --allow-no-crrna.",
                  file=sys.stderr)
            exit_code = 1
            continue
        for n in notes:
            print(f"  ! {n}", file=sys.stderr)
        if args.json:
            print(to_json(sets, name))
        else:
            st2 = constrain(lamp_st, cr_st, args.placement)
            if args.placement == "core":
                core_note = f"  core >= {st2.core[0]} nt voor PAM+protospacer"
            else:
                core_note = "  standaard LAMP-ontwerp, crRNA over LF of LB"
            print(f"\n### {name}  ({len(seq)} nt)  "
                  f"PAM={cr_st.pam} ({cr_st.pam_side}') "
                  f"spacer={cr_st.spacer_len[0]}-{cr_st.spacer_len[1]} nt"
                  f"  reactie {temp:.0f} C  plaatsing {args.placement}"
                  f"{core_note}\n")
            for i, s in enumerate(sets, 1):
                print(set_to_text(s, i, name, cr_st.scaffold))
                print()
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
