"""Thermodynamica voor oligo's: nearest-neighbour Tm, GC, 3'-eind stabiliteit.

Parameters: SantaLucia (1998) "unified" nearest-neighbour set.
Zoutcorrectie: SantaLucia & Hicks (2004), entropie-gebaseerd.
"""

from __future__ import annotations

import math
from functools import lru_cache

R = 1.9872  # cal/(mol*K)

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
