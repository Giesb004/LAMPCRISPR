"""LAMP-primerdesign (F3, F2/F1c -> FIP, B1c/B2 -> BIP, B3, LF, LB).

Coordinaten zijn altijd half-open [start, end) op de plus-streng van het
ingevoerde target. Regio-ordening op de plus-streng:

    F3 ---- F2 --(LF)-- F1 ==core== B1 --(LB)-- B2 ---- B3

Primers:
    F3  = plus[F3]
    FIP = revcomp(plus[F1]) + plus[F2]        (= F1c + F2)
    BIP = plus[B1] + revcomp(plus[B2])        (= B1c + B2)
    B3  = revcomp(plus[B3])
    LF  = revcomp(plus[F2.end : F1.start])    (subwindow)
    LB  = plus[B1.end : B2.start]             (subwindow)
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict, replace

from .thermo import (dg_end, dg_end_threshold, gc_percent, gc_run_3p,
                     max_homopolymer, max_self_complement,
                     revcomp, tm)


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


def conc_for(st: "Settings", rol: str) -> float:
    """Werkconcentratie van een rol, als veelvoud van de basisconcentratie."""
    return st.dnac_nM * CONC_FACTOR[rol]


def windows_for_temp(st: "Settings", reaction_temp: float) -> dict:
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


def salt_shift(st: "Settings") -> float:
    """Hoeveel de Tm-schaal verschoven is t.o.v. waar de vensters bij horen."""
    return (tm(REF_OLIGO, st.dnac_nM, st.na_mM, st.mg_mM, st.dntp_mM)
            - tm(REF_OLIGO, st.cal_dnac_nM, st.cal_na_mM, st.cal_mg_mM,
                 st.cal_dntp_mM))


def effective_windows(st: "Settings") -> dict:
    """De Tm-vensters waar design() echt mee rekent, condities meegerekend."""
    d = salt_shift(st)
    velden = ("tm_outer", "tm_mid", "tm_inner", "tm_loop", "tm_loop_relaxed")
    return {f: (round(getattr(st, f)[0] + d, 2), round(getattr(st, f)[1] + d, 2))
            for f in velden}


def _with_salt_windows(st: "Settings") -> "Settings":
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
class Settings:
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

# De Tm-vensters zoals ze in Settings staan, dus voor eventuele zout- of
# temperatuurcorrectie. Verschilt het meegegeven venster hiervan, dan is dat
# een verschuiving en schuift de geijkte band evenveel mee.
_IJK_VENSTER = {"outer": (50.0, 60.0), "mid": (52.0, 64.0),
                "inner": (56.0, 67.0), "loop": (54.0, 63.0)}


def _candidates(seq: str, name: str, strand: str, lengths: tuple[int, int],
                tm_window: tuple[float, float], st: Settings,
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


def _build_f_half(seq: str, st: Settings) -> dict[int, list[HalfSet]]:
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


def _build_b_half(seq: str, st: Settings) -> dict[int, list[HalfSet]]:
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
               st: Settings, cache: dict | None = None) -> Oligo | None:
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

    relaxed = Settings(**{**st.__dict__, "gc": (25.0, 75.0),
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


def design(seq: str, st: Settings | None = None) -> list[LampSet]:
    st = _with_salt_windows(st or Settings())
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


def _oligo_terms(o: Oligo, rol: str, st: Settings) -> dict:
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


def score_terms(s: "LampSet", st: Settings) -> dict[str, float]:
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
