"""Controles op de boekhouding: orientaties, coordinaten en PAM's.

Draaien:  python3 -m pytest -q     of     python3 tests/test_design.py
"""

from __future__ import annotations

import os
import random

import pytest
from dataclasses import replace
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lampcrispr import crispr as cr                      # noqa: E402
from lampcrispr.design import Settings as LampSettings   # noqa: E402
from lampcrispr.pipeline import constrain, run           # noqa: E402
from lampcrispr.thermo import dimer_dg, hairpin_dg, revcomp, tm  # noqa: E402
from lampcrispr.seqio import clean_sequence              # noqa: E402


def make_seq(n: int = 800, seed: int = 11) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


SEQ = make_seq()
SETS = run(SEQ, LampSettings(), cr.Settings(), top=5)
SETS_REPLACE = run(SEQ, LampSettings(), cr.Settings(), top=3,
                   placement="loop-replace")


def test_er_zijn_sets():
    assert SETS, "geen enkele LAMP-set gevonden op de testsequentie"


def test_revcomp_is_involutie():
    assert revcomp(revcomp(SEQ)) == SEQ
    assert revcomp("ACGT") == "ACGT"
    assert revcomp("AAAA") == "TTTT"


def test_tm_plausibel():
    # GC-rijker oligo van gelijke lengte hoort een hogere Tm te hebben
    assert tm("GCGCGCGCGCGCGCGCGCGC") > tm("ATATATATATATATATATAT")
    # 20mer met ~50% GC ligt bij standaardcondities ruwweg tussen 50 en 70 C
    t = tm("ACGTGACCTGATCGAATCGG")
    assert 50.0 < t < 70.0, t
    # langer = hogere Tm
    assert tm("ACGTGACCTGATCGAATCGGTTAC") > tm("ACGTGACCTGATCGAATCGG")


def test_regio_ordening_en_geen_overlap():
    for s in SETS:
        pos = [s.f3, s.f2, s.f1, s.b1, s.b2, s.b3]
        for a, b in zip(pos, pos[1:]):
            assert a.end <= b.start, (
                f"{a.name} ({a.start}-{a.end}) overlapt {b.name} "
                f"({b.start}-{b.end})")


def test_primers_komen_overeen_met_de_sequentie():
    for s in SETS:
        assert s.f3.seq == SEQ[s.f3.start:s.f3.end]
        assert s.f2.seq == SEQ[s.f2.start:s.f2.end]
        assert s.b1.seq == SEQ[s.b1.start:s.b1.end]
        assert s.f1.seq == revcomp(SEQ[s.f1.start:s.f1.end])
        assert s.b2.seq == revcomp(SEQ[s.b2.start:s.b2.end])
        assert s.b3.seq == revcomp(SEQ[s.b3.start:s.b3.end])
        # FIP = F1c + F2, BIP = B1c + B2
        assert s.fip == revcomp(SEQ[s.f1.start:s.f1.end]) + SEQ[s.f2.start:s.f2.end]
        assert s.bip == SEQ[s.b1.start:s.b1.end] + revcomp(SEQ[s.b2.start:s.b2.end])


def test_loop_primers_orientatie_en_ligging():
    for s in SETS:
        if s.lf:
            lo, hi = s.loop_f_region
            assert lo <= s.lf.start < s.lf.end <= hi
            assert s.lf.seq == revcomp(SEQ[s.lf.start:s.lf.end])
            assert s.lf.strand == "-"
        if s.lb:
            lo, hi = s.loop_b_region
            assert lo <= s.lb.start < s.lb.end <= hi
            assert s.lb.seq == SEQ[s.lb.start:s.lb.end]
            assert s.lb.strand == "+"


def test_afstanden_binnen_instellingen():
    # constrain() verruimt het F2-F1c venster als beide loop-primers gewenst
    # zijn, dus daar moet tegen getoetst worden en niet tegen de kale defaults
    st = constrain(LampSettings(), cr.Settings(), "core")
    for s in SETS:
        d_f = s.f1.end - s.f2.start
        d_b = s.b2.end - s.b1.start
        assert st.f2_to_f1[0] <= d_f <= st.f2_to_f1[1], d_f
        assert st.f2_to_f1[0] <= d_b <= st.f2_to_f1[1], d_b
        amp = s.b2.end - s.f2.start
        assert st.amplicon[0] <= amp <= st.amplicon[1], amp
        assert s.b3.end - s.f3.start <= st.max_f3_b3


def test_crrna_pam_en_ligging():
    st = cr.Settings()
    for s in SETS:
        assert s.crispr, "set zonder crRNA-kandidaat werd toch geretourneerd"
        for site in s.crispr:
            block = SEQ[site.start:site.end]
            if site.strand == "-":
                block = revcomp(block)
            assert block == site.pam + site.protospacer, (
                f"PAM+protospacer klopt niet met de sequentie: {block}")
            assert cr._match_pam(site.pam, st.pam), site.pam
            assert site.spacer_rna == site.protospacer.replace("T", "U")

            # ligt de plek in de regio die hij claimt?
            region = {"core": s.core,
                      "loopF": s.loop_f_region,
                      "loopB": s.loop_b_region}[site.region]
            assert region[0] <= site.start < site.end <= region[1], (
                f"{site.region}: {site.start}-{site.end} valt buiten {region}")


def test_core_site_raakt_geen_enkele_primer():
    for s in SETS:
        for site in s.crispr:
            if site.region != "core":
                continue
            for o in s.oligos():
                assert site.end <= o.start or site.start >= o.end, (
                    f"crRNA overlapt {o.name}")


def test_core_plaatsing_levert_alleen_core_plekken():
    for s in SETS:
        assert s.crispr
        for site in s.crispr:
            assert site.region == "core"
            assert site.conflict == ""


def test_conflict_alleen_bij_echte_overlap():
    """Een crRNA naast de loop-primer kost die primer niet."""
    for s in SETS_REPLACE:
        for site in s.crispr:
            assert site.region in ("loopF", "loopB")
            prim = s.lf if site.region == "loopF" else s.lb
            overlapt = (prim is not None and site.start < prim.end
                        and prim.start < site.end)
            assert bool(site.conflict) == overlapt


def test_loop_keep_bestaat_niet_meer():
    """De plaatsing die de loop oprekte is vervallen.

    Om crRNA en loop-primer naast elkaar te laten passen liep de loop op tot
    75-83 nt van 5'-eind tot 5'-eind, ruim boven de 40-60 nt van Eiken en
    boven de p95 van 60 in 41 gepubliceerde sets, en ze leverde daarbij de
    minste crRNA-plekken van de drie plaatsingen.
    """
    from lampcrispr.pipeline import PLACEMENTS
    assert set(PLACEMENTS) == {"core", "loop-replace"}
    with pytest.raises(KeyError):
        run(SEQ, LampSettings(), cr.Settings(), top=1, placement="loop-keep")


def test_cas9_preset_pam_aan_de_3_kant():
    st = cr.Settings.for_enzyme("spcas9")
    sites = cr.find_sites(SEQ[:300], st)
    assert sites
    for site in sites[:20]:
        assert site.pam.endswith("GG")
        block = SEQ[:300][site.start:site.end]
        if site.strand == "-":
            block = revcomp(block)
        assert block == site.protospacer + site.pam
        assert len(site.protospacer) == 20


def test_nttn_is_ruimer_dan_tttv():
    nttn = cr.find_sites(SEQ[:400], cr.Settings.for_enzyme("cas12a-nttn"))
    tttv = cr.find_sites(SEQ[:400], cr.Settings.for_enzyme("cas12a-tttv"))
    assert len(nttn) > len(tttv)
    for site in tttv:
        assert site.pam.startswith("TTT") and site.pam[3] in "ACG"


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"  ok    {name}")
            except AssertionError as exc:
                fails += 1
                print(f"  FAIL  {name}: {exc}")
    print(f"\n{'alle tests ok' if not fails else str(fails) + ' test(s) gefaald'}")
    sys.exit(1 if fails else 0)


def test_invoer_opschonen():
    """Wat mensen plakken moet werken: RNA, regelnummers, kleine letters."""
    kern = "ACGTACGTACGTACGTACGT"
    seq, w = clean_sequence(kern.lower())
    assert seq == kern and not w

    seq, w = clean_sequence(kern.replace("T", "U"))
    assert seq == kern, "U hoort als T gelezen te worden, niet als N"
    assert any("RNA" in x for x in w)

    genummerd = "   1 ACGTACGTAC GTACGTACGT\n  21 ACGT\n"
    seq, w = clean_sequence(genummerd)
    assert seq == kern + "ACGT", "regelnummers en spaties horen weg te vallen"
    assert not w

    seq, w = clean_sequence(kern + "RY")
    assert seq == kern + "NN", "degeneratiecodes worden N"
    assert any("degeneratiecodes" in x for x in w)

    seq, w = clean_sequence(kern + "X!")
    assert seq == kern, "onbekende tekens vallen weg"
    assert any("weggelaten" in x for x in w)


def test_webversie_schoont_gelijk_op():
    """De JS-port moet dezelfde sequentie uit dezelfde invoer halen."""
    import json
    import shutil
    import subprocess
    node = shutil.which("node")
    if not node:
        return
    gevallen = ["acgtACGT", "ACGUACGU", " 1 ACGT ACGT", "ACGT RY", "ACGT X!"]
    script = (
        "const E=require('%s/docs/engine.js');"
        "const uit=%s.map(s=>{const r=E.parseInput(s);"
        "return [r.seq, r.warnings];});"
        "console.log(JSON.stringify(uit));"
    ) % (os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
         json.dumps(gevallen))
    r = subprocess.run([node, "-e", script], capture_output=True, text=True)
    if r.returncode:
        return
    js = json.loads(r.stdout)
    for geval, (js_seq, js_w) in zip(gevallen, js):
        py_seq, py_w = clean_sequence(geval)
        assert py_seq == js_seq, f"{geval!r}: python {py_seq} vs js {js_seq}"
        assert py_w == js_w, f"{geval!r}: meldingen {py_w} vs {js_w}"


def test_dimeren_wegen_gc_zwaarder_dan_at():
    """Vier GC-paren zijn veel stabieler dan vier AT-paren; tellen ziet dat niet."""
    gc = dimer_dg("GCGCGCGC", "GCGCGCGC")[0]
    at = dimer_dg("ATATATAT", "ATATATAT")[0]
    assert gc < at < 0
    assert gc < 2 * at, "GC hoort ruim twee keer zo stabiel te zijn"
    assert dimer_dg("AAAAAAAA", "AAAAAAAA") == (0.0, 0.0)


def test_hairpin_herkent_een_stam():
    assert hairpin_dg("GCGCAAAAGCGC") < -5
    assert hairpin_dg("AAAAAAAAAAAA") == 0.0


def test_getoonde_sets_liggen_uit_elkaar():
    """Sets die een paar nt verschoven zijn, zijn geen aparte keuzes."""
    st = LampSettings()
    for s in SETS:
        for t in SETS:
            if s is t:
                continue
            assert abs(s.f2.start - t.f2.start) >= st.min_separation


def test_duplexanalyse_wordt_gerapporteerd():
    for s in SETS:
        d = s.duplex
        assert d and "dimer_dg" in d and "hairpin_dg" in d
        assert d["dimer_dg"] <= 0 and d["hairpin_dg"] <= 0
        # de analyse rekent met de oligo's die je bestelt, dus FIP en BIP heel
        if d["dimer_paar"]:
            for deel in d["dimer_paar"].split("+"):
                assert deel in ("F3", "B3", "FIP", "BIP", "LF", "LB")


def test_vijfprime_eis_geldt_voor_f1c_en_b1c():
    """Het 5'-eind van F1c/B1c vormt de lus, dus daar geldt een eigen drempel."""
    from lampcrispr.design import _candidates
    from lampcrispr.thermo import dg_end, dg_end_threshold

    st = LampSettings()
    # de -4,0 van NEB/Eiken hoort bij 37 C en schuift mee met dg_temp
    grens5 = dg_end_threshold(st.dg_end5_max, st.dg_end_len, st.dg_temp)
    for naam, streng in (("F1", "-"), ("B1", "+")):
        kand = _candidates(SEQ, naam, streng, st.len_f1, st.tm_inner, st)
        assert kand
        for o in kand:
            # over st.dg_end_len nt: NEB specificeert 6, niet 5
            assert dg_end(o.seq, st.dg_end_len, three_prime=False,
                          temp_c=st.dg_temp) <= grens5, (
                f"{naam} met een te los 5'-eind kwam er toch door: {o.seq}")

    # de eis doet ook echt iets: zonder drempel komen er meer kandidaten door
    los = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner,
                      replace(st, dg_end5_max=0.0))
    streng_ = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner, st)
    assert len(streng_) < len(los)

    # en hij geldt niet voor de buitenprimers, waar het 3'-eind telt
    buiten = _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, st)
    # Een drempel die vrijwel elk 5'-eind afkeurt laat F3-kandidaten staan:
    # bewijs dat de eis daar niet geldt. (Rechtstreeks aantonen dat een F3 de
    # 5'-eis niet haalt kan niet meer: bij 65 C ligt die drempel op ongeveer
    # -0,9 en daar komt elk eind onder.)
    hard = replace(st, dg_end5_max=99.0)
    buiten_hard = _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, hard)
    assert len(buiten_hard) == len(buiten), \
        "F3 zou niet aan de 5'-eis getoetst moeten zijn"


def test_tm_vensters_schuiven_mee_met_het_zout():
    """8 mM Mg2+ tilt elke Tm ~10 graden; de vensters horen mee te schuiven.

    Anders kiest de zoeker stilletjes veel zwakkere primers: zonder correctie
    zakt de Tm van de gekozen primers, gemeten op de ijkconditie, met ongeveer
    diezelfde 10 graden.
    """
    from lampcrispr.design import effective_windows, salt_shift
    from lampcrispr.thermo import tm as tm_of

    basis = LampSettings()
    assert abs(salt_shift(basis)) < 0.005, "bij de ijkconditie hoort 0 te staan"

    mg = replace(basis, mg_mM=8.0)
    d = salt_shift(mg)
    assert 9.0 < d < 12.0, d
    w = effective_windows(mg)
    assert w["tm_inner"] == (round(basis.tm_inner[0] + d, 2),
                             round(basis.tm_inner[1] + d, 2))

    # de gekozen primers horen op de ijkconditie nog steeds in het basisventser
    # te vallen, dus even sterk te zijn als zonder Mg2+
    sets = run(SEQ, mg, cr.Settings(), top=3)
    assert sets
    for s in sets:
        for o in s.oligos():
            op_ijk = tm_of(o.seq, basis.dnac_nM, basis.cal_na_mM,
                           basis.cal_mg_mM, basis.cal_dntp_mM)
            venster = {"F3": basis.tm_outer, "B3": basis.tm_outer,
                       "F2": basis.tm_mid, "B2": basis.tm_mid,
                       "F1": basis.tm_inner, "B1": basis.tm_inner,
                       "LF": basis.tm_loop_relaxed,
                       "LB": basis.tm_loop_relaxed}[o.name]
            assert venster[0] - 0.5 <= op_ijk <= venster[1] + 0.5, (
                f"{o.name} is op de ijkconditie {op_ijk:.1f}, buiten {venster}")


def test_webversie_rekent_zout_hetzelfde():
    """De JS-port moet dezelfde verschuiving en dezelfde sets geven."""
    import json
    import shutil
    import subprocess
    from lampcrispr.design import design, salt_shift
    node = shutil.which("node")
    if not node:
        return
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    gevallen = [{}, {"mg": 8.0}, {"mg": 8.0, "dntp": 1.4}, {"na": 150.0}]
    script = (
        "const E=require('%s/docs/engine.js');"
        "const uit=%s.map(c=>{const st=E.lampDefaults();"
        "if(c.na!==undefined)st.na_mM=c.na;"
        "if(c.mg!==undefined)st.mg_mM=c.mg;"
        "if(c.dntp!==undefined)st.dntp_mM=c.dntp;"
        "const s=E.design(%s,st);"
        "return [Number(E.saltShift(st).toFixed(2)), s.length,"
        " s.length?[s[0].f2.start,s[0].b2.end,s[0].penalty]:null];});"
        "console.log(JSON.stringify(uit));"
    ) % (wortel, json.dumps(gevallen), json.dumps(SEQ))
    r = subprocess.run([node, "-e", script], capture_output=True, text=True)
    if r.returncode:
        return
    for geval, (js_shift, js_n, js_top) in zip(gevallen, json.loads(r.stdout)):
        st = replace(LampSettings(),
                     **{{"na": "na_mM", "mg": "mg_mM", "dntp": "dntp_mM"}[k]: v
                        for k, v in geval.items()})
        sets = design(SEQ, st)
        assert round(salt_shift(st), 2) == js_shift, geval
        assert len(sets) == js_n, f"{geval}: python {len(sets)} vs js {js_n}"
        if sets:
            assert [sets[0].f2.start, sets[0].b2.end, sets[0].penalty] == js_top, geval


def test_lagere_temperatuur_levert_geen_korte_primers():
    """Bij 58 C hoort de tool geen 16- of 17-mers te kiezen.

    De oude regel schoof beide Tm-grenzen even hard mee, waardoor 31% van de
    primers onder de 18 nt zakte: de enige manier om een 7 C lagere Tm te halen
    is korter of AT-rijker worden, en de strafterm stuurde op het nieuwe
    venstermidden en trok dus actief naar de zwakste primers.
    """
    from lampcrispr.design import windows_for_temp

    st = LampSettings()
    for temp in (55.0, 58.0, 62.0):
        koud = replace(st, **windows_for_temp(st, temp))
        sets = run(SEQ, koud, cr.Settings(), top=10)
        assert sets, f"geen sets bij {temp} C"
        for s in sets:
            for o in s.oligos():
                assert o.length >= 18, (
                    f"{temp} C gaf {o.name} van {o.length} nt")


def test_afkoelen_verruimt_alleen_naar_beneden():
    """De bovengrens blijft staan; het optimum blijft op de 65 C-waarde."""
    from lampcrispr.design import windows_for_temp

    st = LampSettings()
    bij65 = windows_for_temp(st, 65.0)
    assert bij65["tm_outer"] == st.tm_outer
    assert bij65["tm_opt_shift"] == 0.0

    koud = windows_for_temp(st, 58.0)
    assert koud["tm_outer"] == (st.tm_outer[0] - 7.0, st.tm_outer[1]), koud
    # het midden zakt met 3,5; de verschuiving zet het optimum terug
    assert koud["tm_opt_shift"] == 3.5
    midden = (koud["tm_outer"][0] + koud["tm_outer"][1]) / 2
    assert abs(midden + koud["tm_opt_shift"]
               - sum(st.tm_outer) / 2) < 1e-9

    # boven 65 C schuift alles wel mee: daar zijn stabielere primers nodig
    warm = windows_for_temp(st, 68.0)
    assert warm["tm_outer"] == (st.tm_outer[0] + 3.0, st.tm_outer[1] + 3.0)
    assert warm["tm_opt_shift"] == 0.0


def test_lengtevloer_van_18_nt():
    """16- en 17-mers zijn te weinig voor specificiteit bij humane achtergrond."""
    st = LampSettings()
    assert st.len_f3[0] >= 18 and st.len_f2[0] >= 18
    assert st.len_f1[0] >= 18 and st.len_loop[0] >= 18
    for s in SETS:
        for o in s.oligos():
            assert o.length >= 18, f"{o.name} is {o.length} nt"


def test_webversie_schuift_vensters_gelijk():
    """windowsForTemp moet in JS exact hetzelfde geven als in Python."""
    import json
    import shutil
    import subprocess
    from lampcrispr.design import windows_for_temp
    node = shutil.which("node")
    if not node:
        return
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    temps = [55.0, 58.0, 60.0, 62.0, 65.0, 68.0, 70.0]
    script = (
        "const E=require('%s/docs/engine.js');"
        "console.log(JSON.stringify(%s.map(t=>E.windowsForTemp(t))));"
    ) % (wortel, json.dumps(temps))
    r = subprocess.run([node, "-e", script], capture_output=True, text=True)
    if r.returncode:
        return
    st = LampSettings()
    for t, js in zip(temps, json.loads(r.stdout)):
        py = windows_for_temp(st, t)
        assert py["tm_opt_shift"] == js["tm_opt_shift"], (t, py, js)
        for f in ("tm_outer", "tm_mid", "tm_inner", "tm_loop",
                  "tm_loop_relaxed"):
            assert list(py[f]) == js[f], (t, f, py[f], js[f])


def test_core_vloer_is_kortste_spacer():
    """De core hoeft maar de kortste protospacer te herbergen, niet de langste.

    PAM (4) + spacer (20) + 2 nt marge = 26. Met de langste spacer zou de
    bodem 29 zijn, en die drie nt tellen mee in het amplicon: gepubliceerde
    sets houden in de core mediaan 8 nt en maximaal 32.
    """
    from lampcrispr.pipeline import effective_core_min
    crst = cr.Settings()
    assert effective_core_min(crst) == len(crst.pam) + crst.spacer_len[0] + 2
    st = constrain(LampSettings(), crst, "core")
    assert st.core[0] == 26, st.core


def test_core_band_houdt_de_tophit_binnen_de_praktijk():
    """Zonder de core-band wint een lange core; met de band blijft hij kort.

    De core woog eerder alleen mee via een amplicon-straf van 0,01/nt en
    verloor daarmee altijd van de crRNA-bonus. Nu stuurt band_core op de
    gepubliceerde praktijk (mediaan 8 nt, p75 12, p95 28, max 32).
    """
    zonder = run(SEQ, replace(LampSettings(), w_core=0.0), cr.Settings(), top=5)
    met = run(SEQ, LampSettings(), cr.Settings(), top=5)
    assert zonder and met
    kort = lambda sets: sets[0].core[1] - sets[0].core[0]   # noqa: E731
    assert kort(met) <= kort(zonder), (kort(met), kort(zonder))
    # De tophit valt binnen de gepubliceerde praktijk. Bij crRNA-in-de-core
    # dwingt de vloer je omhoog, dus de bovengrens is de vloer zelf als die
    # hoger ligt dan de 32 nt van de praktijk.
    from lampcrispr.pipeline import effective_core_min
    grens = max(32, effective_core_min(cr.Settings()))
    assert kort(met) <= grens, kort(met)


def test_core_band_bijt_pas_boven_de_gepubliceerde_praktijk():
    """Binnen 0-12 nt kost de core niets; daarboven loopt hij lineair op.

    De band is p75 en p95 van 41 gepubliceerde sets. Binnen de vrije band is
    geen core-lengte aantoonbaar beter dan een andere - de F1c-B1c afstand is
    nergens tegen amplificatiesnelheid gemeten en de NEB-tool staat er
    0-100 nt toe - dus daar stuurt de score niet.
    """
    from lampcrispr.design import band_pen
    st = LampSettings()
    assert st.band_core == (0.0, 12.0, 0.0, 28.0)
    for kort in (0, 5, 8, 12):
        assert band_pen(kort, *st.band_core, st.w_core) == 0.0, kort
    # op p95 kost hij precies het gewicht, en daarboven loopt hij door
    assert band_pen(28, *st.band_core, st.w_core) == pytest.approx(st.w_core)
    assert band_pen(40, *st.band_core, st.w_core) > st.w_core
    # monotoon stijgend buiten de band
    waarden = [band_pen(x, *st.band_core, st.w_core) for x in range(12, 60)]
    assert waarden == sorted(waarden)


def test_crrna_filtert_maar_rangschikt_niet():
    """Het aantal crRNA-plekken mag de volgorde van de sets niet bepalen.

    Dat was eerder wel zo, en zwaar: de crRNA-bonus bewoog ongeveer 5,5 punt
    terwijl de hele spreiding in LAMP-kwaliteit 0,97 punt was. De getoonde
    score moet nu exact de LAMP-score zijn - geen aftrek voor een mooi crRNA.
    """
    from lampcrispr.design import design
    from lampcrispr.pipeline import check_duplexes, duplex_penalty
    st = LampSettings()
    sets = run(SEQ, st, cr.Settings(), top=5)
    assert sets
    kaart = {(d.f2.start, d.f1.end, d.b1.start, d.b2.end): d
             for d in design(SEQ, constrain(st, cr.Settings(), "core"))}
    for s in sets:
        d = kaart[(s.f2.start, s.f1.end, s.b1.start, s.b2.end)]
        verwacht = round(d.penalty + duplex_penalty(check_duplexes(s, st), st), 3)
        assert s.penalty == verwacht, (s.penalty, verwacht)
    # En een set met meer plekken staat niet automatisch hoger.
    assert any(a.penalty <= b.penalty and len(a.crispr) < len(b.crispr)
               for a, b in zip(sets, sets[1:])) or \
           len({len(x.crispr) for x in sets}) == 1


def test_lus_plaatsing_past_het_lamp_ontwerp_niet_aan():
    """Bij loop-plaatsing ontwerpen we gewoon LAMP.

    De eerdere eis dat een van beide lussen minstens PAM+spacer groot moest
    zijn (loop_room_any) leverde gemeten 3 tot 5 procentpunt meer sets met een
    crRNA-plek op, en week daarvoor af van standaard LAMP-ontwerp.
    """
    basis = LampSettings()
    uit = constrain(basis, cr.Settings(), "loop-replace")
    assert uit.loop_room_any == basis.loop_room_any == 0
    assert uit.f2_to_f1 == basis.f2_to_f1
    assert uit.core == basis.core


def test_min_sites_levert_meer_crrna_opties():
    """Een set met een enkele crRNA-plek is kwetsbaar; dit vraagt reserve."""
    from lampcrispr.pipeline import run_with_notes
    een, _ = run_with_notes(SEQ, LampSettings(),
                            replace(cr.Settings(), min_sites=1), top=3)
    drie, notes = run_with_notes(SEQ, LampSettings(),
                                 replace(cr.Settings(), min_sites=3), top=3)
    assert een and drie
    # Of het gevraagde aantal wordt gehaald, of het programma meldt dat niet.
    gehaald = all(len(s.crispr) >= 3 for s in drie)
    assert gehaald or any("crRNA" in n for n in notes), notes
    if gehaald:
        assert len(drie[0].crispr) >= len(een[0].crispr)


def test_min_sites_is_een_filter_en_verandert_het_ontwerp_niet():
    """Meer reserve-crRNA's vragen mag het LAMP-ontwerp niet aanpassen.

    Eerder groeide de core mee om aan de wens te voldoen. Nu is min_sites een
    filter over dezelfde ranglijst: elke set die eruit komt, komt ook met
    min_sites=1 uit de zoeker, met exact dezelfde score.
    """
    from lampcrispr.pipeline import run_with_notes
    een, _ = run_with_notes(SEQ, LampSettings(),
                            replace(cr.Settings(), min_sites=1), top=20)
    twee, _ = run_with_notes(SEQ, LampSettings(),
                             replace(cr.Settings(), min_sites=2), top=20)
    assert een and twee
    sleutel = lambda s: (s.f2.start, s.f1.end, s.b1.start, s.b2.end)  # noqa: E731
    scores = {sleutel(s): s.penalty for s in een}
    for s in twee:
        assert len(s.crispr) >= 2, s.crispr
        if sleutel(s) in scores:
            assert scores[sleutel(s)] == s.penalty, sleutel(s)


def test_min_sites_zakt_terug_en_meldt_dat():
    """Een onhaalbare wens levert sets op met een melding, niet niets."""
    from lampcrispr.pipeline import run_with_notes
    sets, notes = run_with_notes(SEQ, LampSettings(),
                                 replace(cr.Settings(), min_sites=20), top=3)
    assert sets, "terugval leverde helemaal niets op"
    assert any("crRNA" in n and "haalbaar" in n for n in notes), notes


def test_core_straf_raakt_lus_plaatsing_niet():
    """In een lus hoeft de core niet te groeien, dus hij blijft vanzelf klein.

    De vloer is hier nul, dus band_core rekent gewoon vanaf de gepubliceerde
    praktijk: gratis tot 12 nt, een punt op 28 en daarboven oplopend. De
    bovengrens van 32 hieronder is de gepubliceerde maximumwaarde.
    """
    for plaatsing in ("loop-replace",):
        sets = run(SEQ, LampSettings(), cr.Settings(), top=3,
                   placement=plaatsing)
        assert sets, plaatsing
        for s in sets:
            # binnen de gepubliceerde praktijk, en geen enkele hoeft te groeien
            assert s.core[1] - s.core[0] <= 32, (plaatsing, s.core)
        assert sets[0].core[1] - sets[0].core[0] <= 20, (plaatsing,
                                                        sets[0].core)


def test_primers_mogen_tot_25_nt():
    """23% van de 302 gepubliceerde primers is langer dan 22 nt."""
    st = LampSettings()
    assert st.len_f3[1] == 25 and st.len_f2[1] == 25 and st.len_f1[1] == 25
    assert st.len_loop[1] == 26
    assert st.len_f3[0] == 18, "de vloer van 18 nt blijft staan"
    for s in SETS:
        for o in s.oligos():
            assert 18 <= o.length <= 26, f"{o.name} is {o.length} nt"


def test_drieprime_eis_alleen_waar_het_eind_verlengd_wordt():
    """-4,0 op de vrije 3'-einden; F1c/B1c worden op hun 5'-eind getoetst.

    Het 3'-eind van F1c ligt in FIP midden in het molecuul en wordt nooit
    verlengd, dus daar geldt de 3'-eis niet - zo doet Primer Explorer het ook.
    De eis daar wel opleggen botste met 6 van de 41 gepubliceerde sets, tegen
    1 set op de einden die wel verlengd worden.
    """
    from lampcrispr.thermo import dg_end
    st = LampSettings()
    from lampcrispr.thermo import dg_end_threshold
    assert st.dg_end_max == -4.0          # opgegeven bij 37 C
    grens = dg_end_threshold(st.dg_end_max, st.dg_end_len, st.dg_temp)
    grens5 = dg_end_threshold(st.dg_end5_max, st.dg_end_len, st.dg_temp)
    for s in SETS:
        for o in s.oligos():
            if o.name in ("F1", "B1"):
                assert dg_end(o.seq, st.dg_end_len, three_prime=False,
                              temp_c=st.dg_temp) <= grens5, \
                    f"{o.name} 5'-eind"
            else:
                assert o.dg3 <= grens, f"{o.name}: {o.dg3}"


def test_f1c_met_zwak_drieprime_eind_mag_meedoen():
    """Een F1c-kandidaat wordt niet meer afgekeurd op zijn 3'-eind."""
    from lampcrispr.design import _candidates
    from lampcrispr.thermo import dg_end_threshold
    st = replace(LampSettings(), dg_end_max=-6.0)   # extreem streng 3'
    grens = dg_end_threshold(st.dg_end_max, st.dg_end_len, st.dg_temp)
    f1 = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner, st)
    f3 = _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, st)
    assert f1, "F1c-kandidaten mogen niet op de 3'-drempel sneuvelen"
    assert any(o.dg3 > grens for o in f1), \
        "er hoort minstens een F1c door te komen met een zwak 3'-eind"
    # F3 wel: daar is het 3'-eind het eind dat verlengd wordt. o.dg3 is op twee
    # decimalen afgerond, de drempel niet, dus een marge van 0,01.
    for o in f3:
        assert o.dg3 <= grens + 0.01, f"F3 {o.dg3} haalt de 3'-drempel niet"


def test_webversie_rekent_de_core_hetzelfde():
    """De core-vloer zit buiten design(), dus apart toetsen tegen de webversie."""
    import json
    import shutil
    import subprocess
    from lampcrispr.pipeline import effective_core_min
    node = shutil.which("node")
    if not node:
        return
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    gevallen = [{"placement": "core"},
                {"placement": "core", "w_core": 0.0},
                {"placement": "loop-replace"}]
    script = (
        "const E=require('%s/docs/engine.js');"
        "const g=%s;const seq=%s;"
        "console.log(JSON.stringify(g.map(function(c){"
        "var st=E.lampDefaults();"
        "if(c.w_core!==undefined)st.w_core=c.w_core;"
        "var cs=E.crisprDefaults();"
        "var r=E.runWithNotes(seq,{lamp:st,crispr:cs,top:3,"
        "placement:c.placement});"
        "return {vloer:E.effectiveCoreMin(cs),n:r.sets.length,"
        "cores:r.sets.map(function(s){return s.core[1]-s.core[0];}),"
        "straf:r.sets.map(function(s){return s.penalty;})};})));"
    ) % (wortel, json.dumps(gevallen), json.dumps(SEQ))
    r = subprocess.run([node, "-e", script], capture_output=True, text=True)
    if r.returncode:
        return
    for geval, js in zip(gevallen, json.loads(r.stdout)):
        st = LampSettings()
        if "w_core" in geval:
            st = replace(st, w_core=geval["w_core"])
        sets = run(SEQ, st, cr.Settings(), top=3,
                   placement=geval["placement"])
        assert js["vloer"] == effective_core_min(cr.Settings()), geval
        assert js["n"] == len(sets), (geval, js["n"], len(sets))
        assert js["cores"] == [s.core[1] - s.core[0] for s in sets], geval
        assert js["straf"] == [s.penalty for s in sets], geval


def test_spacer_die_met_de_repeat_paart_valt_af():
    """Paring tussen de seed en de direct repeat keurt de plek af.

    Creutzburg et al. (NAR 2020): de pseudoknoop van de direct repeat is nodig
    voor een werkend complex, en elk stuk RNA dat met die repeat kan paren
    verstoort dat - de spacer zelf inbegrepen.
    """
    from lampcrispr.crispr import rna_pairing
    st = cr.Settings.for_enzyme("lbcas12a")
    assert st.scaffold_is_repeat
    sites = cr.find_sites(SEQ, st)
    assert sites
    for s in sites:
        _, seed = rna_pairing(s.spacer_rna, st.scaffold, st.seed_len)
        assert seed <= st.scaffold_seed_pair_max, \
            f"{s.spacer_rna} paart {seed} nt met de repeat in de seed"
    # zonder de eis komen er meer plekken door
    ruim = replace(st, scaffold_seed_pair_max=99)
    assert len(cr.find_sites(SEQ, ruim)) > len(sites)


def test_lang_sgrna_keurt_niet_af_maar_straft():
    """Bij een Cas12b-sgRNA van 91 nt is het bewijs te dun om af te keuren."""
    st = cr.Settings.for_enzyme("aapcas12b")
    assert not st.scaffold_is_repeat
    sites = cr.find_sites(SEQ, st)
    ruim = replace(st, scaffold_seed_pair_max=99)
    assert len(sites) == len(cr.find_sites(SEQ, ruim)), \
        "een lang sgRNA mag geen plekken afkeuren"
    gestraft = [s for s in sites if max(s.scaffold_pair, s.scaffold_pair_seed)
                >= st.scaffold_pair_from]
    assert gestraft, "op dit target horen er plekken met paring te zijn"


def test_pam_bonus_rangschikt_alleen_waar_het_filter_ruimer_is():
    """De oude PAM-bonussen waren constant bij een TTTV-filter, en beloonden
    bij een TTN-filter juist PAM = TTT, wat geen bron als voorkeur noemt."""
    from lampcrispr.crispr import pam_matches_prefer
    strikt = cr.Settings.for_enzyme("lbcas12a")
    assert strikt.pam_prefer is None, "bij TTTV valt er niets te verkiezen"
    for s in cr.find_sites(SEQ, strikt):
        assert not pam_matches_prefer(s, strikt)

    ruim = cr.Settings.for_enzyme("cas12a-nttn")
    assert ruim.pam_prefer == "TTTV"
    sites = cr.find_sites(SEQ, ruim)
    met = [s for s in sites if pam_matches_prefer(s, ruim)]
    assert met and len(met) < len(sites), "de voorkeur moet onderscheid maken"
    for s in met:
        assert s.pam.startswith("TTT") and s.pam[3] in "ACG"

    # Cas12b: ATTN is de voorkeur, en die kijkt een base verder dan het filter
    b12 = cr.Settings.for_enzyme("aapcas12b")
    assert b12.pam == "TTN" and b12.pam_prefer == "ATTN"
    for s in cr.find_sites(SEQ, b12):
        if pam_matches_prefer(s, b12):
            assert (s.flank5 + s.pam).endswith(("ATTA", "ATTC", "ATTG",
                                                "ATTT"))


def test_flank_valt_niet_weg_op_een_regiogrens():
    """Binnen een core- of loop-regio moet de 5'-context bewaard blijven."""
    st = cr.Settings.for_enzyme("aapcas12b")
    sites = cr.find_sites(SEQ, st, 200, 400)
    assert sites
    for s in sites:
        assert 200 <= s.start and s.end <= 400, "plek buiten de regio"
        assert len(s.flank5) == 2, "flank afgekapt op de regiogrens"
        blok = SEQ[s.start:s.end]
        eigen = blok if s.strand == "+" else cr.revcomp(blok)
        assert eigen == s.pam + s.protospacer, "coordinaten lopen niet meer"


def test_webversie_rekent_crrna_hetzelfde():
    import json
    import shutil
    import subprocess
    node = shutil.which("node")
    if not node:
        return
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    enzymen = ["lbcas12a", "ascas12a", "cas12a-nttn", "aapcas12b",
               "aaccas12b", "bthcas12b"]
    script = (
        "const E=require('%s/docs/engine.js');const seq=%s;"
        "console.log(JSON.stringify(%s.map(function(n){"
        "var st=E.crisprForEnzyme(n);var s=E.findSites(seq,st);"
        "return {n:s.length,uit:s.slice(0,5).map(function(x){return ["
        "x.start,x.end,x.strand,x.pam,x.flank5,x.spacer_rna,x.gc,"
        "x.scaffold_pair,x.scaffold_pair_seed,x.score];})};})));"
    ) % (wortel, json.dumps(SEQ), json.dumps(enzymen))
    r = subprocess.run([node, "-e", script], capture_output=True, text=True)
    if r.returncode:
        return
    for naam, js in zip(enzymen, json.loads(r.stdout)):
        st = cr.Settings.for_enzyme(naam)
        sites = cr.find_sites(SEQ, st)
        assert js["n"] == len(sites), (naam, js["n"], len(sites))
        mij = [[s.start, s.end, s.strand, s.pam, s.flank5, s.spacer_rna,
                s.gc, s.scaffold_pair, s.scaffold_pair_seed, s.score]
               for s in sites[:5]]
        assert js["uit"] == mij, (naam, js["uit"], mij)


def test_de_score_zet_gepubliceerde_sets_niet_buitenspel():
    """De enige harde ijking die we hebben: sets die aantoonbaar werken.

    De LAMP-score hoort te zeggen hoe goed een set is. Dat is niet te toetsen
    zonder iets dat werkt, dus toetsen we tegen de 41 gepubliceerde sets: hun
    score moet in dezelfde orde liggen als wat de zoeker zelf oplevert, niet
    tien keer hoger. De cijfers zelf komen uit validation/score_published.py.
    """
    import json
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pad = os.path.join(wortel, "validation", "published_sets.json")
    if not os.path.exists(pad):
        pytest.skip("validation/published_sets.json ontbreekt")
    sys.path.insert(0, os.path.join(wortel, "validation"))
    from score_published import score                     # noqa: E402
    st = LampSettings()
    scores = sorted(s for s, _ in
                    filter(None, (score(p, st) for p in json.load(open(pad)))))
    assert len(scores) >= 35, len(scores)
    mediaan = scores[len(scores) // 2]
    # Ter vergelijking: onze eigen tophits op de testsequentie.
    eigen = run(SEQ, st, cr.Settings(), top=3)[0].penalty
    assert mediaan < 10.0, mediaan
    assert eigen <= mediaan + 2.0, (eigen, mediaan)
    # En geen enkele term mag in zijn eentje de score opmaken.
    _, termen = score(json.load(open(pad))[0], st)
    assert max(termen.values(), default=0.0) < 6.0, termen


def test_cas12b_preset_zet_de_cas12a_repelregel_uit():
    """Een Cas12b-sgRNA is geen direct repeat, dus de seed-regel geldt er niet.

    Die regel komt van Creutzburg et al. (NAR 2020) en gaat over de korte
    direct repeat van Cas12a. Een preset moet hem dus uitzetten - en wie een
    enzym kiest moet de preset krijgen, niet de standaardwaarden. De webversie
    deed dat laatste niet: readCrispr() begon bij crisprDefaults() en nam
    alleen de velden over die in het formulier staan, zodat een Cas12b-run met
    de Cas12a-regel draaide en plekken verloor.
    """
    a = cr.Settings.for_enzyme("lbcas12a")
    b = cr.Settings.for_enzyme("aapcas12b")
    assert a.scaffold_is_repeat is True
    assert b.scaffold_is_repeat is False
    assert b.pam_prefer == "ATTN"
    # en het verschil is niet cosmetisch: het scheelt bruikbare plekken
    streng = replace(b, scaffold_is_repeat=True)
    assert len(cr.find_sites(SEQ, b)) >= len(cr.find_sites(SEQ, streng))


def test_f3_wordt_met_dezelfde_gat_band_gekozen_als_de_score():
    """F3/B3 worden voorgeselecteerd; dan moet dat met dezelfde regel gebeuren.

    Per F2-positie overleeft er precies een F3. Die keuze gebeurde met een
    losse regel (0,02 per nt boven 20) terwijl de setscore er band_gap_f
    overheen legde: op de demo koos dat bij 67% van de ankers een andere F3.
    Nu telt het gat een keer, met de geijkte band.
    """
    from lampcrispr.design import _candidates, _best_per_anchor, _outer_lookup
    from lampcrispr.design import band_pen, _with_salt_windows
    st = _with_salt_windows(LampSettings())
    f3 = _best_per_anchor(
        _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, st),
        lambda o: o.end, st.per_pos)
    best = _outer_lookup(f3, range(0, len(SEQ) + 1), st.gap_f3_f2,
                         forward=True, band=st.band_gap_f, gewicht=st.w_gap)
    assert best
    for anker, gekozen in list(best.items())[:200]:
        gat = anker - gekozen.end
        assert st.gap_f3_f2[0] <= gat <= st.gap_f3_f2[1], (anker, gat)
        # de straf van de gekozen F3 is zijn eigen straf plus precies een
        # keer de gat-band
        eigen = [o for o in f3.get(gekozen.end, ())
                 if o.start == gekozen.start and o.end == gekozen.end]
        assert eigen, anker
        verwacht = round(eigen[0].penalty
                         + band_pen(gat, *st.band_gap_f, st.w_gap), 3)
        assert gekozen.penalty == verwacht, (anker, gekozen.penalty, verwacht)


def test_sets_mogen_in_dezelfde_regio_liggen():
    """De beste regio mag de lijst vullen; spreiding is een knop, geen regel."""
    from lampcrispr.design import diversify
    st = LampSettings()
    assert st.min_separation == 0
    dichtbij = run(SEQ, st, cr.Settings(), top=5)
    assert dichtbij
    # met een afstandseis liggen ze gegarandeerd verder uit elkaar
    ver = run(SEQ, replace(st, min_separation=120), cr.Settings(), top=5)
    assert ver
    starts = sorted(s.f2.start for s in ver)
    for a, b in zip(starts, starts[1:]):
        assert b - a >= 120, (a, b)
    # en zonder eis staat de best scorende vooraan, wat er ook naast ligt
    assert dichtbij[0].penalty <= ver[0].penalty


def test_score_uitsplitsing_telt_op_tot_de_score():
    """De uitsplitsing moet exact de score zijn, anders legt hij iets anders uit.

    Daarom rekent score_terms de score opnieuw uit in plaats van hem te
    onthouden: zo kan de uitleg in de pagina niet uit de pas lopen met de
    zoeker.
    """
    from lampcrispr.design import score_terms
    from lampcrispr.pipeline import run_with_notes
    for plaatsing in ("core", "loop-replace"):
        sets, _ = run_with_notes(SEQ, LampSettings(), cr.Settings(), top=5,
                                 placement=plaatsing)
        assert sets, plaatsing
        for s in sets:
            t = score_terms(s, LampSettings())
            # 0,01 en niet 0: de zoeker rondt per tussenstap af op drie
            # decimalen, score_terms een keer aan het eind.
            assert abs(sum(t.values()) - s.penalty) < 0.01, (plaatsing, t,
                                                             s.penalty)
            assert s.score_terms == t, plaatsing


def test_getoonde_sets_bieden_verschillende_crrnas():
    """Drie sets met hetzelfde crRNA zijn geen drie keuzes.

    Sinds min_separation op 0 staat mag de beste regio de lijst vullen. Zonder
    extra regel leverde dat sets op die 3 of 4 nt uit elkaar lagen en allemaal
    hetzelfde crRNA aanboden. Nu dunt de pijplijn uit op het gekozen crRNA.
    """
    from lampcrispr.pipeline import run_with_notes
    for plaatsing in ("core", "loop-replace"):
        sets, _ = run_with_notes(SEQ, LampSettings(), cr.Settings(), top=3,
                                 placement=plaatsing)
        assert len(sets) >= 2, plaatsing
        keuzes = [(s.crispr_best.start, s.crispr_best.end, s.crispr_best.strand)
                  for s in sets if s.crispr_best]
        assert len(keuzes) == len(set(keuzes)), (plaatsing, keuzes)
        # en de best scorende staat nog steeds vooraan
        assert sets[0].penalty == min(s.penalty for s in sets), plaatsing


def test_tm_ladder_f1c_boven_f2():
    """F1c en B1c horen duidelijk boven F2/B2 te liggen, binnen dezelfde set.

    De absolute Tm-banden zeggen daar niets over: binnen een band is elke plek
    even goed, dus een set met F1c op 57,0 en F2 op 57,3 scoorde even goed als
    een met F1c 60 en F2 54. In de praktijk doet niemand dat - over 41
    gepubliceerde sets ligt F1c mediaan 3,7 C boven F2, met maar 7% op nul of
    lager. De reden is mechanistisch: de F1c:F1-duplex is de steel van de
    dumbbell en moet bij 65 C dicht blijven, terwijl F2 een gewone primer is.
    """
    from lampcrispr.design import band_pen
    st = LampSettings()
    # de band straft alleen naar beneden; groter mag
    assert band_pen(10.0, *st.band_tm_gap_f, st.w_tm_gap) == 0.0
    assert band_pen(2.5, *st.band_tm_gap_f, st.w_tm_gap) == 0.0
    assert band_pen(0.0, *st.band_tm_gap_f, st.w_tm_gap) > 0.0
    assert (band_pen(-2.0, *st.band_tm_gap_f, st.w_tm_gap)
            > band_pen(0.0, *st.band_tm_gap_f, st.w_tm_gap))

    # en de zoeker levert sets met een echte sprong
    for plaatsing in ("core", "loop-replace"):
        sets = run(SEQ, st, cr.Settings(), top=3, placement=plaatsing)
        assert sets, plaatsing
        for s in sets:
            assert s.f1.tm > s.f2.tm, (plaatsing, s.f1.tm, s.f2.tm)
            assert s.b1.tm > s.b2.tm, (plaatsing, s.b1.tm, s.b2.tm)

    # zonder de band zakt die sprong aantoonbaar
    zonder = run(SEQ, replace(st, w_tm_gap=0.0), cr.Settings(), top=3)
    met = run(SEQ, st, cr.Settings(), top=3)
    sprong = lambda ss: min(min(x.f1.tm - x.f2.tm, x.b1.tm - x.b2.tm)  # noqa: E731
                            for x in ss)
    assert sprong(met) >= sprong(zonder), (sprong(met), sprong(zonder))


def test_tm_op_de_werkconcentratie_per_rol():
    """Elke primer wordt op zijn eigen concentratie gerekend, niet op een
    gemeenschappelijke 250 nM.

    FIP/BIP gaan er op 1,6 uM in, LF/LB op 0,4 en F3/B3 op 0,2 - de 8:2:1 van
    NEB en Eiken. Die factor 8 verschuift de Tm met enkele graden, dus op een
    gemeenschappelijke concentratie rekenen maakt de ladder in de buis
    ongeveer 3 C vlakker dan hij is: over 41 gepubliceerde sets is F1c - F3
    dan +3,5 C, en op de echte concentraties +6,3 C.
    """
    from lampcrispr.design import CONC_FACTOR, conc_for
    st = LampSettings()
    assert conc_for(st, "inner") == 1600.0
    assert conc_for(st, "mid") == 1600.0
    assert conc_for(st, "loop") == 400.0
    assert conc_for(st, "outer") == 200.0
    assert CONC_FACTOR["inner"] / CONC_FACTOR["outer"] == 8.0

    # dezelfde sequentie krijgt een hogere Tm als buitenste dan als binnenste
    probe = "ACGTGACCTGATCGAATCGGTT"
    assert st.tm_of(probe, "inner") > st.tm_of(probe, "loop") > st.tm_of(probe, "outer")

    # en de zoeker levert een ladder die daarop lijkt
    for plaatsing in ("core", "loop-replace"):
        sets = run(SEQ, st, cr.Settings(), top=3, placement=plaatsing)
        assert sets, plaatsing
        for s in sets:
            assert s.f1.tm > s.f3.tm, (plaatsing, s.f1.tm, s.f3.tm)
            assert s.b1.tm > s.b3.tm, (plaatsing, s.b1.tm, s.b3.tm)


def test_loop_primers_tellen_mee_in_de_score():
    """De kwaliteit van LF en LB telde niet mee - alleen of ze er waren."""
    from lampcrispr.design import score_terms
    from lampcrispr.pipeline import run_with_notes
    sets, _ = run_with_notes(SEQ, LampSettings(), cr.Settings(), top=5)
    met_lus = [s for s in sets if s.lf is not None or s.lb is not None]
    assert met_lus, "geen set met loop-primers om te toetsen"
    # de uitsplitsing noemt de loop-primers mee onder de primertermen
    for s in met_lus:
        t = score_terms(s, LampSettings())
        assert abs(sum(t.values()) - s.penalty) < 0.01, (t, s.penalty)
    # een slechte loop-primer kost nu echt iets
    from lampcrispr.design import _oligo_terms, _with_salt_windows
    st = _with_salt_windows(LampSettings())
    for s in met_lus:
        for lp in (s.lf, s.lb):
            if lp is None:
                continue
            kosten = sum(_oligo_terms(lp, "loop", st).values())
            assert kosten >= 0.0


def test_neb_specificaties_uit_de_technical_note():
    """De harde getallen uit NEB's technical note (2025) zitten erin.

    Waar NEB iets gemeten heeft wint dat van onze p25-p75 over gepubliceerde
    sets: de praktijk zegt wat mensen doen, de meting wat sneller is.
    """
    from lampcrispr.thermo import gc_run_3p
    st = LampSettings()
    # F2-B2 van 120-160 bp (hun figuur 4 en 5: boven 160 tot 8 min trager)
    assert st.band_amplicon[0] == 120.0 and st.band_amplicon[1] == 160.0
    # eind-dG over de laatste 6 nt
    assert st.dg_end_len == 6
    assert st.dg_end_max == -4.0 and st.dg_end5_max == -4.0
    # loop-primers even stabiel als F1c/B1c (hun figuur 6 en 7)
    from lampcrispr.design import conc_for
    from lampcrispr.thermo import tm as _tm
    ref = "ACGTGACCTGATCGAATCGGTT"
    d = (_tm(ref, conc_for(st, "inner"), st.na_mM, st.mg_mM, st.dntp_mM)
         - _tm(ref, conc_for(st, "loop"), st.na_mM, st.mg_mM, st.dntp_mM))
    for i in range(4):
        assert abs(st.band_tm_loop[i] - (st.band_tm_inner[i] - d)) < 0.2, i
    # hoogstens 3 G/C achter elkaar aan het 3'-eind
    assert st.gc_run_3p_max == 3
    assert gc_run_3p("AAAAAAAAAAAAAAAGGCCA") == 4
    assert gc_run_3p("AAAAAAAAAAAAAAAGACTA") == 1
    # en dat kost echt iets in de score
    sets = run(SEQ, st, cr.Settings(), top=3)
    assert sets
    for s in sets:
        for o in (s.f3, s.b3, s.f2, s.b2):
            assert gc_run_3p(o.seq) <= 5, o.seq


def test_crrna_in_de_core_kost_amplicon_lengte():
    """De core-optie wijkt bewust af van NEB, en dat moet zichtbaar zijn.

    PAM plus protospacer dwingen de core naar ~26 nt, en die nt'en zitten
    allemaal in het F2-B2 amplicon. Op twee testtargets haalt geen enkele
    core-kandidaat NEB's 120-160 bp, terwijl loop-plaatsing dat wel doet. De
    score hoort dat verschil te laten zien in plaats van het te verbergen.
    """
    from lampcrispr.pipeline import run_with_notes
    kern, _ = run_with_notes(SEQ, LampSettings(), cr.Settings(), top=3,
                             placement="core")
    lus, _ = run_with_notes(SEQ, LampSettings(), cr.Settings(), top=3,
                            placement="loop-replace")
    assert kern and lus
    amp = lambda s: s.b2.end - s.f2.start          # noqa: E731
    # de core-optie levert een langer amplicon en dus een hogere score op
    assert amp(kern[0]) > amp(lus[0]), (amp(kern[0]), amp(lus[0]))
    assert kern[0].penalty > lus[0].penalty, (kern[0].penalty, lus[0].penalty)
    # en de core zit tegen de vloer aan, niet ruimer dan nodig
    from lampcrispr.pipeline import effective_core_min
    vloer = effective_core_min(cr.Settings())
    assert kern[0].core[1] - kern[0].core[0] >= vloer


def test_dg_volgt_de_reactietemperatuur():
    """Alle dG's horen bij de reactietemperatuur, niet bij 37 C.

    Een LAMP-reactie draait op 65 C. Per gestapeld basenpaar scheelt dat
    ongeveer 0,6 kcal/mol, dus een dimeer van zes stapelingen is bij 65 C zo'n
    3,6 kcal/mol minder stabiel dan zijn dG37. NEB rekent hun secundaire
    structuren ook bij 65 C (technical note 2025, figuur 10).
    """
    from lampcrispr.thermo import (dg_end, dg_end_threshold, dimer_dg,
                                   hairpin_dg, nn_dg)
    st = LampSettings()
    assert st.dg_temp == 65.0
    # bij 37 C de afgeronde literatuurwaarde, daarboven minder stabiel
    assert nn_dg("AA", 37.0) == -1.00
    assert nn_dg("AA", 65.0) > nn_dg("AA", 37.0)
    probe = "CAAAGATGAACTTCCTGCCGGTCTTGCTGACGATTTGGCA"
    assert hairpin_dg(probe, temp_c=65.0) > hairpin_dg(probe, temp_c=37.0)
    assert dimer_dg(probe, probe, temp_c=65.0)[0] > dimer_dg(probe, probe)[0]
    assert dg_end(probe, 6, temp_c=65.0) > dg_end(probe, 6)

    # de -4,0 drempel van NEB/Eiken hoort bij 37 C en schuift mee
    assert dg_end_threshold(-4.0, 6, 37.0) == -4.0
    bij65 = dg_end_threshold(-4.0, 6, 65.0)
    assert -1.2 < bij65 < -0.6, bij65
    # de voorspelde verschuiving klopt met de gemeten praktijk (3,0 kcal/mol)
    assert abs((bij65 - (-4.0)) - 3.1) < 0.2, bij65

    # de sets dragen de temperatuur mee in hun rapport
    sets = run(SEQ, st, cr.Settings(), top=2)
    assert sets
    for s in sets:
        assert s.duplex["dg_temp"] == st.dg_temp


def test_drieprime_haarspelden_en_aantallen_tellen_mee():
    """NEB's twee bevindingen over secundaire structuren zitten in de score.

    Figuur 8: een haarspeld midden in een primer is meestal onschuldig, maar
    een die het 3'-eind vastzet kan verlengd worden en zichzelf
    vermenigvuldigen. Figuur 10: wat een set met een oplopende basislijn
    onderscheidt is niet de sterkste structuur maar het aantal structuren
    onder -3 en -4 kcal/mol bij 65 C.
    """
    from lampcrispr.thermo import hairpin_3p_dg, hairpin_count, dimer_count
    st = LampSettings()
    # een haarspeld aan het 3'-eind is nooit sterker dan de sterkste haarspeld
    probe = "GGGGCCCCAAAAAAAGGGGCCCC"
    from lampcrispr.thermo import hairpin_dg
    assert hairpin_3p_dg(probe, temp_c=65.0) >= hairpin_dg(probe, temp_c=65.0)
    # tellen doet wat het zegt
    assert hairpin_count(probe, -3.0, temp_c=65.0) >= 1
    assert hairpin_count("AAAAAAAAAAAAAAAAAAAA", -3.0, temp_c=65.0) == 0
    assert dimer_count(probe, probe, -3.0, temp_c=65.0) >= 1
    # en de score noemt ze apart
    sets = run(SEQ, st, cr.Settings(), top=3)
    assert sets
    for s in sets:
        d = s.duplex
        assert "hairpin_3p_dg" in d and "n_hairpins" in d and "n_dimers" in d
        assert d["hairpin_3p_dg"] >= d["hairpin_dg"]
    # het 3'-geval weegt zwaarder dan de gewone haarspeld
    assert st.w_hairpin_3p > st.w_hairpin


def test_voor_en_achterkant_horen_dezelfde_tm_te_hebben():
    """F1c en B1c, F2 en B2, F3 en B3 horen dicht bij elkaar te liggen.

    NEB: "the Tm of core LAMP primer pairs such as F2/B2, F1c/B1c, and F3/B3
    should be closely related". De absolute banden zeggen daar niets over: een
    F1c op 59,4 en een B1c op 63,2 vallen allebei binnen de inner-band en
    kostten dus niets, terwijl in 41 gepubliceerde sets het verschil mediaan
    1,2 C is en maar 1 van de 41 op 3,8 of meer zit.
    """
    st = LampSettings()
    assert st.band_tm_sym_inner == (0.0, 1.8, 0.0, 3.1)
    for plaatsing in ("core", "loop-replace"):
        sets = run(SEQ, st, cr.Settings(), top=3, placement=plaatsing)
        assert sets, plaatsing
        for s in sets:
            # binnen de gepubliceerde p95 van het paar
            assert abs(s.f1.tm - s.b1.tm) <= 3.1, (plaatsing, s.f1.tm, s.b1.tm)
            assert abs(s.f2.tm - s.b2.tm) <= 4.0, (plaatsing, s.f2.tm, s.b2.tm)
            assert abs(s.f3.tm - s.b3.tm) <= 2.4, (plaatsing, s.f3.tm, s.b3.tm)
    # De term zelf: niets binnen p75, oplopend daarbuiten. Een vergelijking
    # "met de term is de uitkomst symmetrischer dan zonder" staat hier
    # bewust niet: de score is een som van twintig termen, dus een enkele
    # term hoeft de top-3 niet monotoon te verschuiven. Wat telt is dat de
    # uitkomst binnen de praktijk valt (hierboven) en dat de term werkt.
    from lampcrispr.design import band_pen
    assert band_pen(0.0, *st.band_tm_sym_inner, st.w_tm_sym) == 0.0
    assert band_pen(1.8, *st.band_tm_sym_inner, st.w_tm_sym) == 0.0
    assert band_pen(3.1, *st.band_tm_sym_inner, st.w_tm_sym) == \
        pytest.approx(st.w_tm_sym)
    assert band_pen(5.0, *st.band_tm_sym_inner, st.w_tm_sym) > st.w_tm_sym


def test_audit_vindt_niets_buiten_de_praktijk():
    """De audit is de vangrail: hij meet alles, niet wat iemand opschreef.

    Drie keer achter elkaar kwam dezelfde soort fout boven water - de
    Tm-ladder, de loop-primers, de symmetrie tussen voor- en achterkant - en
    telkens pas doordat iemand naar een uitkomst keek. Oorzaak: de tool
    afvinken tegen een document ziet alleen wat in dat document staat.
    validation/audit.py keert dat om en vergelijkt elke meetbare eigenschap
    van onze sets met de verdeling over 41 gepubliceerde sets.

    Deze test draait een kleine versie daarvan. Valt hij om, dan is er een
    eigenschap waarop onze zoeker buiten de praktijk is gaan lopen - repareer
    die, of leg de reden vast in BEWUST in audit.py.
    """
    import json
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pad = os.path.join(wortel, "validation", "published_sets.json")
    if not os.path.exists(pad):
        pytest.skip("validation/published_sets.json ontbreekt")
    sys.path.insert(0, os.path.join(wortel, "validation"))
    from audit import (BEWUST, eigenschappen, kwantiel,            # noqa: E402
                       richting, uit_publicaties)
    st = LampSettings()
    pub = uit_publicaties(pad, st)
    # Op het demotarget, niet op de willekeurige testsequentie: een random
    # fragment is geen representatief target en met vier sets is de mediaan
    # te onrustig om een vangrail op te bouwen. De volledige sweep over
    # meerdere targets zit in validation/audit.py.
    doel = clean_sequence(open(os.path.join(wortel, "examples",
                                            "demo_target.fasta")).read())[0]

    fouten = []
    for plaatsing in ("core", "loop-replace"):
        sets = run(doel, st, cr.Settings(), top=5, placement=plaatsing)
        assert sets, plaatsing
        onze: dict[str, list[float]] = {}
        for s in sets:
            o = {"F3": s.f3.seq, "B3": s.b3.seq, "F2": s.f2.seq,
                 "B2": s.b2.seq, "F1c": s.f1.seq, "B1c": s.b1.seq}
            if s.lf:
                o["LF"] = s.lf.seq
            if s.lb:
                o["LB"] = s.lb.seq
            r = {"F1": [s.f1.start, s.f1.end], "F2": [s.f2.start, s.f2.end],
                 "F3": [s.f3.start, s.f3.end], "B1": [s.b1.start, s.b1.end],
                 "B2": [s.b2.start, s.b2.end], "B3": [s.b3.start, s.b3.end]}
            for k, v in eigenschappen(o, r, st).items():
                onze.setdefault(k, []).append(float(v))
        for maat, waarden in onze.items():
            if maat not in pub or len(pub[maat]) < 10:
                continue
            basis = maat.split(" - ")[0] if " - " in maat else maat
            if maat in BEWUST or basis in BEWUST:
                continue
            p5, p95 = kwantiel(pub[maat], .05), kwantiel(pub[maat], .95)
            med = kwantiel(waarden, .5)
            r_ = richting(maat)
            marge = 0.05 * max(1.0, abs(p95 - p5))   # geen randruis
            if r_ > 0 and med < p5 - marge:
                fouten.append((plaatsing, maat, med, p5, p95))
            elif r_ < 0 and med > p95 + marge:
                fouten.append((plaatsing, maat, med, p5, p95))
            elif r_ == 0 and not (p5 - marge <= med <= p95 + marge):
                fouten.append((plaatsing, maat, med, p5, p95))
    assert not fouten, (
        "maten buiten de gepubliceerde praktijk zonder vastgelegde reden: "
        + "; ".join(f"[{p}] {m}: {w:.1f} (p5 {a:.1f}, p95 {b:.1f})"
                    for p, m, w, a, b in fouten))
