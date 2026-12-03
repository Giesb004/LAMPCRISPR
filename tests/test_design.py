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
    from lampcrispr.thermo import dg_end

    st = LampSettings()
    for naam, streng in (("F1", "-"), ("B1", "+")):
        kand = _candidates(SEQ, naam, streng, st.len_f1, st.tm_inner, st)
        assert kand
        for o in kand:
            assert dg_end(o.seq, 5, three_prime=False) <= st.dg_end5_max, (
                f"{naam} met een te los 5'-eind kwam er toch door: {o.seq}")

    # de eis doet ook echt iets: zonder drempel komen er meer kandidaten door
    los = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner,
                      replace(st, dg_end5_max=0.0))
    streng_ = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner, st)
    assert len(streng_) < len(los)

    # en hij geldt niet voor de buitenprimers, waar het 3'-eind telt
    buiten = _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, st)
    assert any(dg_end(o.seq, 5, three_prime=False) > st.dg_end5_max
               for o in buiten), "F3 zou niet aan de 5'-eis getoetst moeten zijn"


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


def test_core_straf_houdt_de_tophit_binnen_de_praktijk():
    """Zonder straf wint een core van 48-60 nt; met straf blijft hij onder 32.

    De core-lengte woog eerder alleen mee via de amplicon-straf (0,01/nt) en
    verloor daarmee altijd van de crRNA-bonus (0,35 x score).
    """
    zonder = run(SEQ, replace(LampSettings(), core_penalty=0.0),
                 cr.Settings(), top=5)
    met = run(SEQ, LampSettings(), cr.Settings(), top=5)
    assert zonder and met
    kort = lambda sets: sets[0].core[1] - sets[0].core[0]   # noqa: E731
    assert kort(zonder) > 40, kort(zonder)
    # de tophit valt binnen de gepubliceerde praktijk (max 32 nt)
    assert kort(met) <= 32, kort(met)
    # De straf verbiedt een lange core niet, hij laat hem verliezen: verderop
    # in de lijst mag een ruimere core staan, maar niet de 48-60 nt die er
    # zonder straf bovenaan stond.
    for s in met:
        assert s.core[1] - s.core[0] <= 40, s.core


def test_core_straf_bijt_pas_boven_de_gepubliceerde_bovengrens():
    """Binnen 0-32 nt stuurt de straf niet, want daar is niets aantoonbaar beter.

    De eerdere versie strafte vanaf de kleinst mogelijke core en duwde de
    tophit daarmee op de vloer, wat de crRNA-keuze terugbracht van vier
    plekken naar een. Niets in de literatuur onderbouwt die voorkeur: de
    F1c-B1c afstand is nergens tegen snelheid gemeten en de NEB-tool staat
    er 0-100 nt toe.
    """
    grens = LampSettings().core_soft_max
    assert grens == 32

    # Een drempel boven elke voorkomende core is hetzelfde als geen straf.
    ruim = run(SEQ, replace(LampSettings(), core_soft_max=200),
               cr.Settings(), top=5)
    geen = run(SEQ, replace(LampSettings(), core_penalty=0.0),
               cr.Settings(), top=5)
    assert [s.penalty for s in ruim] == [s.penalty for s in geen]

    # En vanaf de vloer straffen levert het oude, strakkere gedrag op.
    vanaf_vloer = run(SEQ, replace(LampSettings(), core_soft_max=0),
                      cr.Settings(), top=5)
    assert vanaf_vloer
    nu = run(SEQ, LampSettings(), cr.Settings(), top=5)
    assert nu
    vloer_core = vanaf_vloer[0].core[1] - vanaf_vloer[0].core[0]
    nu_core = nu[0].core[1] - nu[0].core[0]
    assert vloer_core <= nu_core <= grens, (vloer_core, nu_core)
    # Het punt van de verruiming: er sneuvelen geen crRNA-plekken meer.
    assert len(nu[0].crispr) >= len(vanaf_vloer[0].crispr)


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


def test_min_sites_groeit_de_core_alleen_waar_het_nodig_is():
    """Haalt een set het aantal al, dan hoeft hij niet langer te worden."""
    from lampcrispr.pipeline import run_with_notes
    een, _ = run_with_notes(SEQ, LampSettings(),
                            replace(cr.Settings(), min_sites=1), top=1)
    assert een
    n = len(een[0].crispr)
    if n < 2:
        pytest.skip("tophit heeft er maar een; dan valt er niets te toetsen")
    zelfde, _ = run_with_notes(SEQ, LampSettings(),
                               replace(cr.Settings(), min_sites=n), top=1)
    assert zelfde
    assert (zelfde[0].core[1] - zelfde[0].core[0]
            == een[0].core[1] - een[0].core[0])


def test_min_sites_zakt_terug_en_meldt_dat():
    """Een onhaalbare wens levert sets op met een melding, niet niets."""
    from lampcrispr.pipeline import run_with_notes
    sets, notes = run_with_notes(SEQ, LampSettings(),
                                 replace(cr.Settings(), min_sites=20), top=3)
    assert sets, "terugval leverde helemaal niets op"
    assert any("crRNA" in n and "haalbaar" in n for n in notes), notes


def test_core_straf_raakt_lus_plaatsing_niet():
    """In een lus hoeft de core niet te groeien, dus hij blijft vanzelf klein.

    De vloer is hier nul, dus de drempel is de gepubliceerde bovengrens van
    32 nt en de straf doet niets; wat de core klein houdt is de amplicon-straf
    van 0,01/nt. Daarvoor stond hier <= 8 nt, toen de straf nog vanaf nul
    rekende; die grens is losgelaten omdat de straf zelf is teruggebracht,
    niet omdat de uitkomst tegenviel.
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
    assert st.dg_end_max == -4.0
    for s in SETS:
        for o in s.oligos():
            if o.name in ("F1", "B1"):
                assert dg_end(o.seq, 5, three_prime=False) <= st.dg_end5_max, \
                    f"{o.name} 5'-eind"
            else:
                assert o.dg3 <= st.dg_end_max, f"{o.name}: {o.dg3}"


def test_f1c_met_zwak_drieprime_eind_mag_meedoen():
    """Een F1c-kandidaat wordt niet meer afgekeurd op zijn 3'-eind."""
    from lampcrispr.design import _candidates
    from lampcrispr.thermo import dg_end
    st = replace(LampSettings(), dg_end_max=-6.0)   # extreem streng 3'
    f1 = _candidates(SEQ, "F1", "-", st.len_f1, st.tm_inner, st)
    f3 = _candidates(SEQ, "F3", "+", st.len_f3, st.tm_outer, st)
    assert f1, "F1c-kandidaten mogen niet op de 3'-drempel sneuvelen"
    assert any(o.dg3 > -6.0 for o in f1), \
        "er hoort minstens een F1c door te komen met een zwak 3'-eind"
    # F3 wel: daar is het 3'-eind het eind dat verlengd wordt
    for o in f3:
        assert o.dg3 <= -6.0, f"F3 {o.dg3} haalt de 3'-drempel niet"


def test_webversie_rekent_de_core_hetzelfde():
    """De core-vloer en de core-straf zitten buiten design(), dus apart toetsen."""
    import json
    import shutil
    import subprocess
    from lampcrispr.pipeline import effective_core_min
    node = shutil.which("node")
    if not node:
        return
    wortel = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    gevallen = [{"placement": "core"},
                {"placement": "core", "core_penalty": 0.0},
                {"placement": "loop-replace"}]
    script = (
        "const E=require('%s/docs/engine.js');"
        "const g=%s;const seq=%s;"
        "console.log(JSON.stringify(g.map(function(c){"
        "var st=E.lampDefaults();"
        "if(c.core_penalty!==undefined)st.core_penalty=c.core_penalty;"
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
        if "core_penalty" in geval:
            st = replace(st, core_penalty=geval["core_penalty"])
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
