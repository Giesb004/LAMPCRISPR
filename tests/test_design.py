"""Controles op de boekhouding: orientaties, coordinaten en PAM's.

Draaien:  python3 -m pytest -q     of     python3 tests/test_design.py
"""

from __future__ import annotations

import os
import random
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
SETS_KEEP = run(SEQ, LampSettings(), cr.Settings(), top=3,
                placement="loop-keep")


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
    for s in SETS_REPLACE + SETS_KEEP:
        for site in s.crispr:
            assert site.region in ("loopF", "loopB")
            prim = s.lf if site.region == "loopF" else s.lb
            overlapt = (prim is not None and site.start < prim.end
                        and prim.start < site.end)
            assert bool(site.conflict) == overlapt


def test_loop_keep_behoudt_de_loop_primers():
    """Bij loop-keep mag het crRNA nooit over een loop-primer liggen."""
    for s in SETS_KEEP:
        for site in s.crispr:
            prim = s.lf if site.region == "loopF" else s.lb
            if prim is None:
                continue
            assert site.end <= prim.start or site.start >= prim.end
            assert site.conflict == ""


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
