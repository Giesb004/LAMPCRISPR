"""Command line interface: lampcrispr."""

from __future__ import annotations

import argparse
import sys

from . import crispr as cr
from . import report
from .design import Settings as LampSettings, windows_for_temp
from .seqio import clean_sequence, read_fasta
from .pipeline import constrain, run_with_notes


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
                        + ", ".join(sorted(cr.ENZYMES)))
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
    cr_st = cr.Settings.for_enzyme(args.enzyme) if args.enzyme else cr.Settings()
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
        info = cr.ENZYMES[args.enzyme.lower()]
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
            print(report.to_json(sets, name))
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
                print(report.set_to_text(s, i, name, cr_st.scaffold))
                print()
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
