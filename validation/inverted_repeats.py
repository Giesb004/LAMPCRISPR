#!/usr/bin/env python3
"""Zoekt omgekeerde herhalingen in een target, en waarom ze niet gescoord worden.

Twee primers van dezelfde streng die op tegenoverliggende armen van een
omgekeerde herhaling landen zijn elkaars omgekeerd complement, en vormen dus
per definitie een dimeer. Dat leek een goede reden om zulke herhalingen apart
te straffen. Deze meting zegt van niet, en dit script is er om dat na te
kunnen rekenen in plaats van het op gezag aan te nemen.

    python3 validation/inverted_repeats.py target.fasta
    python3 validation/inverted_repeats.py target.fasta --min-stem 8

Wat de meting op het MalK-fragment (1116 nt) liet zien:

  * De amplicons van twee sets die het nat NIET deden bevatten een omgekeerde
    herhaling van 7 bp (387-393 <-> 438-444).
  * Het amplicon van de NEB-set die het nat WEL deed bevat er ook een van
    7 bp (813-819 <-> 871-877), en bovendien de enige herhaling van 9 bp in
    het hele fragment (599-607 <-> 738-746).
  * Bij de NEB-set liggen F1c en F2 zelfs op tegenoverliggende armen, en toch
    is de haarspeld van hun FIP maar -3,29 kcal/mol.

Een herhaling van die lengte onderscheidt werkende van niet-werkende sets dus
niet. Het gevolg dat er wel toe doet - hoe sterk de oligo's daardoor aan
elkaar plakken - wordt al gemeten door de dimeer- en haarspeldtermen in de
score, op banden die op 41 gepubliceerde sets geijkt zijn. Een aparte
strafterm zou datzelfde een tweede keer tellen en zou afgaan op sets die
aantoonbaar werken.
"""

from __future__ import annotations

import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from lampcrispr.thermo import revcomp                      # noqa: E402


def inverted_repeats(seq: str, min_stem: int = 7, max_loop: int = 300,
                     lo: int = 0, hi: int | None = None) -> list[dict]:
    """Alle omgekeerde herhalingen met een stam van minstens `min_stem` bp."""
    hi = len(seq) if hi is None else hi
    uit: list[dict] = []
    for i in range(lo, hi - min_stem):
        for L in range(min(16, hi - i), min_stem - 1, -1):
            doel = revcomp(seq[i:i + L])
            j = seq.find(doel, i + L + 3, min(hi, i + L + 3 + max_loop))
            if j >= 0:
                uit.append({"stem": L, "arm1": (i + 1, i + L),
                            "arm2": (j + 1, j + L), "loop": j - (i + L),
                            "seq": seq[i:i + L]})
                break
    uit.sort(key=lambda r: (-r["stem"], r["arm1"]))
    return uit


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--min-stem", type=int, default=7)
    ap.add_argument("--max-loop", type=int, default=300)
    args = ap.parse_args()

    seq = "".join(l.strip() for l in open(args.fasta) if not l.startswith(">"))
    seq = re.sub(r"[^ACGTacgt]", "", seq).upper()
    rs = inverted_repeats(seq, args.min_stem, args.max_loop)
    print(f"{len(seq)} nt, stam >= {args.min_stem} bp, lus <= {args.max_loop} nt")
    if not rs:
        print("  geen")
        return 0
    gezien: list[int] = []
    for r in rs:
        if any(abs(r["arm1"][0] - x) < 20 for x in gezien):
            continue
        gezien.append(r["arm1"][0])
        print(f"  {r['stem']:2d} bp  {r['arm1'][0]:5d}-{r['arm1'][1]:<5d} <-> "
              f"{r['arm2'][0]:5d}-{r['arm2'][1]:<5d}  lus {r['loop']:3d} nt  "
              f"{r['seq']} / {revcomp(r['seq'])}")
    print("\nLet op: deze lijst is diagnostisch. De score straft er niet op,")
    print("zie de uitleg boven in dit bestand.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
