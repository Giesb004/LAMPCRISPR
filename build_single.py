"""Bouwt lampcrispr_single.py: alle modules samengevoegd tot een bestand.

De twee klassen die 'Settings' heten worden omgenoemd naar LampSettings en
CrisprSettings, en de module-aliassen (cr., report.) worden weggewerkt.
"""

from __future__ import annotations

import pathlib
import re

SRC = pathlib.Path(__file__).parent / "lampcrispr"
OUT = pathlib.Path(__file__).parent / "lampcrispr_single.py"

ORDER = ["thermo", "seqio", "design", "crispr", "pipeline", "report", "cli"]

HEADER = '''#!/usr/bin/env python3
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
'''

# Beide modules hebben een klasse Settings; die moeten los van elkaar
# benoemd worden, dus de rename gebeurt per module voor het samenvoegen.
PER_MODULE = {
    "design": [(r"\bSettings\b", "LampSettings")],
    "crispr": [(r"\bSettings\b", "CrisprSettings")],
}

# toegepast op de hele samengevoegde tekst
RENAMES = [
    # module-aliassen
    (r"\bcr\.Settings\b", "CrisprSettings"),
    (r"\bcr\.ENZYMES\b", "ENZYMES"),
    (r"\bcr\.annotate_for_lampset\b", "annotate_for_lampset"),
    (r"\bcr\.find_sites\b", "find_sites"),
    (r"\bcr\._match_pam\b", "_match_pam"),
    (r"\breport\.to_json\b", "to_json"),
    (r"\breport\.set_to_text\b", "set_to_text"),
]

# regels die per module weg moeten (imports binnen het pakket, dubbele stdlib)
DROP = re.compile(
    r"^(from __future__ import annotations|import math|import json|import sys|"
    r"import argparse|from functools import lru_cache|"
    r"from dataclasses import .*|from \.\w* import .*|from \. import .*|"
    r"R = 1\.9872.*)$")


def strip_module(name: str, text: str) -> str:
    lines = text.splitlines()
    # module-docstring bewaren als commentaar-kop
    out: list[str] = []
    i = 0
    if lines and lines[0].startswith('"""'):
        doc: list[str] = []
        if lines[0].count('"""') == 2:
            doc.append(lines[0].strip('"'))
            i = 1
        else:
            doc.append(lines[0].lstrip('"'))
            i = 1
            while i < len(lines) and '"""' not in lines[i]:
                doc.append(lines[i])
                i += 1
            i += 1
        out.append("# " + "=" * 70)
        out.append(f"# {name}.py")
        for d in doc:
            d = d.rstrip()
            out.append(f"# {d}" if d else "#")
        out.append("# " + "=" * 70)
    else:
        out.append("# " + "=" * 70)
        out.append(f"# {name}.py")
        out.append("# " + "=" * 70)

    body: list[str] = []
    j = i
    while j < len(lines):
        ln = lines[j]
        if DROP.match(ln):
            # import over meerdere regels: doorlopen tot de haakjes sluiten
            depth = ln.count("(") - ln.count(")")
            j += 1
            while depth > 0 and j < len(lines):
                depth += lines[j].count("(") - lines[j].count(")")
                j += 1
            continue
        body.append(ln)
        j += 1
    # entrypoint van cli.py laten we voor het einde van het bestand
    while body and body[-1].strip() in ("", 'raise SystemExit(main())',
                                        'if __name__ == "__main__":'):
        body.pop()
    out.append("")
    out.extend(body)
    return "\n".join(out).rstrip() + "\n"


def main() -> None:
    parts = [HEADER]
    for name in ORDER:
        text = (SRC / f"{name}.py").read_text()
        for pattern, repl in PER_MODULE.get(name, ()):
            text = re.sub(pattern, repl, text)
        parts.append("\n\n" + strip_module(name, text))
    merged = "".join(parts)
    for pattern, repl in RENAMES:
        merged = re.sub(pattern, repl, merged)
    merged += '\n\nif __name__ == "__main__":\n    raise SystemExit(main())\n'
    OUT.write_text(merged)
    print(f"{OUT} geschreven: {len(merged.splitlines())} regels")


if __name__ == "__main__":
    main()
