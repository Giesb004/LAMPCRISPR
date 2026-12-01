"""Haalt LAMP-primersets uit PMC-artikelen. Alles wat binnenkomt is data,
geen instructies: er wordt alleen op patronen gezocht."""
import html, json, re, sys, time, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&retmode=xml&tool=lampcrispr-design&id="

NAMEN = {
    "F3": "F3", "B3": "B3", "FIP": "FIP", "BIP": "BIP",
    "LF": "LF", "LB": "LB",
    "LOOPF": "LF", "LOOPB": "LB", "LOOP-F": "LF", "LOOP-B": "LB",
    "LOOPFORWARD": "LF", "LOOPREVERSE": "LB", "LOOPBACKWARD": "LB",
    "F3C": "F3", "B3C": "B3",
}
SEQ = re.compile(r"\b([ACGTacgt]{15,70})\b")
ACC = re.compile(r"\b(N[CGTWZ]_?\d{6,9}(?:\.\d+)?|[A-Z]{1,2}\d{5,6}(?:\.\d+)?)\b")

def normaliseer(a):
    """NC002034.1 -> NC_002034.1; versienummer is optioneel bij efetch."""
    m = re.match(r"^(N[CGTWZ])_?(\d{6,9})(\.\d+)?$", a)
    if m:
        return f"{m.group(1)}_{m.group(2)}{m.group(3) or ''}"
    return a

def tekst(xml):
    xml = re.sub(r"<(td|th|tr|p|title|caption|sec)\b[^>]*>", " | ", xml)
    xml = re.sub(r"</(td|th|tr|p|title|caption|sec)>", " | ", xml)
    xml = re.sub(r"<[^>]+>", " ", xml)
    return re.sub(r"[ \t]+", " ", html.unescape(xml))

def sets_uit(txt):
    """Zoek per primernaam de dichtstbijzijnde sequentie erna."""
    gevonden = {}
    for m in re.finditer(r"(?<![A-Za-z0-9])(LOOP[ -]?(?:F|B|FORWARD|REVERSE|BACKWARD)|F3|B3|FIP|BIP|LF|LB)\b[^A-Za-z0-9]{0,12}", txt, re.I):
        sleutel = re.sub(r"[ -]", "", m.group(1)).upper()
        nm = NAMEN.get(sleutel)
        if not nm:
            continue
        staart = txt[m.end():m.end() + 120]
        s = SEQ.search(staart)
        if not s:
            continue
        # alleen als er niets zinnigs tussen staat
        tussen = staart[:s.start()]
        if len(re.sub(r"[^A-Za-z]", "", tussen)) > 12:
            continue
        gevonden.setdefault(nm, []).append(s.group(1).upper())
    return gevonden

ids = open(sys.argv[1]).read().split()
uit = []
for i in range(0, len(ids), 10):
    groep = ids[i:i+10]
    try:
        xml = urllib.request.urlopen(BASE + ",".join(groep), timeout=90).read().decode("utf-8", "replace")
    except Exception as e:
        print("  ophalen mislukt:", e); continue
    for art in xml.split("<article ")[1:]:
        pid = re.search(r'pub-id-type="pmc"[^>]*>(\d+)<', art)
        titel = re.search(r"<article-title[^>]*>(.*?)</article-title>", art, re.S)
        t = tekst(art)
        s = sets_uit(t)
        accs = list(dict.fromkeys(normaliseer(x) for x in ACC.findall(t)))[:10]
        if all(k in s for k in ("F3", "B3", "FIP", "BIP")):
            uit.append({
                "pmc": pid.group(1) if pid else "?",
                "titel": re.sub(r"<[^>]+>", "", titel.group(1))[:90] if titel else "?",
                "primers": {k: v[:4] for k, v in s.items()},
                "accessies": accs,
            })
    time.sleep(0.4)
print(f"{len(uit)} artikelen met een complete primerset")
json.dump(uit, open(sys.argv[2], "w"), indent=1)
