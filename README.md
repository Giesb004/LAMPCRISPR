# lampcrispr

Ontwerpt LAMP-primersets op een stuk DNA en zoekt binnen het amplicon een
crRNA-plek met een opgegeven PAM (standaard `NTTN`, Cas12a-achtig).

**Webversie: https://giesb004.github.io/LAMPCRISPR/** — sequentie plakken,
primers eruit, geen installatie. Dezelfde berekening als de Python-versie.

```bash
python3 -m lampcrispr examples/demo_target.fasta --top 3
python3 -m lampcrispr target.fasta --json > design.json
python3 -m lampcrispr --seq ACGT... --enzyme cas12a-tttv
```

Geen dependencies buiten de standaardbibliotheek. Python 3.10+.
Tests: `python3 tests/test_design.py` (of `python3 -m pytest -q`).

## Wat er ontworpen wordt

Regio's op de plus-streng, in deze volgorde:

```
F3 ---- F2 --(LF)-- F1 ==core== B1 --(LB)-- B2 ---- B3
```

Oligo's die eruit komen:

| oligo | samenstelling |
|-------|---------------|
| F3    | plus-streng F3-regio |
| FIP   | revcomp(F1-regio) + F2-regio  (= F1c + F2) |
| BIP   | B1-regio + revcomp(B2-regio)  (= B1c + B2) |
| B3    | revcomp(B3-regio) |
| LF    | revcomp van de regio tussen F2 en F1 |
| LB    | plus-streng van de regio tussen B1 en B2 |

### Criteria

Standaardwaarden, grotendeels de Primer Explorer / Eiken-conventies:

- Tm F1c/B1c 63–67 °C, F2/B2 en F3/B3 58–63 °C, LF/LB 58–68 °C
  (deze horen bij een LAMP van 65 °C; zie Reactietemperatuur hieronder)
- GC 40–65 %, geen homopolymeer langer dan 4 nt
- 3'-eind dG37 (laatste 5 nt) ≤ −3,5 kcal/mol
- F2 5' → F1c 5' (= `F1.end − F2.start`): 40–68 nt
- gat F3 → F2: 0–25 nt
- F2 → B2 (amplicon): 120–200 nt; F3 → B3 ≤ 300 nt
- core (F1c–B1c): minimaal PAM + langste protospacer + 2 nt

Tm is nearest-neighbour met de SantaLucia (1998) unified parameters en de
entropie-gebaseerde zoutcorrectie; getest tegen Biopython `Tm_NN`
(`DNA_NN3`, `saltcorr=5`) en gelijk tot < 0,01 °C bij identieke condities.
Standaard: 250 nM oligo, 50 mM Na⁺. Met `--mg` reken je Mg²⁺ mee via
`[Na⁺]eq = [Na⁺] + 120·√([Mg²⁺] − [dNTP])`.

Lukt het met de standaardeisen niet (AT- of GC-rijk target), dan worden de
eisen in stappen verruimd en wordt op stderr gemeld wát er is losgelaten.
Uitschakelen met `--no-relax`.

## Reactietemperatuur

De Tm-vensters hierboven zijn de Primer Explorer-waarden en horen bij een LAMP
van 65 °C. Draai je kouder of warmer, dan schuift het hele stelsel even hard
mee: `--reaction-temp 60` trekt alle vier de vensters 5 °C omlaag. Dat is
relevant zodra je Cas12b in één pot met de LAMP wil draaien, want die enzymen
houden het boven ~60 °C niet.

```bash
python3 -m lampcrispr target.fasta --enzyme aapcas12b --reaction-temp 60
```

Het programma waarschuwt als het gekozen enzym de ingestelde temperatuur niet
aankan, of helemaal niet thermostabiel is (Cas12a, Cas9 — dan hoort er een
twee-staps protocol bij: eerst LAMP, daarna de Cas-reactie).

Let op bij de condities: de gangbare Tm-vensters zijn zonder Mg²⁺ gedefinieerd.
Zet je `--mg 8`, dan stijgt elke Tm met ongeveer 8 à 10 °C en moet je de
vensters navenant verhogen, anders keurt het programma alles af.

## De crRNA-plek: drie opties, op voorkeur gesorteerd

**1. In de core, tussen F1c en B1c (standaard, aanbevolen).**
Dit stuk zit in elk LAMP-amplicon en wordt door geen enkele primer bezet,
dus **LF én LB blijven beide bruikbaar**. Daarom forceert het programma de
core-regio standaard groot genoeg voor PAM + protospacer (bij `NTTN` en een
spacer van 23 nt: ≥ 29 nt). Zonder die eis ontwerpt een designer prachtige
sets met een core van 19 nt, waar het crRNA simpelweg niet in past.

**2. In de loopF- of loopB-regio.** Dan moet die ene loop-primer weg. Het
rapport noemt dat expliciet (`! conflict: laat primer LF weg`). Alleen
relevant als de core geen bruikbare PAM heeft; `--no-core-pref` zet de
core-eis uit en laat dit toe.

**3. Geen PAM te vinden?** Zie de notities hieronder — met `NTTN` is dat
zeldzaam.

Hoe permissief `NTTN` is: alleen posities 2 en 3 staan vast, dus ongeveer
1 op de 16 posities per streng is een PAM, ofwel ~12 % over beide strengen.
In een core van 30 nt zitten er daarom meestal meerdere. Het rapport toont
de vijf beste, één per PAM-positie.

Scores voor crRNA-kandidaten belonen GC rond 50 %, straffen `TTTT` in de
spacer en homopolymeren, en geven een bonus aan `TTTN`-achtige PAM's — die
zijn voor Cas12a het sterkst, ook binnen het ruimere `NTTN`.

## Andere enzymen

| preset | PAM | spacer | scaffold | thermostabiel |
|--------|-----|--------|----------|---------------|
| `aapcas12b` | TTN | 20 | 91 nt | tot ~60 °C |
| `aaccas12b` | TTN | 20 | 91 nt | tot ~60 °C |
| `bthcas12b` | ATTN | 19–20 | — | tot ~60 °C |
| `lbcas12a` | TTTV | 20–23 | 21 nt | nee |
| `ascas12a` | TTTV | 20–23 | 20 nt | nee |
| `cas12a-nttn` | NTTN | 20–23 | 21 nt | nee |
| `cas12a-tttv` | TTTV | 20–23 | 21 nt | nee |
| `spcas9` | NGG (3') | 20 | — | nee |

Het standaardenzym is `aapcas12b`. De webversie toont alleen de eerste vijf;
de rest blijft via `--enzyme` beschikbaar in de Python-versie.

### Scaffolds

Het scaffold is het constante deel dat 5' van de spacer komt; samen vormen ze
het crRNA dat je bestelt.

- **Cas12b** (`aapcas12b`, `aaccas12b`): 91 nt, gevolgd door een spacer van
  20 nt, dus een sgRNA van 111 nt. Letterlijk overgenomen uit de Materials and
  Methods van de STOPCovid-publicatie (Joung et al., [PMC7273289][stop]),
  waar het staat als "AapCas12b Guide RNA targeting SARS-CoV-2 N gene". Het is
  het AacCas12b-scaffold: de auteurs vonden dat dat beter werkte dan het
  eerder gepubliceerde AapCas12b-scaffold.
- **Cas12a**: de gangbare mature direct repeat, 21 nt voor LbCas12a
  (`UAAUUUCUACUAAGUGUAGAU`) en 20 nt voor AsCas12a
  (`UAAUUUCUACUCUUGUAGAU`).
- **BthCas12b**: niet ingevuld. Het scaffold staat alleen in de supplementaire
  data van Teng et al. (2019) en is hier niet geverifieerd; vul het zelf in.

In de webversie is het scaffold een bewerkbaar veld, zodat je het scaffold van
je eigen leverancier kunt gebruiken. Controleer het hoe dan ook tegen hun
protocol voordat je bestelt.

[stop]: https://pmc.ncbi.nlm.nih.gov/articles/PMC7273289/

```bash
--enzyme aapcas12b --reaction-temp 60        # standaard
--pam TTN --pam-side 5 --spacer-len 20,20    # alles los instelbaar
```

**Over Cas12b.** AapCas12b (*Alicyclobacillus acidiphilus*) is het enzym uit
STOPCovid en is gemaakt voor one-pot RT-LAMP. De PAM is 5'-TTN, ruimer dan de
TTTV van Cas12a, dus je vindt vrijwel altijd een plek in de core. De
activiteit valt weg boven ongeveer 60 °C, dus zet de reactietemperatuur
daaronder als je one-pot wil werken.

PAM-motieven in IUPAC. `--pam-side 5` = PAM links van de protospacer
(Cas12a), `--pam-side 3` = rechts (Cas9).

## De webversie draaien

De map `docs/` is een statische site: geen build, geen server nodig. Lokaal
bekijken kan niet met een dubbelklik op `index.html`, want de browser weigert
dan de Web Worker te laden. Start er een piepkleine server voor:

```bash
python3 -m http.server -d docs 8000
```

Daarna open je http://localhost:8000 in je browser.

Op GitHub wordt dezelfde map door GitHub Pages geserveerd, ingesteld op
Settings → Pages → Source "Deploy from a branch" → branch `main`, map
`/docs`. Het bestand `docs/.nojekyll` zorgt dat Pages de bestanden
ongemoeid doorgeeft in plaats van ze door Jekyll te halen.

## Wat dit programma níét doet

Belangrijk voordat je oligo's bestelt:

- **Geen specificiteitscheck.** Er wordt niet tegen een genoom of database
  geBLAST. Controleer F3/B3/FIP/BIP en het crRNA zelf op off-targets.
- **Geen volwaardige dimer- en hairpinanalyse.** Er zit alleen een ruwe
  zelf-complementariteitsstraf in, geen primer-dimeervoorspelling tussen de
  zes oligo's onderling. Haal de set door een dimerchecker.
- **Geen secundaire-structuurvoorspelling van het target** (bijvoorbeeld
  mfold/RNAfold op de loopregio's).
- **Geen Tm voor de FIP/BIP als geheel** — alleen voor de losse delen, zoals
  Primer Explorer dat ook doet.
- **Niet nat gevalideerd.** Dit is een designhulpmiddel, geen garantie.

## Twee dingen om bij punt 3 te overwegen

1. **Cas12a heeft voor enkelstrengs DNA geen PAM nodig.** De PAM-eis geldt
   voor dsDNA-targets. LAMP-producten hebben enkelstrengs loops in de
   dumbbell-structuren, en er is literatuur over Cas12a-detectie die daar
   gebruik van maakt. Blijft de core zonder PAM, dan is een loop-target een
   optie — maar dat vraagt wetlab-validatie, en de code houdt daarom de
   PAM-eis aan tenzij je die met `--pam N` zelf uitzet.
2. **Je kunt een PAM introduceren via een primer.** Omdat FIP/BIP en de
   loop-primers in het amplicon worden ingebouwd, kun je in het 5'-deel een
   gemismatchte PAM meenemen ("synthetische PAM"). Dat is een bekende truc
   bij Cas9-gebaseerde detectie en maakt je onafhankelijk van wat het target
   aan PAM's biedt. Nu nog niet geïmplementeerd; zeg het als je het wil.

## Opties

`python3 -m lampcrispr --help` geeft alles. De belangrijkste:

| optie | betekenis |
|-------|-----------|
| `--top N` | aantal sets (standaard 3) |
| `--json` | machineleesbare uitvoer, coördinaten 1-based |
| `--enzyme`, `--pam`, `--pam-side`, `--spacer-len` | CRISPR-instellingen |
| `--reaction-temp` | LAMP-temperatuur in °C (standaard 65); schuift de Tm-vensters mee |
| `--no-core-pref` | crRNA mag ook in een loop-regio, core niet vergroten |
| `--no-loops` | crRNA alléén in de core |
| `--allow-no-crrna` | ook sets zonder crRNA-plek tonen |
| `--want-loops 0/1/2` | hoeveel loop-primers je wil (standaard 2) |
| `--core MIN,MAX`, `--amplicon MIN,MAX` | afstanden overschrijven |
| `--tm-inner/--tm-mid/--tm-outer`, `--gc` | vensters overschrijven |
| `--na`, `--mg`, `--dnac` | condities voor de Tm-berekening |
| `--scaffold` | crRNA-handle voor de spacer (`none` om te verbergen) |

## Structuur

```
lampcrispr/thermo.py    nearest-neighbour Tm, GC, 3'-eind dG, revcomp
lampcrispr/design.py    primerkandidaten, halve sets, complete LAMP-sets
lampcrispr/crispr.py    IUPAC-PAM-zoeker, enzympresets, regio-annotatie
lampcrispr/pipeline.py  koppelt beide, herrangschikt, verruimt eisen
lampcrispr/report.py    tekstrapport met kaartje, en JSON
lampcrispr/cli.py       command line
tests/test_design.py    controles op orientaties, coordinaten en PAM's
docs/index.html         webversie (zelfde criteria, in de browser)
docs/engine.js          JS-port van het algoritme
docs/worker.js          draait het rekenwerk buiten de UI-thread
build_single.py         bouwt lampcrispr_single.py uit de losse modules
```

De webversie rekent met een JS-port van exact dezelfde logica. Die wordt
tegen de Python-versie aan gehouden op twaalf scenario's (presets, Mg²⁺,
verschoven reactietemperatuur, AT-rijk target); alle uitkomsten zijn
identiek tot op de laatste decimaal.
