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

### Hoe de sets gerangschikt worden

**Eerst LAMP, dan pas het crRNA.** De zoeker maakt eerst de beste LAMP-sets op
puur LAMP-criteria. Daarna wordt per set gekeken waar een crRNA past. Sets
zonder bruikbare plek vallen af — maar het crRNA bepaalt niet welke set beter
is. Het filtert, het rangschikt niet.

Dat was eerder andersom, met gevolgen die je op een target niet ziet. Gemeten
op een fragment van 1116 nt: de crRNA-term bewoog ongeveer 5,5 punt en de
amplicon-term 2,7, terwijl de **volledige** spreiding in LAMP-kwaliteit over
alle 1500 kandidaten 0,97 punt was. De set werd daarmee vrijwel volledig door
het crRNA gekozen.

**De score telt afwijkingen van de gepubliceerde praktijk.** Elk criterium
heeft een vrije band — p25 tot p75 van 41 gepubliceerde sets — waarbinnen het
niets kost. Op de rand van de praktijk (p5 of p95) kost het ongeveer één punt,
daarbuiten loopt het in hetzelfde tempo door:

```
straf = 0                                 binnen [p25, p75]
      = gewicht * afstand / (p25 - p5)    eronder
      = gewicht * afstand / (p95 - p75)   erboven
```

Een score van 0 betekent dus: elk criterium binnen de band. Ter vergelijking,
de 41 gepubliceerde sets scoren op deze schaal zelf mediaan 4,7 (p25 3,5,
p75 7,6) — zie `validation/score_published.py`. Wat meedoet: Tm, lengte en GC
per primer, F2→F1c, de gaten naar F3/B3, de lusruimte, amplicon, F3–B3, core,
dimeren en haarspelden. Gemiddeld over de gepubliceerde sets draagt geen
enkele term meer dan 1,5 punt bij, dus geen enkel criterium domineert.

De banden komen uit een meting, niet uit een vuistregel.
`validation/calibrate.py` rekent ze opnieuw uit en meldt het zodra de waarden
in `Settings` ervan afwijken.

**De score is uitgesplitst.** Per set laat `score_terms()` zien welke termen
hem opmaken — in de webversie achter de (i) naast het getal, in het
tekstrapport onder *waar de LAMP-score vandaan komt*, en in de JSON als
`score_terms`. Die uitsplitsing wordt opnieuw uitgerekend in plaats van
onthouden, zodat ze niet uit de pas kan lopen met de zoeker; een test bewaakt
dat de som exact de score is. Op de demo bestaat de score van de tophit bij
`core`-plaatsing voor 100 % uit één term: de core van 25 nt. Alle andere
criteria vallen binnen de band.

**Geen voorkeur voor het midden van een venster.** Een eerdere versie mikte
per primer op het venstermidden met een straf van 1,0 per graad. Omdat de hele
LAMP-bandbreedte 0,97 punt was, maakte dat een Tm-verschil van 0,1 °C
belangrijker dan alle andere criteria samen: de tophits raakten het midden tot
op 0,1 °C en alles daarbuiten was onbereikbaar. Vijf kandidaten uit de
NEB-ontwerptool haalden op dat moment alle harde filters van dit programma,
maar scoorden 12 tot 18 strafpunten en kwamen daardoor nooit in de lijst.
Niets in de literatuur zegt dat het midden van een venster beter is dan de
rand.

### Criteria

Standaardwaarden, grotendeels de Primer Explorer / Eiken-conventies:

- Tm F1c/B1c 54–64 °C, F2/B2 en F3/B3 50–60 °C, LF/LB 53–62 °C — geijkt op
  41 gepubliceerde sets bij 50 mM Na⁺ zonder Mg²⁺ (zie `validation/`); ze
  horen bij een LAMP van 65 °C, zie Reactietemperatuur hieronder
- lengte 18–25 nt (loop-primers 18–26). De bovengrens volgt de praktijk:
  23 % van de 302 gepubliceerde primers is langer dan 22 nt (F1c 14/41,
  LB 12/29), want op een AT-rijk target haal je het Tm-venster met 22 nt niet.
  De ondergrens van 18 is er voor de
  specificiteit: een 16-mer komt in een humaan genoom naar verwachting ~1,4
  keer voor (4¹⁶ = 4,3·10⁹ tegen 6,2·10⁹ posities op beide strengen), een
  18-mer 0,09 keer. In een bacterieel genoom maakt dat niet uit, in een monster
  met humane achtergrond wel. 6 % van de 302 gepubliceerde primers is korter
  dan 18 nt, dus we zijn hier iets strenger dan de praktijk.
- GC 30–70 %, geen homopolymeer langer dan 4 nt
- 3'-eind dG37 (laatste 5 nt) ≤ −4,0 kcal/mol, dezelfde drempel als Primer
  Explorer en de NEB-tool, **maar alleen op de primers waarvan het 3'-eind ook
  echt verlengd wordt**: F3/B3, F2/B2 en LF/LB. Bij F1c/B1c ligt dat eind in
  FIP/BIP midden in het molecuul en gebeurt er nooit iets mee. De eis daar wél
  opleggen was de grootste bron van botsingen met de gepubliceerde praktijk:
  6 van de 41 sets, tegen 1 set op de einden die wel verlengd worden.
- 5'-eind dG37 van **F1c/B1c** ≤ −4,0 kcal/mol — dat eind vormt in FIP/BIP de
  lus, dus daar telt stabiliteit. Op 82 gepubliceerde F1c/B1c-primers haalt
  100 % die drempel en blijven alle 41 sets overeind.
- F2 → F1c: 55–90 nt op onze meetlat (`F1.end − F2.start`). **Let op de
  eenheid**: de vaak geciteerde norm van 40–60 nt is gemeten van 5'-eind tot
  5'-eind, en daar houden de gepubliceerde sets zich netjes aan (p5 40,
  mediaan 45, p95 60). Wij rekenen tot het verre eind van F1c, dus daar komt de
  lengte van F1c bij — hetzelfde criterium, andere meetlat. Op onze meetlat is
  gepubliceerd p5–p95 59–85. De uitvoer laat per set beide getallen zien.
- gat F3 → F2: 0–60 nt
- F2 → B2 (amplicon): 120–200 nt; F3 → B3 ≤ 300 nt
- core (F1c–B1c): minimaal PAM + **kortste** protospacer + 2 nt, en elk nt
  daarboven kost 0,15 strafpunt — zie Plaatsing hieronder

Tm is nearest-neighbour met de SantaLucia (1998) unified parameters en de
entropie-gebaseerde zoutcorrectie; getest tegen Biopython `Tm_NN`
(`DNA_NN3`, `saltcorr=5`) en gelijk tot < 0,01 °C bij identieke condities.
Standaard: 250 nM oligo, 50 mM Na⁺. Met `--mg` reken je Mg²⁺ mee via
`[Na⁺]eq = [Na⁺] + 120·√([Mg²⁺] − [dNTP])`.

**De Tm-vensters schuiven mee met de condities.** Ze zijn geijkt bij 250 nM,
50 mM Na⁺, geen Mg²⁺. Verander je Na⁺, Mg²⁺, dNTP of de oligoconcentratie, dan
verschuift de hele Tm-schaal — met 8 mM Mg²⁺ ruim 10 °C — en schuiven de
vensters even hard mee, gemeten aan een representatieve 22-mer van 50 % GC
(`REF_OLIGO` in `design.py`). Zo komen er bij elke conditie dezelfde primers
uit en staan er wél Tm-waarden die bij de reactie horen. Zonder die koppeling
koos de zoeker bij 8 mM Mg²⁺ stilletjes 10 °C zwakkere primers: de beste set
zakte van Tm 55–59 naar 45–52 op de ijkschaal, zonder enige foutmelding.
Die vuistregel voor Mg²⁺ is overigens geijkt bij enkele mM; bij 8 mM wordt hij
ver doorgetrokken, dus lees die +10 °C als een ruwe bovengrens.

Lukt het met de standaardeisen niet (AT- of GC-rijk target), dan worden de
eisen in stappen verruimd en wordt op stderr gemeld wát er is losgelaten.
Uitschakelen met `--no-relax`.

## Wat we uit de NEB technical note (2025) hebben overgenomen

*LAMP Primer Design using the NEB LAMP Primer Design Tool: Critical
Considerations for Assay Robustness, Speed and Sensitivity* — Colosimo, Tanner
en Patton. Dit is de enige bron met **eigen metingen** aan speed (tijd tot
detectie) en sensitiviteit, en waar die botsen met onze p25–p75 over
gepubliceerde sets, wint de meting: de praktijk zegt wat mensen doen, NEB wat
sneller is.

| NEB-specificatie | bij ons |
|---|---|
| F2–B2 **120–160 bp**; daarboven tot 8 min trager en minder gevoelig (fig. 4, 5) | **overgenomen** — `band_amplicon` was 145–164 uit de praktijk |
| Loop-primer Tm **64–66 °C**, sneller en gevoeliger dan 60–66 (fig. 6, 7) | **overgenomen** — de praktijk zet ze lager; zie hieronder |
| ΔG van de einden ≤ −4 kcal/mol over de **laatste 6 nt** | **overgenomen** — we rekenden over 5 |
| Hoogstens **3 G's of C's achter elkaar** aan het 3'-eind | **overgenomen** als strafterm (5 % van de gepubliceerde primers overtreedt het) |
| F2–F3 gat: tool-standaard **0–60**, tekst noemt 40–60 optimum | **band uitgezet binnen 0–60** — zie hieronder |
| Tm F1c/B1c 64–66, F2/B2 en F3/B3 59–61, bij 50 mM Na⁺ en 8 mM Mg²⁺ | zat er al in, als ladder plus absolute banden |
| Concentraties 1,6 / 0,4 / 0,2 µM (8 : 2 : 1) | zat er al in, sinds de Tm per rol gerekend wordt |
| Lengte 18–22 nt | **niet overgenomen** — 23 % van de 302 gepubliceerde primers is langer; onze band is 18–23 afhankelijk van de rol |
| GC 40–60 % | **deels** — onze band is 42–57, maar het harde venster blijft 30–70 omdat de praktijk daar p5 33 heeft |
| Hairpins met 3'-complementariteit zijn het gevaarlijke type (fig. 8–10) | **nog niet** — we wegen de sterkste haarspeld, niet waar hij zit |
| Aantal structuren onder −3 en −4 kcal/mol bij 65 °C onderscheidt goede van slechte sets (fig. 10) | **nog niet** — we tellen de last per paar, niet het aantal |
| PAGE/HPLC voor FIP en BIP | labadvies, geen ontwerpparameter |

### Twee plekken waar de bronnen elkaar tegenspreken

**Loop-primer Tm.** NEB meet dat 64–66 °C sneller is dan 60–66 — op één van
hun genen 8,8 tegen 13,8 minuten — en gevoeliger. Dat is dezelfde Tm als
F1c/B1c. Onze 41 gepubliceerde sets zetten loop-primers juist *onder* de
binnenste primers (LF mediaan 2,3 °C onder F1c). Hier wint de meting: de
loop-band is nu de inner-band min 1,78 °C, het verschil dat volgt uit 0,4 µM
tegen 1,6 µM.

**Het gat F3→F2.** NEB's tool-standaard is 0–60, maar hun tekst noemt 40–60 het
optimum — zonder figuur, anders dan bij F2–B2. De gepubliceerde praktijk zit op
mediaan 3 nt (p95 19). Een band op p25–p75 zou een gat van 40 met twee
strafpunten belasten terwijl NEB dat optimaal noemt. Zolang geen meting dat
beslecht, sturen we binnen 0–60 niet meer.

## Waarom F1c en B1c de hoogste Tm hebben

Niet om ze later te laten binden — ze binden het target helemaal niet.

In FIP (= F1c + F2) is alleen **F2** de primer: die hybridiseert met het
template en wordt verlengd. **F1c is een 5'-staart** met dezelfde sense als de
F1c-regio op het template, dus daar kán hij niet aan paren. Hij hangt er los
bij tot er verderop een F1-sequentie gemaakt is waar hij wél mee kan paren —
op dezelfde streng. Die intramoleculaire F1c:F1-duplex is de **steel van de
dumbbell**, en die moet bij 65 °C dichtblijven, want het 3'-eind in die steel
is wat de cyclische amplificatie start. Een steel die bij 65 °C openstaat
geeft geen dumbbell en dus geen reactie.

Vandaar de hoge Tm. Gemeten over de 41 gepubliceerde sets, in 1× Isothermal
Amplification Buffer (60 mM mono, 8 mM Mg²⁺, 1,4 mM dNTP), elke primer op zijn
eigen werkconcentratie:

| | mediane Tm | t.o.v. 65 °C | boven 65 °C |
|---|---|---|---|
| F1c | 71,4 | **+6,4** | 41/41 |
| B1c | 71,6 | **+6,6** | 41/41 |
| F2 | 67,7 | +2,7 | 36/41 |
| B2 | 67,8 | +2,8 | 34/41 |
| LF / LB | 68,7 | +3,7 | — |
| F3 | 64,5 | **−0,5** | — |
| B3 | 64,7 | **−0,3** | — |

**Alle 82** F1c/B1c-primers liggen boven de reactietemperatuur, zonder
uitzondering. F3 en B3 liggen er precies op of net eronder.

De gedachte "die moeten niet meteen binden" bestaat wel in LAMP, maar hij gaat
over **F3/B3 tegenover FIP/BIP**: F3 mag pas verdringen als FIP al geprimed
heeft. Dat wordt geregeld door de concentratie (0,2 tegen 1,6 µM, een factor 8)
en ondersteund door die lagere Tm — zie hieronder.

### Elke primer op zijn eigen concentratie

Dit was de grootste fout in de hele Tm-behandeling, en hij zat er vanaf het
begin in: elke primer werd op 250 nM gerekend. In de reactie zitten ze er niet
in gelijke hoeveelheden in. De standaard van NEB en Eiken is **8 : 2 : 1** —
FIP/BIP 1,6 µM, LF/LB 0,4 µM, F3/B3 0,2 µM — omdat ze verschillend werk doen:
FIP/BIP drijven elke ronde, loop-primers versnellen, F3/B3 verdringen alleen
bij de start.

Die factor 8 verschuift de Tm met enkele graden, en niet voor iedereen even
veel. Over de 41 gepubliceerde sets, mediaan:

| rol | conc. | Tm op 250 nM | Tm op werkconc. | verschil |
|---|---|---|---|---|
| F3/B3 | 0,2 µM | 55,1 | 54,8 | −0,3 |
| F2/B2 | 1,6 µM | 54,9 | **57,6** | **+2,7** |
| LF/LB | 0,4 µM | 57,6 | 58,3 | +0,7 |
| F1c/B1c | 1,6 µM | 58,6 | **61,1** | **+2,5** |

En dus de ladder zelf:

| | inner − mid | **inner − outer** | loop − mid |
|---|---|---|---|
| op 250 nM voor iedereen | +3,7 | **+3,5** | +2,7 |
| op de werkconcentraties | +3,5 | **+6,3** | +0,7 |

Op een gemeenschappelijke concentratie rekenen maakte de afstand tussen F3/B3
en FIP/BIP dus bijna **3 °C vlakker dan hij is**. Alle vensters en banden zijn
nu op de werkconcentratie per rol geijkt, en elke Tm die de tool toont is de
Tm in de buis. `CONC_FACTOR` in `design.py` legt de verhouding vast; het veld
*Basisconcentratie* in de webversie schaalt alle vier tegelijk.

### De ladder zit in de score, niet alleen in de vensters

Dit was een echt gat. De Tm-banden zijn **absoluut** — inner 57,0–61,1,
mid 53,2–57,3 bij de ijkconditie — en binnen een band is elke plek even goed.
Een set met F1c op 57,0 en F2 op 57,3 scoorde dus even goed als een met F1c 60
en F2 54, terwijl niemand het eerste publiceert. En omdat er veel meer
combinaties rond de overlap liggen dan erbuiten, dreef de zoeker daarheen: de
getoonde sets hadden een sprong van +0,7 tot +1,7 °C, tegen een gepubliceerde
mediaan van +2,7 (kleinste van de twee kanten).

Daarom staat de **sprong zelf** nu in de score, geijkt zoals al het andere:

| | p5 | p25 | mediaan | p75 | ≤ 0 |
|---|---|---|---|---|---|
| Tm(F1c) − Tm(F2) | −0,5 | **2,5** | 3,7 | 4,8 | 3/41 (7 %) |
| Tm(B1c) − Tm(B2) | +0,2 | **2,2** | 4,4 | 5,4 | 1/41 (2 %) |

De band loopt van p25 tot **open**: kleiner wordt gestraft, groter niet. Een
grotere sprong is niet aantoonbaar slechter, en hoe hoog F1c mag worden
begrenst `band_tm_inner` al.

Hetzelfde geldt voor de andere sporten van de ladder. De drie relaties met een
duidelijk patroon staan nu in de score:

| | p25 | hoe vaak > 0 |
|---|---|---|
| Tm(F1c) − Tm(F3) | **+6,2** | **41/41** |
| Tm(B1c) − Tm(B3) | **+5,8** | **40/41** |
| Tm(F1c) − Tm(F2) | +1,8 | 38/41 |
| Tm(B1c) − Tm(B2) | +1,8 | 40/41 |
| Tm(LF/LB) t.o.v. F2/B2 | −1,8 / −0,6 | — |

Inner boven outer is de sterkste relatie in de hele dataset: **41 van de 41**
sets doen dat. De absolute vensters dwingen het niet af, want die overlappen.

Dat is ook de architectuur: de **absolute** vensters blijven ruim, want de
gepubliceerde bereiken overlappen echt (mid loopt tot 64,9 en inner begint bij
56,7). De **relatieve** termen doen het werk. Vensters versmallen zou
gepubliceerde sets afkeuren; de ladder afdwingen doet dat niet.

**En de loop-primers tellen nu mee.** Hun Tm, lengte en GC deden dat niet —
alleen of ze er waren. Daardoor kostte een LB van 53,7 °C onder een B2 van
55,3 niets, terwijl maar 7 % van de gepubliceerde sets dat doet.

Wat dat doet met de uitkomst, op twee targets:

| | kleinste sprong, getoonde sets |
|---|---|
| zonder deze band | +0,7 tot +1,7 °C |
| met deze band | **+2,4 tot +4,4 °C** |
| gepubliceerd (p25 / mediaan) | +1,1 / +2,7 |

En het kost bijna niets: de score van de tophit ging op de demo van 1,28 naar
1,22 en op MalK van 1,28 naar 0,90. De zoeker vond dus sets die óók op alle
andere criteria even goed of beter waren — hij had geen reden om ze te
verkiezen.

### De voorkant en de achterkant horen op elkaar te lijken

Dit is dezelfde blinde vlek nog een keer, en hij kwam pas boven water toen
iemand naar een uitkomst keek: een set met F1c op 59,4 °C en B1c op 63,2 °C.
Allebei binnen de inner-band, dus nul strafpunten — terwijl ze 3,8 °C uit
elkaar liggen.

NEB zegt het expliciet: *"the Tm of core LAMP primer pairs such as F2/B2,
F1c/B1c, and F3/B3 should be closely related"*. Gemeten over 41 gepubliceerde
sets, het absolute verschil binnen een paar:

| | mediaan | p75 | p95 | max |
|---|---|---|---|---|
| Tm F1c vs B1c | **1,2** | 1,8 | 3,1 | 5,9 |
| Tm F2 vs B2 | **1,4** | 2,7 | 4,0 | 7,8 |
| Tm F3 vs B3 | **0,8** | 1,2 | 2,4 | 10,9 |
| Tm LF vs LB | **0,8** | 1,7 | 3,7 | 3,8 |

Die 3,8 °C tussen F1c en B1c zat in de slechtste 2 %: **1 van de 41**
gepubliceerde sets ligt even ver of verder uit elkaar. De symmetrie zit nu in
de score, met een band van 0 tot p75 en de rand op p95. Omdat het een verschil
tussen de twee halve sets is, wordt hij pas bij het combineren gerekend.

Effect op de demo: F1c en B1c liggen nu 0,1 tot 1,7 °C uit elkaar in plaats
van 3,8.

**En het GC-verschil?** Dat was in diezelfde set 11 procentpunt, en dat is
*wel* normaal: 7 van de 41 gepubliceerde sets (17 %) heeft een even groot of
groter verschil tussen F1c en B1c, met een mediaan van 4,2 en een maximum van
17,0. Er is dus geen reden om daar apart op te sturen, en GC hangt toch al
grotendeels aan de Tm vast.

### Waar liggen LF en LB in die ladder?

Hier wijken de richtlijn en de praktijk van elkaar af, en volgen we de meting.
NEB en Eiken geven voor LF/LB dezelfde 64–66 °C als voor F1c/B1c. De 41
gepubliceerde sets doen dat niet:

| | p25 | mediaan | p75 |
|---|---|---|---|
| Tm(LF) − Tm(F2) | +0,2 | **+1,5** | +5,0 |
| Tm(LF) − Tm(F1c) | −3,8 | **−2,3** | +0,8 |
| Tm(LB) − Tm(B2) | +1,6 | **+3,0** | +4,4 |
| Tm(LB) − Tm(B1c) | −2,5 | **−0,7** | +0,2 |

Loop-primers liggen dus **tussen** de middelste en de binnenste primers in, niet
gelijk met de binnenste. Onze `band_tm_loop` (56,3–59,1) zit daar precies
tussen `band_tm_mid` (53,2–57,3) en `band_tm_inner` (57,0–61,1), dus de meting
en de tool komen overeen. Wie liever de richtlijn volgt, zet `band_tm_loop`
gelijk aan `band_tm_inner`.

## F3 en B3: wat ze doen, en wat dat voor het ontwerp betekent

F3 en B3 zijn **verdringingsprimers**. Ze binden buiten F2/B2 en hun verlenging
duwt de streng los die FIP/BIP gemaakt heeft, zodat die kan opvouwen tot de
dumbbell. Daarna doen ze niets meer: de exponentiële fase draait volledig op
FIP/BIP en de loop-primers. Vandaar ook dat ze op 0,2 µM gaan tegen 1,6 µM voor
FIP/BIP — een factor 8.

Dat heeft drie gevolgen voor het ontwerp:

1. **Ze bepalen de lag, niet of het werkt.** Een matige F3 stelt de start uit;
   hij maakt de reactie niet kapot. Het plateau en de exponentiële snelheid
   staan er los van.
2. **Hun specificiteit weegt relatief zwaar.** F3/B3 maken de eerste kopie van
   het echte template. Binden ze ergens anders, dan begin je op de verkeerde
   plek.
3. **De klassieke vuistregel "F3 kouder dan F2" is zwakker dan hij klinkt.**
   Gemeten over de 41 gepubliceerde sets, per set:

   | | p5 | p25 | mediaan | p75 | p95 | negatief |
   |---|---|---|---|---|---|---|
   | Tm(F3) − Tm(F2) | −3,9 | −1,8 | **−0,9** | −0,0 | +1,5 | 31/41 (75 %) |
   | Tm(B3) − Tm(B2) | −2,7 | −0,9 | **−0,1** | +0,9 | +1,3 | 21/41 (51 %) |
   | Tm(F3) − Tm(F1c) | −5,9 | −5,4 | **−5,1** | −3,7 | −1,0 | 41/41 (100 %) |

   Aan de F-kant is er een lichte neiging, aan de B-kant helemaal niets. Wat
   er wél staat als een huis is dat F3/B3 ruim onder F1c/B1c liggen — en dat
   zit al in de aparte Tm-banden (outer 52,7–56,7 tegen inner 57,0–61,1). De
   volgorde waarin FIP en F3 aanhechten wordt in de praktijk door die factor 8
   in concentratie geregeld, niet door 0,9 °C.

**Wat daaruit volgt voor de zoeker.** Er is geen onderbouwde reden om F3/B3
anders te kiezen dan: betrouwbaar annealen (de Tm-band), een schoon en
verlengbaar 3'-eind (de dG-eis), een kort gat naar F2/B2 (`band_gap_f/b`), een
kort F3–B3 (`band_f3b3`) en niet plakken aan FIP/BIP (de dimeerterm). Er is
geen relatieve regel om te coderen.

Praktisch kiest de zoeker **één F3 per F2-positie** vooraf — op de demo
mediaan één uit 249 kandidaten. Dat kan omdat F3 maar van twee dingen afhangt
die op dat moment bekend zijn: zijn eigen kwaliteit en het gat. De twee andere
termen waar F3 in voorkomt (F3–B3 lengte en dimeren) zijn set-criteria en
kunnen de keuze dus niet beïnvloeden. Dat is een bewuste beperking: omdat
F3/B3 alleen de lag bepalen, is de winst van volledige concurrentie klein
tegenover de rekentijd die het kost.

Wat er wél fout was en nu gerepareerd is: die voorselectie woog het gat met een
eigen regel (0,02 per nt boven 20 nt) terwijl de setscore er `band_gap_f`
overheen legde. Twee regels voor hetzelfde gat. Op de demo koos dat bij **67 %
van de F2-ankers een andere F3**, mediaan 0,50 strafpunt slechter gemeten op de
band zelf. Nu telt het gat één keer, met de geijkte band.

## Welke sets krijg je te zien?

De beste, op volgorde van score — ook als ze allemaal in dezelfde regio
liggen. `min_separation` staat op 0.

Dat was eerder 40 nt: sets moesten minstens zo ver verschoven liggen om als
eigen optie te tellen. Dat gaf spreiding over het target, maar het kon de
beste regio uit de lijst duwen. Als een regio de beste is, mag hij de lijst
vullen. Bijna-gelijke sets worden sowieso al weggedund door het raster in
`design()` (`dedupe_grid`, 4 nt), dus je krijgt geen varianten die 1 nt
verschoven zijn — maar je krijgt wel drie sets die 3 of 4 nt uit elkaar liggen
als dat de beste drie zijn.

Maar "de beste regio" mag geen drie keer dezelfde set worden. Zonder extra
regel leverde dat precies dat op: drie sets die 3 of 4 nt uit elkaar lagen en
**allemaal hetzelfde crRNA** aanboden — formeel drie keuzes, in de praktijk
één. Daarom dunt de pijplijn uit op het gekozen crRNA: elke getoonde set biedt
een ander crRNA dan de sets erboven. Zijn er te weinig verschillende, dan
wordt aangevuld met de best scorende rest.

Dat is geen rangschikking op crRNA — de volgorde blijft puur de LAMP-score.
Het bepaalt alleen wat als een eigen keuze telt.

Wil je juist spreiding over het target, zet `min_separation` dan hoger.

## Loop-primers

Een loop-primer moet passen in de ruimte tussen F2 en F1c. Bij het oude
venster van 40–68 nt bleef daar na twee primers van ~22 nt te weinig van over,
en ontbrak LF of LB vrijwel altijd. Met het op gepubliceerde sets geijkte
venster van 55–90 nt blijft er vanzelf 20–45 nt loop-ruimte over, precies wat
de gepubliceerde sets laten zien (p5–p95: 20–39 nt aan de F-kant, 21–44 aan de
B-kant), en komen LF en LB er in de regel allebei in.

## Tm-spreiding binnen een set

De richtlijn is dat de primers in één set onderling binnen ongeveer 5 °C
liggen. Daar is geen eis van gemaakt, alleen een melding boven 8 °C (de p95 van
de gepubliceerde sets). Reden: de strafterm trekt elke primer naar het midden
van zijn venster, waardoor de spreiding in de praktijk op ~4 °C uitkomt — al
strakker dan de gepubliceerde mediaan van 5,9 °C. De uitschieters die overblijven
komen vrijwel altijd van een loop-primer uit het ruimere nood-venster, en die
wil je houden: een zwakke LF is beter dan geen LF.

`want_loops` blijft als voorkeur bestaan voor krappere eigen vensters: staat
hij op 2 en lukken beide loop-primers niet, dan krijgt zo'n set een strafpunt.
Bij de standaardinstellingen verandert hij niets meer, en daarom staat hij
niet in de webversie.

## Moet F1c/B1c korter? (onbeslist)

Huang et al. (*eBioMedicine* 2021, [PMC8674011](https://pmc.ncbi.nlm.nih.gov/articles/PMC8674011/))
is het enige directe meetwerk aan dit onderdeel dat we konden vinden, en het
wijst de andere kant op dan waar wij staan. Zij knipten F1c en B1c korter in
zes RT-LAMP-sets op het SARS-CoV-2 N-gen en maten de time-to-threshold:

| serie | F1c-lengtes (nt) → TT (min) |
|---|---|
| N1 | 21 → 40,0 · **18 → 30,5** · 15 → 34,3 · 12 → 36,9 |
| N2 | 21 → 23,6 · **16 → 17,9** |
| N3 | 21 → 28,0 · 19 → 28,3 · **17 → 20,3** · 15 → 32,6 |
| N4 | 17 → 18,7 · **15 → 14,7** · 13 → 18,8 · 11 → 22,7 |
| N5 | **16 → 24,0** · 14 → 24,6 · 12 → 33,1 · 10 → 38,3 |
| N6 | **16 → 18,4** · 14 → 24,1 · 12 → 19,6 · 10 → 20,1 |

Het optimum per serie is opvallend consistent: F1c 15, 16, 16, 16, 17, 18 nt.
En de drie series die bij 21 nt begonnen (N1, N2, N3) werden alle drie sneller
door naar 16–18 te gaan, met 9,5, 5,7 en 7,7 minuten winst. Het is dus niet
"korter is beter" maar een optimum rond 15–18 nt dat aan beide kanten wegzakt:
van de 16 verkortingsstappen in de tabel maakten er 5 het sneller, 4 langzamer
en 7 niets uit (t-toets met n = 3 aangenomen; het artikel geeft geen n per
meting en geen p-waarden).

**Waarom we het toch niet overnemen.** Ons F1c/B1c-venster is 18–25 nt bij
Tm 54–64 °C, en 80 van de 82 gepubliceerde F1c/B1c-primers halen dat (98 %).
Een Huang-achtig venster van 15–22 nt bij Tm 45–60 °C haalt er nog 25 van de
82 (30 %) — het zou 70 % van wat aantoonbaar werkt afkeuren. Slechts 2 van de
82 gepubliceerde primers zijn ≤ 18 nt, en de mediaan is 21 nt. Eén studie, één
target, geen replicatie, en een artikel dat zijn eigen Tm-ondergrens van 45 °C
tegenspreekt (Tabel 1 bevat rijen van 35,9 tot 39,4 °C binnen het bereik dat
het aanbeveelt). Dat is te weinig om de standaard op om te gooien.

Hun Tm-schaal is wél dezelfde als de onze: zij rekenen met nearest-neighbour,
en hun 12-mers staan in Tabel 1 op 35,9–39,4 °C, waar onze berekening bij
40–60 % GC op 34,3–41,6 °C uitkomt. De `Tm > 45 °C` die zij noemen is geen
venster maar een vloer, en alle 82 gepubliceerde primers halen die ruim.

**Wil je het zelf proberen,** dan kan dat zonder code aan te passen — maar let
op welke knop het doet. Het lengtevenster verruimen naar 15–22 nt verandert
**niets**: de zoeker kiest dan nog steeds 22 nt, want de Tm-ondergrens van
54 °C is wat korte primers blokkeert. Een F1c van 15–18 nt haalt die 54 °C
alleen bij 60–70 % GC. Je moet dus beide zetten, in **Criteria en condities**:

| veld | waarde |
|---|---|
| Lengtes → F1c / B1c | `15-22` |
| Tm-vensters → F1c / B1c | `45-60` |

Op de demo levert dat F1c 15 nt / Tm 52,1 en B1c 18 nt / Tm 53,0 op, tegen
F1c 21 / Tm 59,0 en B1c 24 / Tm 59,2 bij de standaard. Of dat ook sneller
amplificeert kan deze tool niet weten; dat moet de bank uitwijzen.

## Reactietemperatuur

De Tm-vensters hierboven horen bij een LAMP van 65 °C. Dat is relevant zodra je
Cas12b in één pot met de LAMP wil draaien, want die enzymen houden het boven
~60 °C niet.

**Afkoelen verruimt alleen naar beneden.** De fysische eis is dat primers
*annealen* bij de reactietemperatuur, niet dat ze er precies op smelten: een
primer met een Tm ruim boven de reactie anneal t prima, beter zelfs. Bij
`--reaction-temp 58` zakt daarom alleen de ondergrens mee (F3/B3 wordt 43–60 in
plaats van 50–60) en blijft het optimum op de 65 °C-waarde staan. Zo blijven
primers van normale lengte de voorkeur houden en dient de verruiming alleen als
uitweg bij een lastig target. Boven 65 °C schuift wél alles mee: dan heb je
stabielere primers nodig.

Dat het zo hoort, blijkt uit de praktijk: van de sets waarvan we de
reactietemperatuur konden achterhalen draaien er twee onder de 63 °C (56 en
60 °C), en die hebben een mediane primerlengte van 19 nt bij een mediane Tm van
56,6 °C — tegen 20 nt en 56,9 °C bij de sets op 63–65 °C. Lager draaien gaat in
de literatuur dus niet samen met zwakkere primers.

Eerder schoven beide grenzen even hard mee. Dat had een vervelend gevolg: bij
58 °C was 31 % van de gekozen primers korter dan 18 nt (de beste set had een F3
van 17 nt en loop-primers van 16 nt), omdat een 7 °C lagere Tm alleen te halen
is door korter of AT-rijker te worden — en de strafterm stuurde op het nieuwe
venstermidden en trok dus actief naar de zwakste primers.

**Wat de knop nu doet.** Hij stuurt twee dingen tegelijk:

1. de **Tm-vensters**, zoals hierboven beschreven;
2. **alle ΔG-waarden** — dimeren, haarspelden, eindstabiliteit — die bij de
   reactietemperatuur gerekend worden in plaats van bij 37 °C.

Dat tweede is er pas sinds de ΔG's de temperatuur volgen, en het verandert de
uitkomst wél. Gemeten op het demotarget bij `loop-replace`:

| reactie-T | top-set anders dan bij 65 °C? |
|---|---|
| 55 °C | ja |
| 58 °C | ja |
| 60 °C | ja |
| 63 °C | ja |
| 65 °C | — |
| 67 °C | ja |
| 70 °C | ja |

Tot die wijziging kwam er onder 65 °C letterlijk hetzelfde ontwerp uit: afkoelen
verruimde alleen de ondergrens van het venster en het optimum bleef staan, dus
de volgorde veranderde niet. Die uitleg stond in deze README en in de tool, en
klopt niet meer.

**Waarom de knop blijft.** Afgezien daarvan hangt de enzymkeuze eraan:
AapCas12b, AacCas12b en BthCas12b zijn actief tot ongeveer 60 °C, en de tool
meldt het als je reactie daarboven staat. Zonder de knop is die melding niet op
te lossen — en bij een one-pot LAMP-CRISPR met Cas12b is dat precies de
instelling die je nodig hebt.

**Wat er niet geijkt is.** De 41 gepubliceerde sets draaien vrijwel allemaal op
60–65 °C; van de sets waarvan we de temperatuur konden achterhalen zit er één
onder de 60. Daarbuiten schuiven de vensters en banden wel mee, maar niemand
heeft nagemeten of dat de goede verschuiving is.

```bash
python3 -m lampcrispr target.fasta --enzyme aapcas12b --reaction-temp 60
```

Het programma waarschuwt als het gekozen enzym de ingestelde temperatuur niet
aankan, of helemaal niet thermostabiel is (Cas12a, Cas9 — dan hoort er een
twee-staps protocol bij: eerst LAMP, daarna de Cas-reactie).

De condities mag je vrij zetten: de Tm-vensters schuiven mee (zie hierboven).
Met `--mg 8` lees je Tm's die bij de reactie zelf horen (F3 rond 65 °C in
plaats van 55 °C) zonder dat er andere primers uit komen.

## Waar komt het crRNA? Drie keuzes met elk een prijs

Het crRNA moet ergens in het amplicon passen, en elke plek kost iets anders.
Kies met `--placement`.

### `core` (standaard)

Het crRNA ligt tussen F1c en B1c. Dat stuk wordt door geen enkele primer
bezet, dus **LF en LB blijven allebei bruikbaar**. Het programma dwingt de
core daarvoor af op minstens PAM + langste spacer + 2 nt. Zonder die eis
ontwerpt een designer prachtige sets met een core van 19 nt, waar het crRNA
simpelweg niet in past.

#### Wat de core-plaatsing kost volgens NEB

Dit is de scherpste meetbare prijs van het hele ontwerp. PAM plus protospacer
dwingen de core naar ongeveer 26 nt, en die nt'en zitten **allemaal in het
F2–B2 amplicon**. NEB meet dat een F2–B2 boven 160 bp tot 8 minuten trager is
en minder gevoelig.

Gemeten op twee testtargets, over alle kandidaten die de zoeker overweegt:

| plaatsing | F2–B2 (p5 / mediaan / p95) | binnen NEB's 120–160 |
|---|---|---|
| `core` | 166–168 / 189–190 / 199 | **0 van 519** en **1 van 686** |
| `loop-replace` | 145 / 168–177 / 199 | 23–37 % |

Het theoretisch minimum voor core-plaatsing is 144 nt (F2 18 + lus 23 + F1c 18
+ core 26 + B1c 18 + lus 23 + B2 18), dus het kán, maar in de praktijk komt het
er niet uit. **Het crRNA in de core zetten betekent dus: buiten NEB's
optimale amplicon-lengte.** De score laat dat nu ook zien — op de demo scoort
de beste core-set 3,2 en de beste loop-set 0,6.

Dat is geen reden om de optie weg te halen: LF én LB blijven bruikbaar, en dat
is precies waarom je hem zou kiezen. Maar het is wel de prijs, en die staat nu
in het getal in plaats van erbuiten.

#### Hoe kort moet die core zijn?

Zo kort als je constructie toelaat. Binnen 0–12 nt kost de core niets, op
28 nt kost hij een punt en daarboven loopt dat door — dat zijn p75 en p95 van
de gepubliceerde praktijk. Kies je het crRNA in de core, dan dwingt de vloer je
naar ongeveer 26 nt en kost dat dus ook ongeveer een punt. Dat is geen boete
maar een eerlijke prijs: het is een echte afwijking van wat werkt. Wil je
binnen de praktijk blijven, kies dan `loop-replace`.

Dat de core kort hoort te zijn is zwakker onderbouwd dan je zou willen, dus
hier staat wat er wel en niet is.

De core is **niet de steel van de dumbbell**. In de dumbbell-streng
(5'-B1c-B2-B1-core-F1c-F2c-F1-3') paart B1c met B1 en F1c met F1; die twee
duplexen zijn de stelen, met B2 en F2c als lussen. De core ligt daar als
enkelstrengs verbindingsstuk tussen de twee haarspelden. Huang et al.
(eBioMedicine 2021) zeggen het expliciet: *"the dumbbell structure, in which
F1/F1c (or B1/B1c) and F2 (or B2) form the stem and loop, respectively."*
Een eerdere versie van deze tekst beweerde het tegenovergestelde; dat was
onjuist.

Er is **geen studie die de F1c–B1c afstand tegen amplificatiesnelheid meet**.
De NEB-tool staat er 0–100 nt toe. Wat er wel is:

- **Praktijk.** Over 41 gepubliceerde sets: mediaan 8 nt, p95 28, maximaal 32,
  en 28 van de 41 zitten op ≤ 10 nt. Niemand publiceert een core van 55 nt.
  Dat is deels cirkelredenering — PrimerExplorer zet F1c en B1c van zichzelf
  al dicht op elkaar — maar het is het beste wat er ligt.
- **Amplicon-lengte.** Elke nt core zit in het amplicon en wordt elke ronde
  gekopieerd. Dat effect is echt, maar het is niets bijzonders aan de core en
  het amplicon heeft zijn eigen band (vrij 145–164 bp).

Daarom stuurt `band_core` **puur op die praktijk**: gratis tot 12 nt (p75), één
punt op 28 nt (p95), en daarboven loopt het door. Binnen 0–12 nt stuurt het
niet, want daar is geen lengte aantoonbaar beter dan een andere. Ligt de
kleinst mogelijke core al boven de band — bij `core`-plaatsing is dat zo — dan
betaal je dat punt gewoon, want het is een echte afwijking.

Zonder die band komt de tophit op een core van 48–60 nt, buiten alles wat
gepubliceerd is. Eerdere versies hebben hier twee keer de verkeerde kant
gekozen: eerst strafte de core helemaal niet (hij woog alleen via een
amplicon-term van 0,01/nt mee en verloor altijd van de crRNA-bonus van
0,35 × score), daarna strafte hij vanaf de **vloer**, wat de tophit op de
kleinst mogelijke core duwde en op de demo drie van de vier crRNA-plekken
kostte. De band lost beide op zonder een drempel te kiezen die nergens op
berust.

Prijs die blijft staan: F1c en B1c worden hoe dan ook uit elkaar geduwd, dus
het amplicon wordt groter dan bij een LAMP zonder crRNA in de core.

### `loop-replace`

Het crRNA ligt in een loop-regio, over LF of LB heen. **Die ene loop-primer
laat je weg.**

Hier wordt het LAMP-ontwerp **niet aangepast**: gewoon standaard LAMP, en
daarna kijken waar een crRNA past. Een eerdere versie eiste dat een van beide
lussen minstens PAM + langste spacer groot was (`loop_room_any`). Gemeten over
1500 kandidaten leverde die eis 76 % en 88 % sets met een crRNA-plek op, tegen
73 % en 83 % zonder — drie tot vijf procentpunt, en daarvoor week het ontwerp
af van standaard LAMP. Die ruil is het niet waard.

Omdat de core niet hoeft te groeien is dit de plaatsing die **binnen de
gepubliceerde praktijk** blijft: op een testfragment komt de tophit uit op een
core van 2–12 nt, F2→F1c van 46–54 nt en een amplicon van 148–160 bp — dezelfde
orde als de vijf kandidaten die de NEB-tool op dat fragment gaf (core 0–15,
F2→F1c 43–56, amplicon 136–165).

Prijs: je verliest de versnelling van die loop-primer.

### `loop-keep` — vervallen

Deze derde plaatsing legde het crRNA *naast* de loop-primer in plaats van
eroverheen, zodat LF en LB allebei konden blijven staan. Daarvoor moest de
loop worden opgerekt, en gemeten op vijf targets liep de loop die het crRNA
droeg op tot **75–83 nt van 5'-eind tot 5'-eind**. De norm van Eiken is
40–60 nt, en in 41 gepubliceerde sets is p95 precies 60. Elke set uit deze
plaatsing viel er dus buiten.

Daar stond niets tegenover: dezelfde meting gaf `loop-keep` ook de **minste
crRNA-plekken** van de drie (mediaan 2, tegen 3 voor `core` en 6 voor
`loop-replace`). Op beide punten verslagen door de andere twee, dus hij is
eruit.

### Hoe dat uitpakt

Op het meegeleverde testfragment, met AapCas12b:

| plaatsing | F2–B2 | F3–B3 | core | loop-primers |
|-----------|-------|-------|------|--------------|
| `core` | 156–196 bp | 213–264 bp | 25–31 bp | LF en LB bruikbaar |
| `loop-replace` | **155–167 bp** | **213–246 bp** | 0 bp | één vervalt |

(Vijf getoonde sets per plaatsing. De core-kolom is er bij gekomen omdat de
core-straf precies daar ingrijpt: zonder die straf stond `core` hier op
48–60 bp.)

Een plek in een loop-regio telt alleen als conflict wanneer hij de
loop-primer daadwerkelijk **overlapt**. Ligt het crRNA ernaast, dan kunnen
beide gewoon gebruikt worden.

### Reserve-crRNA's: `min_sites`

Een set met één bruikbare crRNA-plek is kwetsbaar. De score zegt niets over
activiteit — bij Cas12a kan één base het verschil zijn tussen niets en
volledige activiteit — dus als dat ene crRNA nat niet werkt, kun je de hele
set weggooien en opnieuw beginnen.

`min_sites` (webversie: **Minimaal aantal crRNA-opties per set**, CLI:
`--min-sites`) eist een minimum. Het is een **filter en niets anders**: het
LAMP-ontwerp verandert er niet door en de volgorde van de sets ook niet. Er
vallen alleen sets weg. Je ruilt dus LAMP-kwaliteit in voor reserve, en je
ziet precies hoeveel aan de score van wat er overblijft.

Hoe duur dat filter is, gemeten over alle 1500 kandidaten op twee targets:

| | ≥1 plek | ≥2 | ≥3 |
|---|---|---|---|
| `core` | 67–84 % | 46–62 % | 29 % |
| `loop-replace` | 73–83 % | 39–52 % | 23–33 % |

Twee derde tot vijf zesde van de sets overleeft `min_sites=1`, en de eerste
bruikbare set staat vrijwel altijd op plek 1 of 2. Het filter kost je dus
bijna geen LAMP-kwaliteit; pas vanaf 3 begint het te knijpen.

Is het gevraagde aantal nergens haalbaar, dan zakt het programma terug naar
het hoogste aantal dat ergens wél gehaald wordt, en meldt dat. Dat gebeurt
binnen dezelfde zoekronde — de eis wordt na het scoren toegepast, niet
ervoor — dus een hoge wens kost geen extra rekentijd. Het terugzakken gaat
bovendien vóór de Tm- en GC-vensters, want minder crRNA-keuze inleveren is
een kleinere concessie dan die vensters loslaten.

Hoe permissief de PAM is bepaalt hoe makkelijk dit lukt: bij `NTTN` staan
alleen posities 2 en 3 vast, dus ongeveer 1 op de 16 posities per streng is
een PAM. Bij `TTN` (Cas12b) is dat 1 op de 4 en vind je vrijwel altijd iets.

## Welk crRNA is het beste?

Dit is de zwakste schakel in elke LAMP-CRISPR-tool, de onze inbegrepen, en dat
komt niet door gebrek aan moeite maar door de biologie. Creutzburg et al.
([NAR 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7102956)) lieten zien dat
spacer Sp8 0 % activiteit gaf terwijl Sp12 tot de snelste hoorde, bij vier
basen verschil, en dat het effect van één base afhangt van zijn buren. Hun
eigen conclusie: *"The effect on target cleavage by a single nucleotide change
in a spacer often depends on its surrounding nucleotides."* Wie beweert dat hij
het beste crRNA kan voorspellen, overvraagt de literatuur.

Wat er wél uit volgt en hier is ingebouwd:

- **De spacer mag niet paren met het scaffold.** Cas12a heeft de pseudoknoop
  van zijn direct repeat nodig om een werkend complex te vormen, en elk stuk
  RNA dat met die repeat kan paren verstoort dat — de spacer zelf inbegrepen.
  Paring van meer dan 4 nt met de PAM-proximale seed (positie 1–6) keurt een
  plek af; paring verderop wordt gestraft. Op het testfragment valt daardoor
  3 van de 20 LbCas12a-plekken af, en twee daarvan stonden op plek 7 en 8 van
  onze eigen ranglijst — dus ruim binnen wat je als alternatief voorgelegd
  kreeg. Bij een Cas12b-sgRNA van 91 nt wordt alleen gestraft: dat bewijs gaat
  over de korte Cas12a-repeat, niet over een lang sgRNA.
- **De PAM-voorkeur komt van het enzym**, en geldt alleen waar het filter
  ruimer is dan de voorkeur. Bij een filter van TTTV valt er niets te
  verkiezen; bij NTTN is TTTV de voorkeur; bij het TTN-filter van Cas12b is
  ATTN de voorkeur, wat een base verder naar 5' kijkt dan het filter afdwingt.
  Daarvoor wordt nu 2 nt 5'-context van de PAM bewaard.
- **De score is geen activiteitsvoorspelling.** Bestel twee of drie
  kandidaten en vergelijk ze nat. De score sorteert alleen wat aantoonbaar
  ongunstig is naar onderen.

Wat er bewust níét in zit: machine-learning-scores van het DeepCpf1-type (die
zijn getraind op cis-cleavage in menselijke cellen met chromatine-
toegankelijkheid als kenmerk, een ander mechanisme dan trans-cleavage op een
LAMP-product in een buisje) en echte RNA-vouwing met basenparings-kansen (dat
vraagt een partitiefunctie, en die moet dan ook identiek in JavaScript werken).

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

### PAM's per ortholoog

| enzym | PAM in de tool | voorkeur | bron |
|---|---|---|---|
| AacCas12b | TTN | ATTN | TTN gepubliceerd; ATTN van de zusterorthologen |
| AapCas12b (= AaCas12b) | TTN | ATTN | idem; TTN ook bevestigd in een GFP-screen in HEK293T |
| BthCas12b | ATTN | — | ATTN gepubliceerd |
| BhCas12b v4 | niet in de tool | — | ATTN (Strecker et al. 2019) |
| LbCas12a, AsCas12a | TTTV | — | klassieke Cas12a-PAM |

De Cas12b-familie lijkt één geconserveerd T-rijk motief te gebruiken: een
karakterisering van NiCas12b
([Adv Sci 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11423069)) vond TTN
voor NiCas12b én AaCas12b in een GFP-activatiescreen in HEK293T, en meldt dat
DtCas12b, AlicCas12b en ThCas12b dezelfde voorkeur tonen. Geen van de bronnen
die hier narekenbaar waren noemt een PAM-variant die níét werkt, dus er wordt
ook geen variant uitgesloten. Zie de noot hieronder.

**Onbeslist.** Er bestaat een rapport over rijst-editing (toegeschreven aan
Ming et al. 2020, *CRISPR–Cas12b enables efficient plant genome engineering*)
dat AacCas12b en AaCas12b VTTV-PAM's zou laten herkennen met een voorkeur voor
ATTV en GTTG, waarbij zes VTTTV-plekken nauwelijks geëdit werden en
CTTG-, GTTC-, CTTC- en GTTA-plekken grotendeels niet. Als dat klopt, zou je
CTT\*, GTTA, GTTC en \*TTT willen uitsluiten voor deze twee orthologen. Dat is
hier **niet** ingebouwd, omdat die claim alleen uit zoekresultaten en een
octrooitekst kwam: Nature Plants, Cell Discovery en de CRISPR Journal zijn
vanuit de ontwikkelomgeving niet te lezen, dus het primaire artikel is niet
nagekeken. Wel is de oude score-regel verwijderd die PAM = TTT juist beloonde,
want daarvoor is geen enkele bron te vinden.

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

## De audit: alles meten in plaats van een document afvinken

Drie keer achter elkaar kwam dezelfde soort fout boven water, en telkens pas
doordat iemand naar een uitkomst keek:

- de **Tm-ladder** (F1c hoort boven F2 en ver boven F3) stond nergens in de score;
- de **kwaliteit van LF en LB** telde helemaal niet mee;
- de **Tm van F1c en B1c** mocht 3,8 °C uit elkaar liggen zonder dat het iets kostte.

Alle drie dezelfde oorzaak: de score werkt met **absolute banden per rol**, en
die zien geen **verschillen**. En alle drie op dezelfde manier gemist: door de
tool af te vinken tegen een document. Een document noemt wat iemand belangrijk
vond op te schrijven, niet wat je zoeker stiekem doet.

`validation/audit.py` keert dat om. Het meet **elke** eigenschap die je aan een
set kunt meten — 165 maten: per primer (Tm, lengte, GC, beide eind-ΔG's,
homopolymeer, G/C-reeks, haarspeld, 3'-haarspeld), **elk paar primers** (alle
28 combinaties × Tm-, lengte- en GC-verschil), elke afstand, en alle
structuren over de oligo's die je bestelt — zowel over de 41 gepubliceerde sets
als over wat onze eigen zoeker oplevert, en meldt elke maat waarop wij buiten
de praktijk vallen. Of die maat in een document staat doet er niet toe.

```bash
python3 validation/audit.py                       # demotarget
python3 validation/audit.py --top 8 mijn.fasta    # extra targets
python3 validation/audit.py --alles               # ook wat in orde is
```

Twee meetlatten: de **verdeling over 41 gepubliceerde sets** (p5–p95, en alleen
aan de kant die slechter is — een zwakkere haarspeld dan gemiddeld is geen
gebrek), en **NEB's eigen gemeten specificaties**. Afwijken mag, als het een
bewuste keuze is met een reden; die staan in `BEWUST` en `NEB_BEWUST` bovenin
het script. Wat daar niet in staat en toch afwijkt, is een gat.

Een kleine versie draait mee in de testsuite
(`test_audit_vindt_niets_buiten_de_praktijk`), zodat een nieuwe blinde vlek
niet maanden kan blijven zitten.

### Wat de audit meteen vond

Bij de eerste run, nog voordat iemand ernaar keek:

| | wij | gepubliceerd | wat er aan de hand was |
|---|---|---|---|
| F3–B3 (core) | 275 nt | 205 (p95 235) | het gat F3→F2 was kort daarvoor vrijgegeven binnen 0–60, en zonder rem liepen de gaten op tot mediaan 52 nt |
| 3'-ΔG van B3 | −2,9 | −3,6 (p95 −3,0) | eindstabiliteit was alleen een pass/fail-drempel, geen geijkte band — en bij 65 °C laat die drempel vrijwel alles door |

Beide zijn gerepareerd: het gat volgt weer de gepubliceerde verdeling (de
praktijk ís een meting, NEB's "optimum 40–60" is een bewering zonder figuur),
en de eindstabiliteit is nu een graduele band naast de drempel. Na die twee
reparaties valt geen enkele van de 165 maten nog buiten de praktijk zonder
vastgelegde reden, op twee targets en beide plaatsingen.

## Geijkt op 41 gepubliceerde sets

De criteria komen niet uit vuistregels maar uit primersets die daadwerkelijk
gepubliceerd en gebruikt zijn. Uit open-access publicaties in PubMed Central
zijn 41 complete LAMP-sets gehaald en teruggelegd op hun doelsequentie, over
bacteriën, virussen, parasieten en schimmels.

Met de oorspronkelijke criteria, overgenomen uit de Primer Explorer-conventie,
voldeed **0 van de 41 sets**: de Tm-vensters lagen 4 à 5 °C te hoog voor de
Tm-berekening hier, en het F2→F1c venster van 40–68 nt lag naast de praktijk
(gepubliceerd p5–p95: 59–85 nt). Na herijking voldoet **25 van de 41**. Dat is
bewust geen 41 — wat nu nog afvalt zijn vooral homopolymeren van vijf of meer
dezelfde basen, en die hoef je bij een nieuw ontwerp niet te accepteren.

Dat verschil van 4 à 5 °C is inmiddels verklaard, en het was een
eenheidskwestie, geen normkwestie. Primer Explorer berekent zijn Tm bij
**0,1 µM oligo, 50 mM Na⁺ en 4 mM Mg²⁺**
([V5-manual](https://primerexplorer.jp/e/v5_manual/02.html)); op onze formule
staat die schaal 7,7 °C boven de onze (250 nM, 50 mM Na⁺, geen Mg²⁺). Reken
onze vensters naar hun condities om, en hun doelwaarden liggen er midden in:

| regio | ons venster | op PE-condities | PE's doel |
|---|---|---|---|
| F3/B3, F2/B2 | 50–60 | 57,7–67,7 | 59–61 |
| F1c/B1c | 54–64 | 61,7–71,7 | 64–66 |
| LF/LB | 53–62 | 60,7–69,7 | 64–66 |

Hun vensters zijn alleen veel smaller: op hun eigen condities haalt maar
27–41 % van de gepubliceerde primers die ±1 °C, tegen 96–100 % voor onze
omgerekende vensters. Het zijn dus streefpunten, geen eisen.

De cijfers, de pijplijn en de 41 sets staan in [`validation/`](validation/),
zodat het narekenbaar en herhaalbaar is:

```bash
python3 validation/check_published.py validation/published_sets.json
```

Twee dingen om in gedachten te houden. Een Tm-venster betekent alleen iets
samen met de condities waaronder het berekend is: deze horen bij 50 mM Na⁺
zonder Mg²⁺, en met 8 mM Mg²⁺ stijgt elke Tm ongeveer 10 °C. En 41 sets uit
open-access publicaties met een bruikbaar accessienummer zijn geen
representatieve steekproef van alle LAMP-assays.

## Dimeren en haarspelden

De oligo's die je bestelt kunnen aan elkaar of aan zichzelf plakken. Dat wordt
berekend als vrije energie met dezelfde nearest-neighbour parameters als de Tm,
niet door basen te tellen: vier GC-paren zijn ruim twee keer zo stabiel als
vier AT-paren. Gerekend wordt met de echte oligo's, dus FIP en BIP als geheel,
want dat is wat er in de buis zit.

### Bij 65 °C, niet bij 37

Dit is een correctie die laat op het laatst kwam en veel verandert. De
gangbare ΔG-getallen — die van ons, van NEB's drempels, van IDT — horen bij
**37 °C**. Een LAMP-reactie draait op **65 °C**. Per gestapeld basenpaar
scheelt dat ongeveer 0,6 kcal/mol, dus een dimeer van zes stapelingen is bij
65 °C zo'n 3,6 kcal/mol minder stabiel dan zijn ΔG₃₇ suggereert. NEB rekent
hun secundaire structuren dan ook bij 65 °C.

Alles wat met ΔG te maken heeft volgt nu de **reactietemperatuur-knop**:
dimeren, haarspelden en de eindstabiliteit. Over 41 gepubliceerde sets bij
65 °C:

| | p5 | p25 | mediaan | p75 |
|---|---|---|---|---|
| sterkste 3'-dimeer | −7,4 | −5,3 | **−4,5** | −4,0 |
| dimeerlast per paar | −3,0 | −2,8 | **−2,4** | −2,1 |
| sterkste haarspeld | −5,0 | −3,8 | **−3,1** | −2,8 |
| sterkste 3'-haarspeld | −3,0 | −2,5 | **−2,3** | −2,1 |
| haarspelden onder −3 | 0 | 0 | **1** | 2 |
| dimeeruitlijningen onder −3 | 3 | 6 | **10** | 16 |

**De drempel van −4,0 schuift mee.** Primer Explorer en NEB geven die op bij
37 °C; bij 65 °C is hetzelfde eind ongeveer 3,1 kcal/mol minder stabiel, dus
daar luidt dezelfde eis ongeveer −0,9. Zonder die correctie zou de drempel bij
65 °C de helft van de gepubliceerde primers afkeuren — hun 3'-einden hebben
daar mediaan −4,0. De voorspelling klopt met de meting: over 220 gepubliceerde
primers verschuift het 3'-eind van mediaan −7,0 bij 37 °C naar −4,0 bij 65 °C,
een verschuiving van 3,0 tegen de 3,1 die de formule geeft.

### Wáár de structuur zit telt mee, en hoeveel het er zijn

Twee bevindingen uit NEB's technical note, allebei nu in de score:

- **Een haarspeld aan het 3'-eind is het gevaarlijke type** (hun figuur 8). Een
  haarspeld midden in een primer is meestal onschuldig; een die het 3'-eind
  vastzet kan door de polymerase verlengd worden en zichzelf vermenigvuldigen.
  Ook een stam die één of twee basen van het eind afligt kan dat nog. Die
  variant weegt daarom drie keer zo zwaar als de sterkste haarspeld in het
  algemeen (0,75 tegen 0,25).
- **Het aantal structuren telt, niet alleen de sterkste** (hun figuur 10). De
  primerset met een oplopende basislijn had niet één opvallende structuur maar
  méér structuren onder −3 en −4 kcal/mol dan de set die normaal amplificeerde.
  Wij tellen ze nu allebei: haarspelden en dimeeruitlijningen onder −3 kcal/mol
  bij 65 °C.

Wat dit programma níét doet is erop afkeuren. De mediaan van 41 gepubliceerde,
werkende sets zit al op −4,5 kcal/mol voor de sterkste 3'-dimeer; wie daarop
afkeurt gooit werkende sets weg. Alles weegt mee in de score, over de 400 best
scorende kandidaten (`duplex_pool`).

## Hoeveel sets zijn er echt?

Vraag je om twintig sets, dan krijg je er twintig — maar dat zegt niets als ze
allemaal een paar nt verschoven varianten van dezelfde plek zijn. Op het
E. coli uidA-gen leverden 52 "sets" in werkelijkheid maar vier
niet-overlappende amplicons op.

Daarom telt een set pas als eigen optie als hij minstens `min_separation`
(standaard 40 nt) verschoven ligt. Op uidA worden dat er 17 in plaats van 20,
op het SARS-CoV-2 N-gen 9 en op het testfragment 8. Minder, maar het zijn er
dan ook echt zoveel.

## Wat dit programma níét doet

Belangrijk voordat je oligo's bestelt:

- **Geen specificiteitscheck.** Er wordt niet tegen een genoom of database
  geBLAST. Controleer F3/B3/FIP/BIP en het crRNA zelf op off-targets.
- **De dimeeranalyse is een benadering.** Er wordt gekeken naar de sterkste
  aaneengesloten paring, zonder mismatches, bulges of zoutcorrectie. Voor een
  definitief oordeel hoort er een volwaardige tool overheen.
- **Geen secundaire-structuurvoorspelling van het target** (bijvoorbeeld
  mfold/RNAfold op de loopregio's).
- **Geen aparte straf op omgekeerde herhalingen in het amplicon.** Dat is
  geprobeerd en afgewezen op de meting, niet op gevoel. Twee primers van
  dezelfde streng op tegenoverliggende armen van zo'n herhaling zijn elkaars
  omgekeerd complement en vormen dus een dimeer — dat leek een goede reden
  om erop te straffen. Maar op het MalK-fragment bevat het amplicon van de
  NEB-set die het nat wél deed óók een herhaling van 7 bp, en bovendien de
  enige van 9 bp in het hele fragment; bij die set liggen F1c en F2 zelfs op
  tegenoverliggende armen. Een herhaling van die lengte onderscheidt werkende
  van niet-werkende sets dus niet. Het gevolg dat er wel toe doet — hoe sterk
  de oligo's daardoor aan elkaar plakken — zit al in de dimeer- en
  haarspeldtermen, op banden die op 41 gepubliceerde sets geijkt zijn. Een
  aparte term zou datzelfde twee keer tellen en afgaan op sets die werken.
  `validation/inverted_repeats.py` laat de herhalingen zien als je ze zelf
  wilt bekijken.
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
| `--placement` | `core` of `loop-replace` (zie hierboven) |
| `--min-sites N` | eis minstens N bruikbare crRNA-plekken per set |
| `--allow-no-crrna` | ook sets zonder crRNA-plek tonen |
| `--want-loops 0/1/2` | hoeveel loop-primers je wil (standaard 2) |
| `--core MIN,MAX`, `--amplicon MIN,MAX` | afstanden overschrijven |
| `--tm-inner/--tm-mid/--tm-outer`, `--gc` | vensters overschrijven |
| `--na`, `--mg`, `--dnac` | condities voor de Tm-berekening |
| `--scaffold` | crRNA-handle voor de spacer (`none` om te verbergen) |

## Structuur

```
lampcrispr/thermo.py    nearest-neighbour Tm, GC, 3'-eind dG, revcomp
lampcrispr/seqio.py     invoer opschonen (FASTA, RNA, regelnummers)
lampcrispr/design.py    primerkandidaten, halve sets, complete LAMP-sets
lampcrispr/crispr.py    IUPAC-PAM-zoeker, enzympresets, regio-annotatie
lampcrispr/pipeline.py  koppelt beide, herrangschikt, verruimt eisen
lampcrispr/report.py    tekstrapport met kaartje, en JSON
lampcrispr/cli.py       command line
tests/test_design.py    controles op orientaties, coordinaten en PAM's
validation/             toetsing aan 41 gepubliceerde primersets
validation/calibrate.py       rekent de banden van de score opnieuw uit
validation/score_published.py geeft de score aan gepubliceerde sets
validation/audit.py           vergelijkt 165 maten met de praktijk
validation/inverted_repeats.py omgekeerde herhalingen (diagnostisch)
validation/parity_check.py    vergelijkt Python en JavaScript
docs/index.html         webversie (zelfde criteria, in de browser)
docs/engine.js          JS-port van het algoritme
docs/worker.js          draait het rekenwerk buiten de UI-thread
build_single.py         bouwt lampcrispr_single.py uit de losse modules
```

De webversie rekent met een JS-port van exact dezelfde logica. Die wordt
tegen de Python-versie aan gehouden op zestien scenario's (beide plaatsingen,
`min_sites`, andere PAM, Mg²⁺, verschoven reactietemperatuur, twee targets);
alle uitkomsten zijn identiek tot op de laatste decimaal — posities, scores,
loop-primers, het aantal crRNA-plekken en de dimeerwaarden.
