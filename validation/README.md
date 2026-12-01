# Validatie tegen gepubliceerde LAMP-sets

De criteria in dit programma zijn geijkt op primersets uit open-access
publicaties, niet op vuistregels uit het geheugen.

## Hoe de set is opgebouwd

```bash
python3 validation/harvest.py pmcids.txt geoogst.json      # primers uit PMC
python3 validation/map_to_target.py geoogst.json sets.json cache/   # op het doel leggen
python3 validation/check_published.py validation/published_sets.json
```

`harvest.py` zoekt in PubMed Central naar open-access LAMP-publicaties en
haalt daar primernamen met hun sequentie uit. `map_to_target.py` haalt de
accessienummers op die in zo'n artikel genoemd worden, legt F3 en B3 op die
sequentie, en splitst FIP en BIP in F1c+F2 en B1c+B2 door beide helften in
het target terug te zoeken. Sets die niet sluitend te leggen zijn, of waarvan
de geometrie onmogelijk is, vallen af.

`published_sets.json` bevat de 41 sets die dat opleverde, over bacteriën,
virussen, parasieten en schimmels.

## Wat eruit kwam

Met de oorspronkelijke criteria (overgenomen uit de Primer Explorer-conventie)
voldeed **0 van de 41** sets. De Tm-vensters waren 4 à 5 °C te hoog voor de
Tm-berekening hier, en het F2→F1c venster van 40–68 nt lag naast de
werkelijkheid.

Wat de gepubliceerde sets doen (p5 – mediaan – p95):

| | p5 | mediaan | p95 | criterium nu |
|---|---|---|---|---|
| gat F3→F2 | 0 | 3 | 19 | 0–60 |
| F2→F1c | 59 | 66 | 85 | 55–90 |
| B1c→B2 | 61 | 77 | 84 | 55–90 |
| F2→B2 | 135 | 150 | 179 | 120–200 |
| core F1c–B1c | 0 | 8 | 28 | 0–100 |
| F3→B3 | 187 | 205 | 235 | ≤ 300 |
| loop-ruimte F | 20 | 25 | 39 | streefwaarde 22 |
| loop-ruimte B | 21 | 35 | 44 | streefwaarde 22 |

Tm bij 50 mM Na⁺, geen Mg²⁺, 250 nM oligo:

| | p10 | mediaan | p90 | venster nu |
|---|---|---|---|---|
| F3, B3, F2, B2 | 51,9 | 55,1 | 57,8 | 50–60 |
| F1c, B1c | 56,0 | 58,6 | 61,9 | 54–64 |
| LF, LB | 55,3 | 57,7 | 60,0 | 53–62 |

GC van alle 302 primers: p5 33 %, mediaan 50 %, p95 65 % → venster 30–70 %.

Met de herijkte criteria voldoet **23 van de 41** sets volledig. Dat is
bewust geen 41: wat nu nog afvalt zijn vooral homopolymeren van vijf of meer
dezelfde basen, en die blijven afgekeurd omdat ze bij een nieuw ontwerp
onnodig zijn.

## Let op

Een Tm-venster betekent alleen iets samen met de condities waaronder het is
berekend. Bovenstaande vensters horen bij 50 mM Na⁺ zonder Mg²⁺. Reken je met
`--mg 8` (LAMP-buffer), dan stijgt elke Tm ongeveer 10 °C en moeten de
vensters mee omhoog.

Deze 41 sets zijn geen representatieve steekproef van alle LAMP-assays: het
zijn de sets die open access zijn, hun primers voluit geven, en een
accessienummer noemen waarop ze terug te leggen zijn.
