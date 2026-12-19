/**
 * Unit recognition (Dutch and English) and conversion of imperial / US
 * customary measurements to metric.
 *
 * Volume is never converted to weight: that would need an ingredient density.
 */
import { cleanNumber, roundMetric } from './quantity';

export type UnitKind = 'mass' | 'volume' | 'spoon' | 'count';

export interface UnitDef {
  id: string;
  kind: UnitKind;
  aliases: string[];
  /** Aliases that must match case-sensitively (e.g. "T" tablespoon vs "t" teaspoon). */
  caseSensitiveAliases?: string[];
  /** Metric target and factor for convertible units. */
  toMetric?: { unit: 'g' | 'ml'; factor: number };
  /** Reason the unit cannot be converted reliably. */
  ambiguity?: string;
  /** Unit belongs to the metric system and may be normalised between g/kg or ml/l. */
  metricBase?: { unit: 'g' | 'ml'; factor: number };
}

export const UNITS: readonly UnitDef[] = [
  // Metric mass
  { id: 'mg', kind: 'mass', aliases: ['mg', 'milligram', 'milligrams', 'milligrammes'], metricBase: { unit: 'g', factor: 0.001 } },
  { id: 'g', kind: 'mass', aliases: ['g', 'gr', 'gr.', 'gram', 'grams', 'gramme', 'grammes', 'grammen'], metricBase: { unit: 'g', factor: 1 } },
  { id: 'kg', kind: 'mass', aliases: ['kg', 'kilo', "kilo's", 'kilos', 'kilogram', 'kilograms', 'kilogramme'], metricBase: { unit: 'g', factor: 1000 } },
  // Dutch traditional weights with exact metric definitions
  { id: 'ons', kind: 'mass', aliases: ['ons', 'onsjes'], toMetric: { unit: 'g', factor: 100 } },
  { id: 'pond', kind: 'mass', aliases: ['pond'], toMetric: { unit: 'g', factor: 500 } },
  // Imperial / US mass
  { id: 'oz', kind: 'mass', aliases: ['oz', 'oz.', 'ounce', 'ounces'], toMetric: { unit: 'g', factor: 28.349523125 } },
  { id: 'lb', kind: 'mass', aliases: ['lb', 'lb.', 'lbs', 'lbs.', 'pound', 'pounds'], toMetric: { unit: 'g', factor: 453.59237 } },
  // Metric volume
  { id: 'ml', kind: 'volume', aliases: ['ml', 'ml.', 'milliliter', 'milliliters', 'millilitre', 'millilitres'], metricBase: { unit: 'ml', factor: 1 } },
  { id: 'cl', kind: 'volume', aliases: ['cl', 'centiliter', 'centiliters', 'centilitre', 'centilitres'], metricBase: { unit: 'ml', factor: 10 } },
  { id: 'dl', kind: 'volume', aliases: ['dl', 'deciliter', 'deciliters', 'decilitre', 'decilitres'], metricBase: { unit: 'ml', factor: 100 } },
  { id: 'l', kind: 'volume', aliases: ['l', 'ltr', 'liter', 'liters', 'litre', 'litres'], metricBase: { unit: 'ml', factor: 1000 } },
  // US customary volume
  {
    id: 'floz',
    kind: 'volume',
    aliases: ['fl oz', 'fl. oz.', 'fl. oz', 'fl.oz.', 'fl.oz', 'floz', 'fluid ounce', 'fluid ounces'],
    toMetric: { unit: 'ml', factor: 29.5735295625 },
  },
  { id: 'cup', kind: 'volume', aliases: ['cup', 'cups', 'c.'], toMetric: { unit: 'ml', factor: 236.5882365 } },
  {
    id: 'pint',
    kind: 'volume',
    aliases: ['pint', 'pints', 'pt', 'pt.'],
    ambiguity: 'US and UK pints differ (473 ml vs 568 ml). Check the original and set the amount in ml.',
  },
  {
    id: 'quart',
    kind: 'volume',
    aliases: ['quart', 'quarts', 'qt', 'qt.'],
    ambiguity: 'US and UK quarts differ (946 ml vs 1137 ml). Check the original and set the amount in ml.',
  },
  {
    id: 'gallon',
    kind: 'volume',
    aliases: ['gallon', 'gallons', 'gal', 'gal.'],
    ambiguity: 'US and UK gallons differ (3.79 l vs 4.55 l). Check the original and set the amount in litres.',
  },
  // Spoons are kept as practical kitchen units.
  {
    id: 'tbsp',
    kind: 'spoon',
    aliases: ['tbsp', 'tbsp.', 'tbs', 'tbs.', 'tbl', 'tbl.', 'tablespoon', 'tablespoons', 'el', 'el.', 'eetlepel', 'eetlepels', 'eetl.', 'eetl'],
    caseSensitiveAliases: ['T', 'Tb', 'Tbsp'],
  },
  {
    id: 'tsp',
    kind: 'spoon',
    aliases: ['tsp', 'tsp.', 'teaspoon', 'teaspoons', 'tl', 'tl.', 'theelepel', 'theelepels', 'thl', 'thl.'],
    caseSensitiveAliases: ['t'],
  },
  { id: 'kl', kind: 'spoon', aliases: ['kl', 'kl.', 'koffielepel', 'koffielepels', 'koffielepeltje', 'koffielepeltjes'] },
  { id: 'dsp', kind: 'spoon', aliases: ['dessertlepel', 'dessertlepels', 'dessertspoon', 'dessertspoons'] },
  // Count-like units (kept as written)
  {
    id: 'count',
    kind: 'count',
    aliases: [
      // Dutch
      'teen', 'teentje', 'teentjes', 'tenen', 'stuk', 'stuks', 'stukje', 'stukjes', 'blik', 'blikken', 'blikje', 'blikjes',
      'pak', 'pakken', 'pakje', 'pakjes', 'zak', 'zakken', 'zakje', 'zakjes', 'takje', 'takjes', 'tak', 'takken',
      'bos', 'bossen', 'bosje', 'bosjes', 'plak', 'plakken', 'plakje', 'plakjes', 'handje', 'handjes', 'handvol',
      'scheut', 'scheutje', 'scheutjes', 'snuf', 'snufje', 'snufjes', 'mespunt', 'mespuntje', 'mespuntjes',
      'kopje', 'kopjes', 'kop', 'koppen', 'bol', 'bollen', 'bolletje', 'bolletjes', 'stengel', 'stengels',
      'blad', 'bladen', 'blaadje', 'blaadjes', 'sneetje', 'sneetjes', 'snee', 'sneden', 'pot', 'potten', 'potje', 'potjes',
      'fles', 'flessen', 'flesje', 'flesjes', 'beker', 'bekers', 'bekertje', 'bekertjes', 'doos', 'dozen', 'doosje', 'doosjes',
      'bakje', 'bakjes', 'bak', 'rol', 'rollen', 'rolletje', 'vel', 'vellen', 'velletje', 'velletjes', 'druppel', 'druppels',
      'glas', 'glazen', 'glaasje', 'glaasjes', 'mok', 'mokken', 'klont', 'klontje', 'klontjes', 'eetlepeltje', 'theelepeltje',
      'struik', 'struiken', 'krop', 'kroppen', 'knol', 'knollen', 'tros', 'trossen', 'trosje', 'pakketje', 'zakjes',
      // English
      'clove', 'cloves', 'can', 'cans', 'tin', 'tins', 'package', 'packages', 'pkg', 'pkg.', 'packet', 'packets',
      'pack', 'packs', 'jar', 'jars', 'bottle', 'bottles', 'bag', 'bags', 'box', 'boxes', 'pinch', 'pinches',
      'dash', 'dashes', 'handful', 'handfuls', 'slice', 'slices', 'sprig', 'sprigs', 'bunch', 'bunches',
      'stick', 'sticks', 'stalk', 'stalks', 'head', 'heads', 'piece', 'pieces', 'pc', 'pcs', 'sheet', 'sheets',
      'leaf', 'leaves', 'drop', 'drops', 'knob', 'knobs', 'container', 'containers', 'carton', 'cartons',
      'rasher', 'rashers', 'scoop', 'scoops', 'splash', 'glass', 'glasses', 'mug', 'mugs',
    ],
  },
];

interface AliasEntry {
  alias: string;
  def: UnitDef;
  caseSensitive: boolean;
}

const ALIASES: AliasEntry[] = UNITS.flatMap((def) => [
  ...def.aliases.map((alias) => ({ alias, def, caseSensitive: false })),
  ...(def.caseSensitiveAliases ?? []).map((alias) => ({ alias, def, caseSensitive: true })),
]).sort((a, b) => b.alias.length - a.alias.length);

const BY_LOWER = new Map<string, UnitDef>();
for (const entry of ALIASES) {
  if (!entry.caseSensitive && !BY_LOWER.has(entry.alias.toLowerCase())) {
    BY_LOWER.set(entry.alias.toLowerCase(), entry.def);
  }
}
const BY_EXACT = new Map<string, UnitDef>();
for (const entry of ALIASES) {
  if (entry.caseSensitive) BY_EXACT.set(entry.alias, entry.def);
}

/** Looks up a unit by any of its aliases. */
export function findUnit(unit: string | null | undefined): UnitDef | null {
  if (!unit) return null;
  const trimmed = unit.trim();
  return BY_EXACT.get(trimmed) ?? BY_LOWER.get(trimmed.toLowerCase()) ?? null;
}

export interface UnitMatch {
  unit: string;
  def: UnitDef;
  length: number;
}

const BOUNDARY = /^(?:$|[\s,;:()/[\]–—-])/;

/** Matches a unit at the start of `text`. */
export function matchLeadingUnit(text: string): UnitMatch | null {
  for (const entry of ALIASES) {
    const candidate = text.slice(0, entry.alias.length);
    const matches = entry.caseSensitive
      ? candidate === entry.alias
      : candidate.toLowerCase() === entry.alias.toLowerCase();
    if (!matches) continue;
    const rest = text.slice(entry.alias.length);
    // Aliases ending with a dot already include their boundary.
    if (!entry.alias.endsWith('.') && !BOUNDARY.test(rest)) continue;
    let length = entry.alias.length;
    let unit = candidate;
    // Absorb a trailing abbreviation dot: "tbsp." / "gr."
    if (!entry.alias.endsWith('.') && rest.startsWith('.') && /^\.(?:$|\s)/.test(rest)) {
      length += 1;
    }
    unit = unit.replace(/\.$/, '');
    return { unit, def: entry.def, length };
  }
  return null;
}

export interface ConversionResult {
  quantity: number | null;
  quantityMax: number | null;
  unit: string | null;
  converted: boolean;
  warning: string | null;
}

/**
 * Converts an imperial / US customary amount to metric.
 * Units without a reliable conversion keep their original value and get a warning.
 */
export function convertToMetric(quantity: number | null, quantityMax: number | null, unit: string | null): ConversionResult {
  const def = findUnit(unit);
  const unchanged: ConversionResult = { quantity, quantityMax, unit, converted: false, warning: null };
  if (!def) return unchanged;
  if (def.ambiguity) return { ...unchanged, warning: def.ambiguity };
  if (!def.toMetric || quantity === null) return unchanged;

  const { unit: target, factor } = def.toMetric;
  const normalized = normalizeMetric(quantity * factor, quantityMax === null ? null : quantityMax * factor, target);
  return {
    quantity: normalized.quantity,
    quantityMax: normalized.quantityMax,
    unit: normalized.unit,
    converted: true,
    warning: null,
  };
}

/**
 * Picks g vs kg and ml vs l for an amount expressed in the base unit
 * and rounds to practical kitchen precision.
 */
export function normalizeMetric(
  base: number,
  baseMax: number | null,
  baseUnit: 'g' | 'ml',
): { quantity: number; quantityMax: number | null; unit: string } {
  const large = baseUnit === 'g' ? 'kg' : 'l';
  if (base >= 1000) {
    return {
      quantity: cleanNumber(Math.round(base / 10) / 100, 2),
      quantityMax: baseMax === null ? null : cleanNumber(Math.round(baseMax / 10) / 100, 2),
      unit: large,
    };
  }
  return {
    quantity: roundMetric(base),
    quantityMax: baseMax === null ? null : roundMetric(baseMax),
    unit: baseUnit,
  };
}

/** Whether the unit is a metric g/kg/ml/l style unit that may be re-expressed. */
export function metricBaseOf(unit: string | null): { unit: 'g' | 'ml'; factor: number } | null {
  const def = findUnit(unit);
  return def?.metricBase ?? null;
}

const FAHRENHEIT_RE =
  /(\d{2,3})(?:\s*(?:-|–|—|to|tot)\s*(\d{2,3}))?\s*(?:°|º|˚|degrees?\s+|graden\s+)?\s*(?:F\b|Fahrenheit\b)/g;

export function fahrenheitToCelsius(f: number): number {
  // Oven temperatures are commonly given in steps of 5 °C.
  return Math.round(((f - 32) * 5) / 9 / 5) * 5;
}

/**
 * Rewrites Fahrenheit temperatures in free text to Celsius while keeping the
 * original in parentheses, e.g. "350°F" → "175 °C (350 °F)".
 */
export function convertTemperaturesInText(text: string): { text: string; converted: boolean } {
  let converted = false;
  const out = text.replace(FAHRENHEIT_RE, (match: string, a: string, b: string | undefined) => {
    const lo = Number(a);
    const hi = b ? Number(b) : null;
    // Plausible cooking temperatures only.
    if (lo < 90 || lo > 600 || (hi !== null && (hi < lo || hi > 600))) return match;
    converted = true;
    const c = hi === null ? `${fahrenheitToCelsius(lo)} °C` : `${fahrenheitToCelsius(lo)}–${fahrenheitToCelsius(hi)} °C`;
    const f = hi === null ? `${lo} °F` : `${lo}–${hi} °F`;
    return `${c} (${f})`;
  });
  return { text: out, converted };
}
