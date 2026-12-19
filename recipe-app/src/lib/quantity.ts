/**
 * Quantity parsing and human-friendly formatting.
 *
 * Supports integers, decimal points and commas, ASCII and Unicode fractions,
 * mixed numbers ("1 ½", "1 1/2"), ranges ("2-3", "2 tot 3", "2 to 3") and a
 * small set of Dutch and English number words.
 */

export const UNICODE_FRACTIONS: Readonly<Record<string, number>> = {
  '½': 1 / 2,
  '⅓': 1 / 3,
  '⅔': 2 / 3,
  '¼': 1 / 4,
  '¾': 3 / 4,
  '⅕': 1 / 5,
  '⅖': 2 / 5,
  '⅗': 3 / 5,
  '⅘': 4 / 5,
  '⅙': 1 / 6,
  '⅚': 5 / 6,
  '⅛': 1 / 8,
  '⅜': 3 / 8,
  '⅝': 5 / 8,
  '⅞': 7 / 8,
};

const UF = '[½⅓⅔¼¾⅕⅖⅗⅘⅙⅚⅛⅜⅝⅞]';
const SLASH = '[/⁄]';
/** One numeric value: mixed number, fraction, unicode fraction or decimal. */
export const NUMBER_PATTERN =
  `(?:\\d+\\s*${UF}|\\d+\\s+\\d+\\s*${SLASH}\\s*\\d+|\\d+\\s*${SLASH}\\s*\\d+|${UF}|\\d+(?:[.,]\\d+)*)`;
const RANGE_SEPARATOR = '(?:\\s*[-–—]\\s*|\\s+(?:to|tot|à|a|or|of)\\s+)';

export const NUMBER_WORDS: Readonly<Record<string, number>> = {
  // English
  a: 1,
  an: 1,
  one: 1,
  two: 2,
  three: 3,
  four: 4,
  five: 5,
  six: 6,
  seven: 7,
  eight: 8,
  nine: 9,
  ten: 10,
  eleven: 11,
  twelve: 12,
  half: 0.5,
  dozen: 12,
  // Dutch
  een: 1,
  één: 1,
  twee: 2,
  drie: 3,
  vier: 4,
  vijf: 5,
  zes: 6,
  zeven: 7,
  acht: 8,
  negen: 9,
  tien: 10,
  elf: 11,
  twaalf: 12,
  halve: 0.5,
  anderhalf: 1.5,
  anderhalve: 1.5,
};

export interface ParsedNumber {
  value: number;
  /** Set when a thousands separator could also be a decimal separator ("1.250"). */
  ambiguousDecimal: number | null;
}

/** Parses a single numeric token. Returns null if the token is not a number. */
export function parseNumber(token: string): ParsedNumber | null {
  const t = token.trim().replace(/\s+/g, ' ');
  if (!t) return null;

  // Mixed with unicode fraction: "1½" or "1 ½"
  let m = new RegExp(`^(\\d+)\\s*(${UF})$`).exec(t);
  if (m) return { value: Number(m[1]) + UNICODE_FRACTIONS[m[2]], ambiguousDecimal: null };

  // Mixed with ASCII fraction: "1 1/2"
  m = new RegExp(`^(\\d+)\\s+(\\d+)\\s*${SLASH}\\s*(\\d+)$`).exec(t);
  if (m) {
    const den = Number(m[3]);
    if (den === 0) return null;
    return { value: Number(m[1]) + Number(m[2]) / den, ambiguousDecimal: null };
  }

  // Simple fraction "1/2"
  m = new RegExp(`^(\\d+)\\s*${SLASH}\\s*(\\d+)$`).exec(t);
  if (m) {
    const den = Number(m[2]);
    if (den === 0) return null;
    return { value: Number(m[1]) / den, ambiguousDecimal: null };
  }

  if (t.length === 1 && t in UNICODE_FRACTIONS) {
    return { value: UNICODE_FRACTIONS[t], ambiguousDecimal: null };
  }

  // Thousands groups: "1.000", "2,500", "1.250.000"
  m = /^([1-9]\d{0,2})((?:[.,]\d{3})+)$/.exec(t);
  if (m) {
    const separators = new Set(m[2].replace(/\d/g, ''));
    const groups = m[2].split(/[.,]/).filter(Boolean);
    const asThousands = Number(m[1] + groups.join(''));
    if (groups.length === 1 && separators.size === 1) {
      // "1,250" could be 1.25 or 1250; caller decides using the unit.
      const asDecimal = Number(`${m[1]}.${groups[0]}`);
      return { value: asThousands, ambiguousDecimal: asDecimal };
    }
    return { value: asThousands, ambiguousDecimal: null };
  }

  // Plain integer or decimal with point or comma
  m = /^(\d+)(?:[.,](\d+))?$/.exec(t);
  if (m) {
    const value = Number(m[2] ? `${m[1]}.${m[2]}` : m[1]);
    return Number.isFinite(value) ? { value, ambiguousDecimal: null } : null;
  }

  return null;
}

export interface LeadingQuantity {
  quantity: number;
  quantityMax: number | null;
  /** Number of characters consumed from the input. */
  length: number;
  ambiguous: boolean;
  /** Alternative interpretation when the decimal separator is ambiguous. */
  alternative: { quantity: number; quantityMax: number | null } | null;
  /** True when the quantity came from a word such as "a" or "een". */
  fromWord: boolean;
}

const APPROX_PREFIX = /^(?:ca\.?|circa|ongeveer|about|approx\.?|approximately|around|roughly|±|~|\+\/-)\s*/i;

/**
 * Reads a quantity (or range) at the start of `text`.
 * Returns null when the text does not start with a quantity.
 */
export function parseLeadingQuantity(text: string): LeadingQuantity | null {
  let offset = 0;
  const prefix = APPROX_PREFIX.exec(text);
  if (prefix) offset = prefix[0].length;
  const rest = text.slice(offset);

  const rangeRe = new RegExp(`^(${NUMBER_PATTERN})(?:${RANGE_SEPARATOR}(${NUMBER_PATTERN}))?`);
  const m = rangeRe.exec(rest);
  if (m) {
    const first = parseNumber(m[1]);
    if (!first) return null;
    let quantityMax: number | null = null;
    let altMax: number | null = null;
    let consumed = m[0].length;
    if (m[2]) {
      const second = parseNumber(m[2]);
      if (second && second.value > first.value) {
        quantityMax = second.value;
        altMax = second.ambiguousDecimal ?? second.value;
      } else {
        // Not a real range ("2-1" or "3 of 400 g"): keep only the first number.
        consumed = m[1].length;
      }
    }
    const ambiguous = first.ambiguousDecimal !== null;
    return {
      quantity: first.value,
      quantityMax,
      length: offset + consumed,
      ambiguous,
      alternative: ambiguous
        ? { quantity: first.ambiguousDecimal as number, quantityMax: quantityMax === null ? null : altMax }
        : null,
      fromWord: false,
    };
  }

  const word = /^([A-Za-zÀ-ÿ]+)\b/.exec(rest);
  if (word) {
    const key = word[1].toLowerCase();
    if (key in NUMBER_WORDS) {
      // "a few", "een paar", "een beetje", "a little" are not quantities.
      const after = rest.slice(word[0].length).trimStart().toLowerCase();
      if (/^(few|little|bit|couple|beetje|paar|stuk of|handjevol)\b/.test(after)) return null;
      let value = NUMBER_WORDS[key];
      let length = offset + word[0].length;
      // "half a cup" / "een halve" / "a half cup"
      const half = /^\s+(half|halve)\b/i.exec(rest.slice(word[0].length));
      if ((key === 'a' || key === 'een' || key === 'an') && half) {
        value = 0.5;
        length += half[0].length;
      }
      return { quantity: value, quantityMax: null, length, ambiguous: false, alternative: null, fromWord: true };
    }
  }
  return null;
}

/** Rounds away floating point noise such as 0.30000000000000004. */
export function cleanNumber(value: number, decimals = 6): number {
  const factor = 10 ** decimals;
  return Math.round(value * factor) / factor;
}

const FRACTION_GLYPHS: ReadonlyArray<[number, string]> = [
  [1 / 8, '⅛'],
  [1 / 4, '¼'],
  [1 / 3, '⅓'],
  [3 / 8, '⅜'],
  [1 / 2, '½'],
  [5 / 8, '⅝'],
  [2 / 3, '⅔'],
  [3 / 4, '¾'],
  [7 / 8, '⅞'],
];

export type NumberStyle = 'fraction' | 'decimal';

function formatDecimal(value: number, maxDecimals: number, decimalSeparator: string): string {
  const rounded = cleanNumber(value, maxDecimals);
  let s = rounded.toFixed(maxDecimals);
  if (s.includes('.')) s = s.replace(/0+$/, '').replace(/\.$/, '');
  return decimalSeparator === '.' ? s : s.replace('.', decimalSeparator);
}

/**
 * Formats a quantity for display.
 * - `fraction` style shows common kitchen fractions (½, ⅓, ¾ …) when close.
 * - `decimal` style shows at most `maxDecimals` decimals.
 */
export function formatNumber(
  value: number,
  options: { style?: NumberStyle; decimalSeparator?: string; maxDecimals?: number } = {},
): string {
  const { style = 'fraction', decimalSeparator = '.', maxDecimals = 2 } = options;
  if (!Number.isFinite(value)) return '';
  const v = cleanNumber(value);
  if (Number.isInteger(v)) return String(v);

  if (style === 'fraction') {
    const whole = Math.floor(v);
    const frac = v - whole;
    // Tolerance keeps 0.33 → ⅓ but 0.4 → decimal.
    const tolerance = 0.02;
    if (frac < tolerance && whole > 0) return String(whole);
    if (1 - frac < tolerance) return String(whole + 1);
    for (const [f, glyph] of FRACTION_GLYPHS) {
      if (Math.abs(frac - f) < tolerance) return whole === 0 ? glyph : `${whole}${glyph}`;
    }
    // Small or awkward values fall back to decimals.
    const decimals = v < 1 ? 2 : 1;
    return formatDecimal(v, decimals, decimalSeparator);
  }

  return formatDecimal(v, maxDecimals, decimalSeparator);
}

/** Rounds metric amounts (g, ml) to practical precision. */
export function roundMetric(value: number): number {
  if (value >= 100) return Math.round(value);
  if (value >= 10) return cleanNumber(Math.round(value * 2) / 2, 1);
  return cleanNumber(Math.round(value * 10) / 10, 1);
}
