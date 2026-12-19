import type { Ingredient } from '../types';
import { createId } from './ids';
import { parseLeadingQuantity } from './quantity';
import { convertToMetric, findUnit, matchLeadingUnit } from './units';

const BULLET_RE = /^\s*(?:[-–—•·*▪▫◦○●□■☐☑✓✔▢◻◼>]+|\d{1,2}[.)](?=\s+\D))\s*/;
const TO_TASTE_RE =
  /\b(to taste|as needed|as required|naar smaak|naar behoefte|indien nodig|optional|optioneel|eventueel|for serving|for garnish|om te serveren|ter garnering)\b/i;
const TO_TASTE_ONLY_RE = /\b(to taste|naar smaak|naar behoefte|as needed)\b/i;

export interface ParseIngredientOptions {
  /** Convert imperial / US units to metric (default true). */
  convertUnits?: boolean;
}

/** Removes list bullets and checkbox glyphs from the start of a line. */
export function stripBullet(line: string): string {
  return line.replace(BULLET_RE, '').trim();
}

function splitNote(rest: string): { name: string; note: string | null } {
  let name = rest.trim();
  const notes: string[] = [];

  // Parenthesised remarks: "(400 g)", "(fijngehakt)"
  name = name.replace(/\s*\(([^)]*)\)\s*/g, (_m, inner: string) => {
    if (inner.trim()) notes.push(inner.trim());
    return ' ';
  });
  name = name.replace(/\s{2,}/g, ' ').trim();

  // Comma-separated preparation note: "ui, fijngesneden"
  const comma = name.indexOf(',');
  if (comma > 0) {
    const after = name.slice(comma + 1).trim();
    name = name.slice(0, comma).trim();
    if (after) notes.unshift(after);
  }
  name = name.replace(/[,;:]+$/, '').trim();
  return { name, note: notes.length ? notes.join(', ') : null };
}

/**
 * Parses a single ingredient line into structured values.
 * The original text is always preserved; nothing is invented when the
 * line cannot be interpreted reliably.
 */
export function parseIngredient(line: string, options: ParseIngredientOptions = {}): Ingredient {
  const { convertUnits = true } = options;
  const originalText = line.trim();
  let text = stripBullet(originalText);
  const warnings: string[] = [];

  let quantity: number | null = null;
  let quantityMax: number | null = null;
  let unit: string | null = null;

  const q = parseLeadingQuantity(text);
  let unitMatched = false;
  if (q) {
    let rest = text.slice(q.length).replace(/^\s+/, '');
    // Multipacks: "2 x 400 g tomaten" keeps the pack size as part of the unit.
    const pack = /^[x×]\s*(\d+(?:[.,]\d+)?)\s*([a-zA-Z.]+)\b\.?\s*/.exec(rest);
    const u = pack ? null : matchLeadingUnit(rest);
    if (q.fromWord && !u) {
      // "a pinch" counts, but bare words like "one onion" do too; "a" alone before a noun means 1.
      quantity = q.quantity;
      text = rest.replace(/^(?:a|an|een)\s+/i, '');
    } else {
      quantity = q.quantity;
      quantityMax = q.quantityMax;
      if (pack) {
        unit = `× ${pack[1]} ${pack[2]}`;
        unitMatched = true;
        rest = rest.slice(pack[0].length);
      } else if (u) {
        unit = u.unit;
        unitMatched = true;
        rest = rest.slice(u.length).replace(/^\s+/, '');
      }
      if (q.ambiguous && q.alternative) {
        const def = findUnit(unit);
        const largeUnit = def && (def.id === 'kg' || def.id === 'l');
        if (largeUnit) {
          quantity = q.alternative.quantity;
          quantityMax = q.alternative.quantityMax;
        } else {
          warnings.push('Check the quantity: the separator could be a decimal or a thousands separator.');
        }
      }
      // English "2 cups of flour"
      rest = rest.replace(/^of\s+/i, '');
      text = rest;
    }
  }

  // Quantity written after the name: "zout 2 snufjes" or digits in an unexpected place.
  if (quantity === null && /\d/.test(text.replace(/\([^)]*\)/g, ''))) {
    warnings.push('A number was found but no quantity could be read at the start of the line.');
  }

  const { name, note } = splitNote(text);
  let finalName = name;
  if (!finalName && unitMatched && unit) {
    // "2 eieren" never reaches here, but "3 teentjes" without a name does.
    warnings.push('No ingredient name found.');
  }
  if (!finalName && !unit) finalName = text.trim();

  let scalable = true;
  if (TO_TASTE_ONLY_RE.test(originalText) && quantity === null) scalable = false;
  if (TO_TASTE_RE.test(originalText) && quantity === null) scalable = false;

  if (convertUnits && quantity !== null) {
    const conversion = convertToMetric(quantity, quantityMax, unit);
    if (conversion.warning) warnings.push(conversion.warning);
    quantity = conversion.quantity;
    quantityMax = conversion.quantityMax;
    unit = conversion.unit;
  }

  return {
    id: createId(),
    name: finalName,
    originalText,
    quantity,
    quantityMax,
    unit,
    note,
    scalable,
    warning: warnings.length ? warnings.join(' ') : null,
  };
}

/** Heuristic: does the line look like an ingredient rather than prose? */
export function looksLikeIngredient(line: string): boolean {
  const text = stripBullet(line);
  if (!text || text.length > 90) return false;
  const words = text.split(/\s+/).length;
  const q = parseLeadingQuantity(text);
  if (q && !q.fromWord) {
    // "1. Preheat the oven" style numbering is handled elsewhere; long sentences are steps.
    return words <= 14 && !/[.!?]$/.test(text.replace(/\b(?:tbsp|tsp|el|tl|gr|oz|lb|fl|pkg|c)\.$/i, ''));
  }
  if (q?.fromWord) {
    const rest = text.slice(q.length).trimStart();
    return Boolean(matchLeadingUnit(rest)) && words <= 10;
  }
  // Short lines without a quantity: "zout", "peper naar smaak", "salt and pepper".
  if (TO_TASTE_RE.test(text) && words <= 8) return true;
  return false;
}
