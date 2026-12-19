/**
 * Serving calculator and ingredient display.
 *
 * Scaled values are always derived from the stored original quantities:
 *   adjusted = original × selectedServings / originalServings
 * so repeated adjustments never compound rounding errors and never touch
 * the stored recipe.
 */
import type { Ingredient, Recipe, RecipeLanguage } from '../types';
import { cleanNumber, formatNumber } from './quantity';
import { findUnit, metricBaseOf, normalizeMetric } from './units';

export function scaleFactor(originalServings: number | null, selectedServings: number | null): number {
  if (!originalServings || !selectedServings || originalServings <= 0 || selectedServings <= 0) return 1;
  return selectedServings / originalServings;
}

export interface ScaledAmount {
  quantity: number | null;
  quantityMax: number | null;
  unit: string | null;
}

export function scaleIngredient(ingredient: Ingredient, factor: number): ScaledAmount {
  const { quantity, quantityMax, unit } = ingredient;
  if (quantity === null || !ingredient.scalable || factor === 1) {
    return { quantity, quantityMax, unit };
  }
  const scaledQ = cleanNumber(quantity * factor);
  const scaledMax = quantityMax === null ? null : cleanNumber(quantityMax * factor);
  const base = metricBaseOf(unit);
  if (base && (base.unit === 'g' || base.unit === 'ml') && /^(?:g|kg|ml|l)$/i.test(findUnit(unit)?.id ?? '')) {
    // Re-express between g ↔ kg and ml ↔ l with practical rounding.
    const n = normalizeMetric(scaledQ * base.factor, scaledMax === null ? null : scaledMax * base.factor, base.unit);
    const sameFamily = findUnit(n.unit)?.id === findUnit(unit)?.id;
    return { quantity: n.quantity, quantityMax: n.quantityMax, unit: sameFamily ? unit : n.unit };
  }
  return { quantity: scaledQ, quantityMax: scaledMax, unit };
}

export function decimalSeparatorFor(language: RecipeLanguage | null | undefined): string {
  return language === 'nl' ? ',' : '.';
}

export function formatAmount(amount: ScaledAmount, language: RecipeLanguage | null | undefined): string {
  if (amount.quantity === null) return '';
  const def = findUnit(amount.unit);
  const metric = def?.metricBase !== undefined;
  const opts = {
    style: metric ? ('decimal' as const) : ('fraction' as const),
    decimalSeparator: decimalSeparatorFor(language),
    maxDecimals: 2,
  };
  const q = formatNumber(amount.quantity, opts);
  const qty = amount.quantityMax !== null ? `${q}–${formatNumber(amount.quantityMax, opts)}` : q;
  return amount.unit ? `${qty} ${amount.unit}` : qty;
}

export interface DisplayIngredient {
  amount: string;
  name: string;
  note: string | null;
  /** Full line, e.g. "200 g bloem, gezeefd". */
  line: string;
}

export function displayIngredient(
  ingredient: Ingredient,
  factor: number,
  language: RecipeLanguage | null | undefined,
): DisplayIngredient {
  const amount = formatAmount(scaleIngredient(ingredient, factor), language);
  const name = ingredient.name || (amount ? '' : ingredient.originalText);
  const parts = [amount, name].filter(Boolean).join(' ');
  const line = ingredient.note ? `${parts}, ${ingredient.note}` : parts;
  return { amount, name, note: ingredient.note, line };
}

/** Whether the serving calculator can be used for this recipe. */
export function canScale(recipe: Pick<Recipe, 'servings'>): boolean {
  return typeof recipe.servings === 'number' && recipe.servings > 0;
}
