import type { Recipe } from '../types';
import { allIngredients } from './recipeModel';

export function normalizeTitle(title: string): string {
  return title
    .toLowerCase()
    .normalize('NFKD')
    .replace(/[\u0300-\u036f]/g, '')
    .replace(/[^a-z0-9]+/g, ' ')
    .trim();
}

function bigrams(s: string): Map<string, number> {
  const m = new Map<string, number>();
  const t = s.replace(/\s+/g, '');
  for (let i = 0; i < t.length - 1; i++) {
    const bg = t.slice(i, i + 2);
    m.set(bg, (m.get(bg) ?? 0) + 1);
  }
  return m;
}

/** Sørensen–Dice coefficient over character bigrams. */
export function diceSimilarity(a: string, b: string): number {
  if (a === b) return 1;
  const A = bigrams(a);
  const B = bigrams(b);
  let total = 0;
  for (const v of A.values()) total += v;
  for (const v of B.values()) total += v;
  if (total === 0) return 0;
  let overlap = 0;
  for (const [k, v] of A) overlap += Math.min(v, B.get(k) ?? 0);
  return (2 * overlap) / total;
}

function ingredientKeys(recipe: Pick<Recipe, 'ingredientGroups'>): Set<string> {
  return new Set(
    allIngredients(recipe)
      .map((i) => normalizeTitle(i.name))
      .filter(Boolean),
  );
}

export interface DuplicateMatch {
  recipe: Recipe;
  reason: 'title' | 'ingredients';
}

/**
 * Finds existing recipes that look like the candidate. Used only to warn the
 * user; recipes are never merged, overwritten or deleted automatically.
 */
export function findPossibleDuplicates(candidate: Recipe, existing: Recipe[]): DuplicateMatch[] {
  const title = normalizeTitle(candidate.title);
  const keys = ingredientKeys(candidate);
  const matches: DuplicateMatch[] = [];
  for (const recipe of existing) {
    if (recipe.id === candidate.id) continue;
    const other = normalizeTitle(recipe.title);
    if (title && other && (title === other || diceSimilarity(title, other) >= 0.85)) {
      matches.push({ recipe, reason: 'title' });
      continue;
    }
    const otherKeys = ingredientKeys(recipe);
    if (keys.size >= 3 && otherKeys.size >= 3) {
      let shared = 0;
      for (const k of keys) if (otherKeys.has(k)) shared++;
      const jaccard = shared / (keys.size + otherKeys.size - shared);
      if (jaccard >= 0.8) matches.push({ recipe, reason: 'ingredients' });
    }
  }
  return matches;
}
