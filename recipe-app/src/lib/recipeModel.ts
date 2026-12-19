/**
 * Normalisation of recipe documents from older schema versions, backups or
 * drafts into the current shape. Unknown or invalid fields fall back to safe
 * defaults; nothing is invented.
 */
import type { Ingredient, IngredientGroup, Recipe, RecipeLanguage, Step } from '../types';
import { RECIPE_SCHEMA_VERSION } from '../types';
import { createId } from './ids';

type Obj = Record<string, unknown>;

const isObj = (v: unknown): v is Obj => typeof v === 'object' && v !== null && !Array.isArray(v);
const str = (v: unknown, fallback = ''): string => (typeof v === 'string' ? v : fallback);
const strOrNull = (v: unknown): string | null => (typeof v === 'string' && v.trim() !== '' ? v : null);
const num = (v: unknown): number | null => (typeof v === 'number' && Number.isFinite(v) ? v : null);
const posNum = (v: unknown): number | null => {
  const n = num(v);
  return n !== null && n > 0 ? n : null;
};
const strArray = (v: unknown): string[] =>
  Array.isArray(v) ? Array.from(new Set(v.filter((x): x is string => typeof x === 'string' && x.trim() !== '').map((x) => x.trim()))) : [];

function normalizeIngredient(v: unknown): Ingredient | null {
  if (!isObj(v)) return null;
  const name = str(v.name).trim();
  const originalText = str(v.originalText, str(v.text, name)).trim();
  if (!name && !originalText) return null;
  const quantity = num(v.quantity);
  const quantityMax = num(v.quantityMax);
  return {
    id: str(v.id) || createId(),
    name,
    originalText: originalText || name,
    quantity,
    quantityMax: quantity !== null && quantityMax !== null && quantityMax > quantity ? quantityMax : null,
    unit: strOrNull(v.unit),
    note: strOrNull(v.note),
    scalable: typeof v.scalable === 'boolean' ? v.scalable : true,
    warning: strOrNull(v.warning),
  };
}

function normalizeGroups(v: Obj): IngredientGroup[] {
  // Schema v1 stored a flat `ingredients` array.
  const source: unknown[] = Array.isArray(v.ingredientGroups)
    ? v.ingredientGroups
    : Array.isArray(v.ingredients)
      ? [{ name: null, ingredients: v.ingredients }]
      : [];
  const groups = source.filter(isObj).map((g) => ({
    id: str(g.id) || createId(),
    name: strOrNull(g.name),
    ingredients: (Array.isArray(g.ingredients) ? g.ingredients : [])
      .map(normalizeIngredient)
      .filter((i): i is Ingredient => i !== null),
  }));
  return groups.length ? groups : [{ id: createId(), name: null, ingredients: [] }];
}

function normalizeSteps(v: unknown): Step[] {
  if (!Array.isArray(v)) return [];
  return v
    .map((s): Step | null => {
      if (typeof s === 'string') return s.trim() ? { id: createId(), text: s.trim() } : null;
      if (isObj(s) && typeof s.text === 'string' && s.text.trim()) return { id: str(s.id) || createId(), text: s.text };
      return null;
    })
    .filter((s): s is Step => s !== null);
}

function normalizeLanguage(v: unknown): RecipeLanguage | null {
  return v === 'nl' || v === 'en' || v === 'other' ? v : null;
}

/** Returns a recipe in the current schema, or null if the value is not a recipe. */
export function normalizeRecipe(value: unknown): Recipe | null {
  if (!isObj(value)) return null;
  const id = str(value.id);
  if (!id) return null;
  const now = Date.now();
  const createdAt = num(value.createdAt) ?? now;
  return {
    id,
    schemaVersion: RECIPE_SCHEMA_VERSION,
    title: str(value.title).trim(),
    language: normalizeLanguage(value.language),
    servings: posNum(value.servings),
    prepTime: posNum(value.prepTime),
    cookTime: posNum(value.cookTime),
    totalTime: posNum(value.totalTime),
    ingredientGroups: normalizeGroups(value),
    steps: normalizeSteps(value.steps),
    notes: str(value.notes),
    imageId: strOrNull(value.imageId),
    categories: strArray(value.categories),
    tags: strArray(value.tags),
    favorite: value.favorite === true,
    createdAt,
    updatedAt: num(value.updatedAt) ?? createdAt,
  };
}

export function allIngredients(recipe: Pick<Recipe, 'ingredientGroups'>): Ingredient[] {
  return recipe.ingredientGroups.flatMap((g) => g.ingredients);
}

export function recipeTotalTime(recipe: Pick<Recipe, 'prepTime' | 'cookTime' | 'totalTime'>): number | null {
  if (recipe.totalTime) return recipe.totalTime;
  if (recipe.prepTime || recipe.cookTime) return (recipe.prepTime ?? 0) + (recipe.cookTime ?? 0);
  return null;
}
