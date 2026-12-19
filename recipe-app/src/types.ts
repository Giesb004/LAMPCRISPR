/** Current version of the recipe document shape stored in IndexedDB and in backups. */
export const RECIPE_SCHEMA_VERSION = 2;

export type RecipeLanguage = 'nl' | 'en' | 'other';

export interface Ingredient {
  id: string;
  /** Ingredient name without quantity, unit or preparation note. */
  name: string;
  /** The line exactly as it was imported or typed. Never rewritten by conversions. */
  originalText: string;
  /** Normalised numeric quantity, or null when the line has none ("salt to taste"). */
  quantity: number | null;
  /** Upper bound of a range ("2–3 cloves"), otherwise null. */
  quantityMax: number | null;
  /** Unit as written or as converted (g, ml, el, tbsp, cloves …), or null. */
  unit: string | null;
  /** Preparation note such as "finely chopped". */
  note: string | null;
  /** Whether quantities follow the serving calculator. */
  scalable: boolean;
  /** Human-readable reason this line needs review, if any. */
  warning: string | null;
}

export interface IngredientGroup {
  id: string;
  /** Optional heading such as "Sauce" or "Voor het deeg". */
  name: string | null;
  ingredients: Ingredient[];
}

export interface Step {
  id: string;
  text: string;
}

export interface Recipe {
  id: string;
  schemaVersion: number;
  title: string;
  language: RecipeLanguage | null;
  /** Original number of servings; null when unknown (scaling disabled). */
  servings: number | null;
  /** Times in minutes. */
  prepTime: number | null;
  cookTime: number | null;
  totalTime: number | null;
  ingredientGroups: IngredientGroup[];
  steps: Step[];
  notes: string;
  /** Reference to a row in the images table. */
  imageId: string | null;
  categories: string[];
  tags: string[];
  favorite: boolean;
  createdAt: number;
  updatedAt: number;
}

export interface StoredImage {
  /** SHA-256 of the encoded image bytes, so identical images are stored once. */
  id: string;
  blob: Blob;
  mimeType: string;
  width: number;
  height: number;
  size: number;
  createdAt: number;
}

export interface Category {
  name: string;
  createdAt: number;
}

export interface MealPlanEntry {
  id: string;
  /** Local calendar date, YYYY-MM-DD. */
  date: string;
  recipeId: string;
  servings: number;
  order: number;
  createdAt: number;
}

export interface ShoppingGroup {
  id: string;
  /** Recipe the group was generated from; null for the manual items group. */
  recipeId: string | null;
  title: string;
  /** Extra context such as "Mon 21 Dec" or "4 servings". */
  subtitle: string | null;
  /** Identifies the origin (plan entry or recipe) to avoid duplicates on regeneration. */
  sourceKey: string | null;
  manual: boolean;
  order: number;
  createdAt: number;
}

export interface ShoppingItem {
  id: string;
  groupId: string;
  text: string;
  checked: boolean;
  manual: boolean;
  order: number;
  createdAt: number;
}

export interface CookingProgress {
  recipeId: string;
  checkedIngredients: string[];
  checkedSteps: string[];
  currentStep: number;
  servings: number | null;
  stepMode: boolean;
  updatedAt: number;
}

export interface Draft {
  key: string;
  recipe: Recipe;
  /** Source text of an import, kept so it can be reviewed again. */
  sourceText: string | null;
  warnings: string[];
  updatedAt: number;
}

export interface SettingRow {
  key: string;
  value: unknown;
}

export type ThemePreference = 'system' | 'light' | 'dark';
