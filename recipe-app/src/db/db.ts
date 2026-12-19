import Dexie, { type EntityTable } from 'dexie';
import { normalizeRecipe } from '../lib/recipeModel';
import type {
  Category,
  CookingProgress,
  Draft,
  MealPlanEntry,
  Recipe,
  SettingRow,
  ShoppingGroup,
  ShoppingItem,
  StoredImage,
} from '../types';

export const DB_NAME = 'recipe-library';

export class RecipeDatabase extends Dexie {
  recipes!: EntityTable<Recipe, 'id'>;
  images!: EntityTable<StoredImage, 'id'>;
  categories!: EntityTable<Category, 'name'>;
  mealPlan!: EntityTable<MealPlanEntry, 'id'>;
  shoppingGroups!: EntityTable<ShoppingGroup, 'id'>;
  shoppingItems!: EntityTable<ShoppingItem, 'id'>;
  cookingProgress!: EntityTable<CookingProgress, 'recipeId'>;
  drafts!: EntityTable<Draft, 'key'>;
  settings!: EntityTable<SettingRow, 'key'>;

  constructor(name = DB_NAME) {
    super(name);

    /*
     * Schema history. Never edit an existing version: add a new one with an
     * upgrade function, so installed apps migrate without losing data.
     */

    // v1 – initial schema. Recipes stored a flat `ingredients` array.
    this.version(1).stores({
      recipes: 'id, title, createdAt, updatedAt, *categories, *tags',
      images: 'id',
      categories: 'name',
      mealPlan: 'id, date, recipeId',
      shoppingGroups: 'id, sourceKey, recipeId',
      shoppingItems: 'id, groupId',
      cookingProgress: 'recipeId',
      drafts: 'key',
      settings: 'key',
    });

    // v2 – ingredient groups, ranges and per-ingredient warnings; images indexed by creation.
    this.version(2)
      .stores({
        images: 'id, createdAt',
      })
      .upgrade(async (tx) => {
        await tx
          .table('recipes')
          .toCollection()
          .modify((recipe: Record<string, unknown>, ref: { value: unknown }) => {
            const normalized = normalizeRecipe(recipe);
            if (normalized) ref.value = normalized;
          });
      });
  }
}

export const db = new RecipeDatabase();
