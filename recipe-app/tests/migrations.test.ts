import 'fake-indexeddb/auto';
import Dexie from 'dexie';
import { afterEach, describe, expect, it } from 'vitest';
import { RecipeDatabase } from '../src/db/db';
import { RECIPE_SCHEMA_VERSION } from '../src/types';

const NAME = 'migration-test';

afterEach(async () => {
  await Dexie.delete(NAME);
});

describe('database migrations', () => {
  it('upgrades v1 recipes to the current schema without losing data', async () => {
    // Create a database exactly as version 1 of the app did.
    const legacy = new Dexie(NAME);
    legacy.version(1).stores({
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
    await legacy.open();
    await legacy.table('recipes').add({
      id: 'r1',
      title: 'Soep',
      servings: 4,
      ingredients: [{ id: 'i1', name: 'tomaten', originalText: '1 kg tomaten', quantity: 1, unit: 'kg' }],
      steps: ['Kook de tomaten.'],
      categories: ['Soep'],
      tags: [],
      favorite: true,
      createdAt: 1000,
      updatedAt: 2000,
    });
    await legacy.table('mealPlan').add({ id: 'm1', date: '2026-12-21', recipeId: 'r1', servings: 2, order: 0, createdAt: 1 });
    legacy.close();

    const db = new RecipeDatabase(NAME);
    await db.open();
    const recipe = await db.recipes.get('r1');
    expect(recipe).toBeDefined();
    expect(recipe?.schemaVersion).toBe(RECIPE_SCHEMA_VERSION);
    expect(recipe?.title).toBe('Soep');
    expect(recipe?.favorite).toBe(true);
    expect(recipe?.ingredientGroups).toHaveLength(1);
    expect(recipe?.ingredientGroups[0].ingredients[0]).toMatchObject({
      id: 'i1',
      name: 'tomaten',
      quantity: 1,
      quantityMax: null,
      unit: 'kg',
      scalable: true,
    });
    expect(recipe?.steps[0].text).toBe('Kook de tomaten.');
    expect(recipe?.createdAt).toBe(1000);
    expect(await db.mealPlan.count()).toBe(1);
    expect(db.verno).toBe(2);
    db.close();
  });

  it('opens a fresh database at the latest version', async () => {
    const db = new RecipeDatabase(NAME);
    await db.open();
    expect(db.verno).toBe(2);
    expect(db.tables.map((t) => t.name).sort()).toEqual(
      ['categories', 'cookingProgress', 'drafts', 'images', 'mealPlan', 'recipes', 'settings', 'shoppingGroups', 'shoppingItems'].sort(),
    );
    db.close();
  });
});
