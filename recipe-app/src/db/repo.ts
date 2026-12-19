/**
 * All persistent reads and writes go through these functions.
 * Multi-table changes run in Dexie transactions so they are atomic.
 */
import { db } from './db';
import {
  BackupError,
  createBackupZip,
  planRecipeMerge,
  readBackupZip,
  type BackupContent,
  type ConflictPolicy,
  type ValidatedBackup,
} from '../lib/backup';
import { findPossibleDuplicates, type DuplicateMatch } from '../lib/duplicates';
import { UserFacingError } from '../lib/errors';
import { createId } from '../lib/ids';
import { hashBytes, processCoverImage } from '../lib/image';
import { normalizeRecipe } from '../lib/recipeModel';
import { shoppingLinesForRecipe } from '../lib/shoppingList';
import type {
  CookingProgress,
  Draft,
  MealPlanEntry,
  Recipe,
  ShoppingGroup,
  ShoppingItem,
  StoredImage,
} from '../types';
import { RECIPE_SCHEMA_VERSION } from '../types';

/* ------------------------------------------------------------------ */
/* Settings                                                            */
/* ------------------------------------------------------------------ */

export async function getSetting<T>(key: string, fallback: T): Promise<T> {
  const row = await db.settings.get(key);
  return row === undefined ? fallback : (row.value as T);
}

export async function setSetting(key: string, value: unknown): Promise<void> {
  await db.settings.put({ key, value });
}

/* ------------------------------------------------------------------ */
/* Images                                                              */
/* ------------------------------------------------------------------ */

/** Processes and stores an image; identical images are stored only once. */
export async function saveImage(file: Blob): Promise<string> {
  const processed = await processCoverImage(file);
  const bytes = await processed.blob.arrayBuffer();
  const id = await hashBytes(bytes);
  const existing = await db.images.get(id);
  if (!existing) {
    await db.images.put({
      id,
      blob: processed.blob,
      mimeType: processed.mimeType,
      width: processed.width,
      height: processed.height,
      size: processed.blob.size,
      createdAt: Date.now(),
    });
  }
  return id;
}

/** Deletes images that no recipe or draft refers to. */
export async function cleanupOrphanImages(): Promise<number> {
  return db.transaction('rw', db.images, db.recipes, db.drafts, async () => {
    const used = new Set<string>();
    await db.recipes.each((r) => {
      if (r.imageId) used.add(r.imageId);
    });
    await db.drafts.each((d) => {
      if (d.recipe.imageId) used.add(d.recipe.imageId);
    });
    const orphans = (await db.images.toCollection().primaryKeys()).filter((id) => !used.has(id));
    await db.images.bulkDelete(orphans);
    return orphans.length;
  });
}

/* ------------------------------------------------------------------ */
/* Recipes                                                             */
/* ------------------------------------------------------------------ */

function prepareForSave(recipe: Recipe): Recipe {
  const normalized = normalizeRecipe({ ...recipe, updatedAt: Date.now() });
  if (!normalized) throw new UserFacingError('This recipe could not be saved because it is incomplete.');
  // Drop empty ingredient lines and steps the user left blank.
  normalized.ingredientGroups = normalized.ingredientGroups
    .map((g) => ({ ...g, ingredients: g.ingredients.filter((i) => i.name.trim() || i.originalText.trim()) }))
    .filter((g, _idx, all) => g.ingredients.length > 0 || g.name || all.length === 1);
  normalized.steps = normalized.steps.filter((s) => s.text.trim());
  normalized.schemaVersion = RECIPE_SCHEMA_VERSION;
  return normalized;
}

export async function findDuplicatesFor(recipe: Recipe): Promise<DuplicateMatch[]> {
  const all = await db.recipes.toArray();
  return findPossibleDuplicates(recipe, all);
}

/** Saves (creates or updates) a recipe and registers its categories. */
export async function saveRecipe(recipe: Recipe, draftKey?: string): Promise<Recipe> {
  if (!recipe.title.trim()) throw new UserFacingError('Give the recipe a title before saving.');
  const toSave = prepareForSave(recipe);
  await db.transaction('rw', db.recipes, db.categories, db.drafts, async () => {
    const existing = await db.recipes.get(toSave.id);
    if (existing) toSave.createdAt = existing.createdAt;
    await db.recipes.put(toSave);
    for (const name of toSave.categories) {
      if (!(await db.categories.get(name))) await db.categories.put({ name, createdAt: Date.now() });
    }
    if (draftKey) await db.drafts.delete(draftKey);
  });
  void cleanupOrphanImages().catch(() => undefined);
  return toSave;
}

export async function setFavorite(id: string, favorite: boolean): Promise<void> {
  await db.recipes.update(id, { favorite, updatedAt: Date.now() });
}

export async function setRecipeServings(id: string, servings: number): Promise<void> {
  await db.recipes.update(id, { servings, updatedAt: Date.now() });
}

export async function duplicateRecipe(id: string): Promise<Recipe> {
  const original = await db.recipes.get(id);
  if (!original) throw new UserFacingError('This recipe no longer exists.');
  const now = Date.now();
  const copy: Recipe = {
    ...structuredClone(original),
    id: createId(),
    title: `${original.title} (copy)`,
    favorite: false,
    createdAt: now,
    updatedAt: now,
  };
  copy.ingredientGroups = copy.ingredientGroups.map((g) => ({
    ...g,
    id: createId(),
    ingredients: g.ingredients.map((i) => ({ ...i, id: createId() })),
  }));
  copy.steps = copy.steps.map((s) => ({ ...s, id: createId() }));
  await db.recipes.add(copy);
  return copy;
}

/** Permanently deletes a recipe with its plan entries, progress, draft and unused image. */
export async function deleteRecipe(id: string): Promise<void> {
  await db.transaction('rw', [db.recipes, db.mealPlan, db.cookingProgress, db.drafts, db.images], async () => {
    const recipe = await db.recipes.get(id);
    await db.recipes.delete(id);
    await db.mealPlan.where('recipeId').equals(id).delete();
    await db.cookingProgress.delete(id);
    await db.drafts.delete(`edit:${id}`);
    if (recipe?.imageId) {
      const stillUsed = await db.recipes.filter((r) => r.imageId === recipe.imageId).count();
      const inDraft = await db.drafts.filter((d) => d.recipe.imageId === recipe.imageId).count();
      if (!stillUsed && !inDraft) await db.images.delete(recipe.imageId);
    }
  });
}

/* ------------------------------------------------------------------ */
/* Categories                                                          */
/* ------------------------------------------------------------------ */

export async function addCategory(name: string): Promise<void> {
  const clean = name.trim();
  if (!clean) return;
  await db.categories.put({ name: clean, createdAt: Date.now() });
}

export async function renameCategory(from: string, to: string): Promise<void> {
  const clean = to.trim();
  if (!clean || clean === from) return;
  await db.transaction('rw', db.categories, db.recipes, async () => {
    await db.categories.delete(from);
    await db.categories.put({ name: clean, createdAt: Date.now() });
    await db.recipes
      .where('categories')
      .equals(from)
      .modify((r) => {
        r.categories = Array.from(new Set(r.categories.map((c) => (c === from ? clean : c))));
      });
  });
}

/** Removes a category; recipes keep everything else. */
export async function deleteCategory(name: string): Promise<void> {
  await db.transaction('rw', db.categories, db.recipes, async () => {
    await db.categories.delete(name);
    await db.recipes
      .where('categories')
      .equals(name)
      .modify((r) => {
        r.categories = r.categories.filter((c) => c !== name);
      });
  });
}

/* ------------------------------------------------------------------ */
/* Drafts                                                              */
/* ------------------------------------------------------------------ */

export async function saveDraft(draft: Omit<Draft, 'updatedAt'>): Promise<void> {
  await db.drafts.put({ ...draft, updatedAt: Date.now() });
}

export async function deleteDraft(key: string): Promise<void> {
  await db.drafts.delete(key);
}

/* ------------------------------------------------------------------ */
/* Cooking progress                                                    */
/* ------------------------------------------------------------------ */

export async function saveCookingProgress(progress: CookingProgress): Promise<void> {
  await db.cookingProgress.put({ ...progress, updatedAt: Date.now() });
}

export async function resetCookingProgress(recipeId: string): Promise<void> {
  await db.cookingProgress.delete(recipeId);
}

/* ------------------------------------------------------------------ */
/* Week planner                                                        */
/* ------------------------------------------------------------------ */

export async function addToPlan(date: string, recipeId: string, servings: number): Promise<void> {
  const count = await db.mealPlan.where('date').equals(date).count();
  await db.mealPlan.add({ id: createId(), date, recipeId, servings, order: count, createdAt: Date.now() });
}

export async function updatePlanEntry(id: string, changes: Partial<Pick<MealPlanEntry, 'servings' | 'recipeId'>>): Promise<void> {
  await db.mealPlan.update(id, changes);
}

export async function removePlanEntry(id: string): Promise<void> {
  await db.mealPlan.delete(id);
}

/* ------------------------------------------------------------------ */
/* Shopping list                                                       */
/* ------------------------------------------------------------------ */

const MANUAL_GROUP_KEY = 'manual';

async function nextGroupOrder(): Promise<number> {
  const last = await db.shoppingGroups.toArray();
  return last.reduce((max, g) => Math.max(max, g.order + 1), 0);
}

export interface ShoppingSource {
  recipe: Recipe;
  servings: number | null;
  subtitle: string | null;
  sourceKey: string;
}

/**
 * Adds one group per source recipe. Regenerating a source that is already on
 * the list replaces its group but keeps the check marks of unchanged lines.
 */
export async function addRecipesToShoppingList(sources: ShoppingSource[]): Promise<{ added: number; updated: number }> {
  let added = 0;
  let updated = 0;
  await db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    let order = await nextGroupOrder();
    for (const source of sources) {
      const lines = shoppingLinesForRecipe(source.recipe, source.servings);
      const existing = await db.shoppingGroups.where('sourceKey').equals(source.sourceKey).first();
      const now = Date.now();
      let groupId: string;
      let checkedTexts = new Set<string>();
      if (existing) {
        groupId = existing.id;
        const oldItems = await db.shoppingItems.where('groupId').equals(groupId).toArray();
        checkedTexts = new Set(oldItems.filter((i) => i.checked && !i.manual).map((i) => i.text));
        await db.shoppingItems.bulkDelete(oldItems.filter((i) => !i.manual).map((i) => i.id));
        await db.shoppingGroups.update(groupId, { title: source.recipe.title, subtitle: source.subtitle });
        updated++;
      } else {
        groupId = createId();
        const group: ShoppingGroup = {
          id: groupId,
          recipeId: source.recipe.id,
          title: source.recipe.title,
          subtitle: source.subtitle,
          sourceKey: source.sourceKey,
          manual: false,
          order: order++,
          createdAt: now,
        };
        await db.shoppingGroups.add(group);
        added++;
      }
      await db.shoppingItems.bulkAdd(
        lines.map((text, i) => ({
          id: createId(),
          groupId,
          text,
          checked: checkedTexts.has(text),
          manual: false,
          order: i,
          createdAt: now,
        })),
      );
    }
  });
  return { added, updated };
}

export async function addManualShoppingItem(text: string): Promise<void> {
  const clean = text.trim();
  if (!clean) return;
  await db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    let group = await db.shoppingGroups.where('sourceKey').equals(MANUAL_GROUP_KEY).first();
    if (!group) {
      group = {
        id: createId(),
        recipeId: null,
        title: 'Extra items',
        subtitle: null,
        sourceKey: MANUAL_GROUP_KEY,
        manual: true,
        order: -1,
        createdAt: Date.now(),
      };
      await db.shoppingGroups.add(group);
    }
    const count = await db.shoppingItems.where('groupId').equals(group.id).count();
    await db.shoppingItems.add({
      id: createId(),
      groupId: group.id,
      text: clean,
      checked: false,
      manual: true,
      order: count,
      createdAt: Date.now(),
    });
  });
}

export async function updateShoppingItem(id: string, changes: Partial<Pick<ShoppingItem, 'text' | 'checked'>>): Promise<void> {
  await db.shoppingItems.update(id, changes);
}

export async function removeShoppingItem(id: string): Promise<void> {
  await db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    const item = await db.shoppingItems.get(id);
    await db.shoppingItems.delete(id);
    if (item) {
      const left = await db.shoppingItems.where('groupId').equals(item.groupId).count();
      const group = await db.shoppingGroups.get(item.groupId);
      if (left === 0 && group?.manual) await db.shoppingGroups.delete(group.id);
    }
  });
}

export async function removeShoppingGroup(groupId: string): Promise<void> {
  await db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    await db.shoppingItems.where('groupId').equals(groupId).delete();
    await db.shoppingGroups.delete(groupId);
  });
}

export async function clearCheckedShoppingItems(): Promise<number> {
  return db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    const checked = await db.shoppingItems.filter((i) => i.checked).toArray();
    await db.shoppingItems.bulkDelete(checked.map((i) => i.id));
    // Remove groups that became empty.
    const groups = await db.shoppingGroups.toArray();
    for (const g of groups) {
      if ((await db.shoppingItems.where('groupId').equals(g.id).count()) === 0) await db.shoppingGroups.delete(g.id);
    }
    return checked.length;
  });
}

export async function uncheckAllShoppingItems(): Promise<void> {
  await db.shoppingItems.toCollection().modify({ checked: false });
}

export async function clearShoppingList(): Promise<void> {
  await db.transaction('rw', db.shoppingGroups, db.shoppingItems, async () => {
    await db.shoppingItems.clear();
    await db.shoppingGroups.clear();
  });
}

/* ------------------------------------------------------------------ */
/* Backup and restore                                                  */
/* ------------------------------------------------------------------ */

export async function exportBackup(appVersion: string): Promise<{ blob: Blob; fileName: string; recipeCount: number }> {
  const tables = [db.recipes, db.categories, db.mealPlan, db.shoppingGroups, db.shoppingItems, db.cookingProgress, db.settings, db.images];
  // One read transaction gives a consistent snapshot.
  const [recipes, categories, mealPlan, shoppingGroups, shoppingItems, cookingProgress, settings, storedImages] = await db.transaction(
    'r',
    tables,
    () =>
      Promise.all([
        db.recipes.toArray(),
        db.categories.toArray(),
        db.mealPlan.toArray(),
        db.shoppingGroups.toArray(),
        db.shoppingItems.toArray(),
        db.cookingProgress.toArray(),
        db.settings.toArray(),
        db.images.toArray(),
      ]),
  );
  // Blob bytes are read after the transaction (awaiting non-Dexie promises would end it).
  const images = await Promise.all(
    storedImages.map(async (img) => ({
      meta: { id: img.id, mimeType: img.mimeType, width: img.width, height: img.height, size: img.size, createdAt: img.createdAt },
      bytes: new Uint8Array(await img.blob.arrayBuffer()),
    })),
  );
  const zip = createBackupZip(
    { recipes, categories, mealPlan, shoppingGroups, shoppingItems, cookingProgress, settings, images },
    appVersion,
  );
  const date = new Date();
  const stamp = `${date.getFullYear()}-${String(date.getMonth() + 1).padStart(2, '0')}-${String(date.getDate()).padStart(2, '0')}`;
  return {
    blob: new Blob([zip as Uint8Array<ArrayBuffer>], { type: 'application/zip' }),
    fileName: `recipe-library-backup-${stamp}.zip`,
    recipeCount: recipes.length,
  };
}

export async function markBackupDone(): Promise<void> {
  await setSetting('lastBackupAt', Date.now());
}

export async function inspectBackupFile(file: Blob): Promise<ValidatedBackup> {
  if (file.size === 0) throw new BackupError('The selected file is empty.');
  const bytes = new Uint8Array(await file.arrayBuffer());
  return readBackupZip(bytes);
}

export interface RestoreSummary {
  recipesAdded: number;
  recipesUpdated: number;
  recipesCopied: number;
  recipesSkipped: number;
  planEntries: number;
  shoppingItems: number;
}

function imageRecords(content: BackupContent): StoredImage[] {
  return content.images.map(({ meta, bytes }) => ({
    ...meta,
    blob: new Blob([bytes as Uint8Array<ArrayBuffer>], { type: meta.mimeType }),
  }));
}

const ALL_TABLES = () => [
  db.recipes,
  db.images,
  db.categories,
  db.mealPlan,
  db.shoppingGroups,
  db.shoppingItems,
  db.cookingProgress,
  db.drafts,
  db.settings,
];

/** Replaces all data with the backup in one atomic transaction. */
export async function restoreReplace(backup: ValidatedBackup): Promise<RestoreSummary> {
  const { content } = backup;
  const images = imageRecords(content);
  await db.transaction('rw', ALL_TABLES(), async () => {
    const keep = await db.settings.toArray();
    await Promise.all(ALL_TABLES().map((t) => t.clear()));
    await db.images.bulkPut(images);
    await db.recipes.bulkPut(content.recipes);
    await db.categories.bulkPut(content.categories);
    await db.mealPlan.bulkPut(content.mealPlan);
    await db.shoppingGroups.bulkPut(content.shoppingGroups);
    await db.shoppingItems.bulkPut(content.shoppingItems);
    await db.cookingProgress.bulkPut(content.cookingProgress);
    // Device-specific settings (such as the last backup date) are kept.
    const restoredKeys = new Set(content.settings.map((s) => s.key));
    await db.settings.bulkPut([...keep.filter((s) => !restoredKeys.has(s.key)), ...content.settings]);
  });
  return {
    recipesAdded: content.recipes.length,
    recipesUpdated: 0,
    recipesCopied: 0,
    recipesSkipped: 0,
    planEntries: content.mealPlan.length,
    shoppingItems: content.shoppingItems.length,
  };
}

/** Merges a backup into existing data in one atomic transaction. Never deletes existing data. */
export async function restoreMerge(backup: ValidatedBackup, policy: ConflictPolicy): Promise<RestoreSummary> {
  const { content } = backup;
  const images = imageRecords(content);
  let summary: RestoreSummary = {
    recipesAdded: 0,
    recipesUpdated: 0,
    recipesCopied: 0,
    recipesSkipped: 0,
    planEntries: 0,
    shoppingItems: 0,
  };
  await db.transaction('rw', ALL_TABLES(), async () => {
    const existing = await db.recipes.toArray();
    const plan = planRecipeMerge(existing, content.recipes, policy);
    const existingImages = new Set(await db.images.toCollection().primaryKeys());
    await db.images.bulkPut(images.filter((i) => !existingImages.has(i.id)));
    await db.recipes.bulkPut(plan.recipesToPut);
    for (const c of content.categories) {
      if (!(await db.categories.get(c.name))) await db.categories.put(c);
    }
    for (const r of plan.recipesToPut) {
      for (const name of r.categories) {
        if (!(await db.categories.get(name))) await db.categories.put({ name, createdAt: Date.now() });
      }
    }

    let planEntries = 0;
    const existingPlan = new Set(await db.mealPlan.toCollection().primaryKeys());
    for (const entry of content.mealPlan) {
      if (existingPlan.has(entry.id)) continue;
      const recipeId = plan.idMap.get(entry.recipeId);
      if (!recipeId) continue;
      await db.mealPlan.put({ ...entry, recipeId });
      planEntries++;
    }

    const existingGroups = new Set(await db.shoppingGroups.toCollection().primaryKeys());
    const existingItems = new Set(await db.shoppingItems.toCollection().primaryKeys());
    const addedGroups = new Set<string>();
    for (const g of content.shoppingGroups) {
      if (existingGroups.has(g.id)) continue;
      // Keep a single manual items group.
      if (g.manual && g.sourceKey === MANUAL_GROUP_KEY && (await db.shoppingGroups.where('sourceKey').equals(MANUAL_GROUP_KEY).count())) {
        const manual = await db.shoppingGroups.where('sourceKey').equals(MANUAL_GROUP_KEY).first();
        if (manual) {
          for (const item of content.shoppingItems.filter((i) => i.groupId === g.id && !existingItems.has(i.id))) {
            await db.shoppingItems.put({ ...item, groupId: manual.id });
          }
        }
        continue;
      }
      await db.shoppingGroups.put({ ...g, recipeId: g.recipeId ? (plan.idMap.get(g.recipeId) ?? g.recipeId) : null });
      addedGroups.add(g.id);
    }
    let shoppingItems = 0;
    for (const item of content.shoppingItems) {
      if (existingItems.has(item.id) || !addedGroups.has(item.groupId)) continue;
      await db.shoppingItems.put(item);
      shoppingItems++;
    }

    for (const progress of content.cookingProgress) {
      const recipeId = plan.idMap.get(progress.recipeId);
      if (recipeId && !(await db.cookingProgress.get(recipeId))) await db.cookingProgress.put({ ...progress, recipeId });
    }

    summary = {
      recipesAdded: plan.added,
      recipesUpdated: plan.updated,
      recipesCopied: plan.copied,
      recipesSkipped: plan.skippedIdentical + plan.skippedDuplicates + plan.keptExisting,
      planEntries,
      shoppingItems,
    };
  });
  return summary;
}

/** Deletes every record in the app database (used by "Reset application data"). */
export async function resetAllData(): Promise<void> {
  await db.transaction('rw', ALL_TABLES(), async () => {
    await Promise.all(ALL_TABLES().map((t) => t.clear()));
  });
}

