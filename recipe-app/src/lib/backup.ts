/**
 * Backup file format: a ZIP archive containing
 *   manifest.json   – format name, format version, app version, counts
 *   data.json       – all records except image bytes
 *   images/<id>.<ext> – original image files
 *
 * Everything is validated before anything is written to the database.
 */
import { strFromU8, strToU8, unzipSync, zipSync, type Zippable } from 'fflate';
import type {
  Category,
  CookingProgress,
  MealPlanEntry,
  Recipe,
  SettingRow,
  ShoppingGroup,
  ShoppingItem,
} from '../types';
import { isDateKey } from './dates';
import { findPossibleDuplicates, normalizeTitle } from './duplicates';
import { createId } from './ids';
import { allIngredients, normalizeRecipe } from './recipeModel';

export const BACKUP_FORMAT = 'recipe-library-backup';
export const BACKUP_FORMAT_VERSION = 1;
/** Settings that travel with a backup. Device-specific values stay on the device. */
export const BACKUP_SETTING_KEYS = ['theme', 'backupReminder', 'libraryView', 'librarySort'] as const;

export interface BackupImageMeta {
  id: string;
  mimeType: string;
  width: number;
  height: number;
  size: number;
  createdAt: number;
  file: string;
}

export interface BackupImage {
  meta: Omit<BackupImageMeta, 'file'>;
  bytes: Uint8Array;
}

export interface BackupContent {
  recipes: Recipe[];
  categories: Category[];
  mealPlan: MealPlanEntry[];
  shoppingGroups: ShoppingGroup[];
  shoppingItems: ShoppingItem[];
  cookingProgress: CookingProgress[];
  settings: SettingRow[];
  images: BackupImage[];
}

export interface BackupManifest {
  format: typeof BACKUP_FORMAT;
  formatVersion: number;
  appVersion: string;
  createdAt: string;
  counts: Record<string, number>;
}

export class BackupError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'BackupError';
  }
}

const EXT: Record<string, string> = {
  'image/webp': 'webp',
  'image/jpeg': 'jpg',
  'image/png': 'png',
};

export function createBackupZip(content: BackupContent, appVersion: string, now = new Date()): Uint8Array {
  const imageMeta: BackupImageMeta[] = content.images.map(({ meta }) => ({
    ...meta,
    file: `images/${meta.id}.${EXT[meta.mimeType] ?? 'bin'}`,
  }));
  const data = {
    recipes: content.recipes,
    categories: content.categories,
    mealPlan: content.mealPlan,
    shoppingGroups: content.shoppingGroups,
    shoppingItems: content.shoppingItems,
    cookingProgress: content.cookingProgress,
    settings: content.settings.filter((s) => (BACKUP_SETTING_KEYS as readonly string[]).includes(s.key)),
    images: imageMeta,
  };
  const manifest: BackupManifest = {
    format: BACKUP_FORMAT,
    formatVersion: BACKUP_FORMAT_VERSION,
    appVersion,
    createdAt: now.toISOString(),
    counts: {
      recipes: content.recipes.length,
      images: content.images.length,
      mealPlan: content.mealPlan.length,
      shoppingItems: content.shoppingItems.length,
    },
  };
  const files: Zippable = {
    'manifest.json': [strToU8(JSON.stringify(manifest, null, 2)), { level: 6 }],
    'data.json': [strToU8(JSON.stringify(data)), { level: 6 }],
  };
  content.images.forEach((img, i) => {
    // Images are already compressed; store them without recompression.
    files[imageMeta[i].file] = [img.bytes, { level: 0 }];
  });
  return zipSync(files);
}

type Obj = Record<string, unknown>;
const isObj = (v: unknown): v is Obj => typeof v === 'object' && v !== null && !Array.isArray(v);
const isStr = (v: unknown): v is string => typeof v === 'string' && v.length > 0;
const isNum = (v: unknown): v is number => typeof v === 'number' && Number.isFinite(v);

function arrayField(data: Obj, key: string): unknown[] {
  const v = data[key];
  if (v === undefined) return [];
  if (!Array.isArray(v)) throw new BackupError(`The backup is damaged: "${key}" is not a list.`);
  return v;
}

export interface ValidatedBackup {
  manifest: BackupManifest;
  content: BackupContent;
  warnings: string[];
}

async function sha256Hex(bytes: Uint8Array): Promise<string> {
  const digest = await crypto.subtle.digest('SHA-256', bytes as Uint8Array<ArrayBuffer>);
  return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, '0')).join('');
}

/** Reads and fully validates a backup file. Throws BackupError with a user-facing message. */
export async function readBackupZip(bytes: Uint8Array): Promise<ValidatedBackup> {
  let files: Record<string, Uint8Array>;
  try {
    files = unzipSync(bytes);
  } catch {
    throw new BackupError('This file is not a valid backup (it could not be opened as a ZIP archive).');
  }

  const manifestRaw = files['manifest.json'];
  const dataRaw = files['data.json'];
  if (!manifestRaw || !dataRaw) {
    throw new BackupError('This ZIP file is not a Recipe Library backup (manifest.json or data.json is missing).');
  }

  let manifest: unknown;
  let data: unknown;
  try {
    manifest = JSON.parse(strFromU8(manifestRaw));
    data = JSON.parse(strFromU8(dataRaw));
  } catch {
    throw new BackupError('The backup is damaged: its data could not be read.');
  }
  if (!isObj(manifest) || manifest.format !== BACKUP_FORMAT) {
    throw new BackupError('This ZIP file is not a Recipe Library backup.');
  }
  if (!isNum(manifest.formatVersion) || manifest.formatVersion < 1) {
    throw new BackupError('The backup has an unknown format version.');
  }
  if (manifest.formatVersion > BACKUP_FORMAT_VERSION) {
    throw new BackupError('This backup was made with a newer version of the app. Update the app (reload it while online) and try again.');
  }
  if (!isObj(data)) throw new BackupError('The backup is damaged: its data has an unexpected structure.');

  const warnings: string[] = [];

  // Images
  const images: BackupImage[] = [];
  for (const raw of arrayField(data, 'images')) {
    if (!isObj(raw) || !isStr(raw.id) || !isStr(raw.file) || !isStr(raw.mimeType)) {
      throw new BackupError('The backup is damaged: an image entry is invalid.');
    }
    const file = files[raw.file];
    if (!file) throw new BackupError(`The backup is incomplete: image file ${raw.file} is missing.`);
    if (!(raw.mimeType in EXT)) throw new BackupError('The backup contains an unsupported image type.');
    if ((await sha256Hex(file)) !== raw.id) {
      throw new BackupError(`The backup is damaged: image ${raw.file} does not match its checksum.`);
    }
    images.push({
      meta: {
        id: raw.id,
        mimeType: raw.mimeType,
        width: isNum(raw.width) ? raw.width : 0,
        height: isNum(raw.height) ? raw.height : 0,
        size: file.byteLength,
        createdAt: isNum(raw.createdAt) ? raw.createdAt : Date.now(),
      },
      bytes: file,
    });
  }
  const imageIds = new Set(images.map((i) => i.meta.id));

  // Recipes
  const recipes: Recipe[] = [];
  const recipeIds = new Set<string>();
  for (const raw of arrayField(data, 'recipes')) {
    const recipe = normalizeRecipe(raw);
    if (!recipe) throw new BackupError('The backup is damaged: a recipe entry is invalid.');
    if (recipeIds.has(recipe.id)) throw new BackupError('The backup is damaged: it contains the same recipe twice.');
    if (recipe.imageId && !imageIds.has(recipe.imageId)) {
      warnings.push(`The cover image of "${recipe.title || 'Untitled'}" is missing from the backup and will be left empty.`);
      recipe.imageId = null;
    }
    recipeIds.add(recipe.id);
    recipes.push(recipe);
  }

  const categories: Category[] = arrayField(data, 'categories').map((raw) => {
    if (!isObj(raw) || !isStr(raw.name)) throw new BackupError('The backup is damaged: a category entry is invalid.');
    return { name: raw.name, createdAt: isNum(raw.createdAt) ? raw.createdAt : Date.now() };
  });

  const mealPlan: MealPlanEntry[] = [];
  for (const raw of arrayField(data, 'mealPlan')) {
    if (!isObj(raw) || !isStr(raw.id) || !isStr(raw.recipeId) || !isDateKey(raw.date as string) || !isNum(raw.servings)) {
      throw new BackupError('The backup is damaged: a week planner entry is invalid.');
    }
    if (!recipeIds.has(raw.recipeId)) {
      warnings.push('A planned dinner refers to a recipe that is not in the backup and was skipped.');
      continue;
    }
    mealPlan.push({
      id: raw.id,
      date: raw.date as string,
      recipeId: raw.recipeId,
      servings: Math.max(1, Math.round(raw.servings)),
      order: isNum(raw.order) ? raw.order : 0,
      createdAt: isNum(raw.createdAt) ? raw.createdAt : Date.now(),
    });
  }

  const shoppingGroups: ShoppingGroup[] = arrayField(data, 'shoppingGroups').map((raw) => {
    if (!isObj(raw) || !isStr(raw.id) || typeof raw.title !== 'string') {
      throw new BackupError('The backup is damaged: a shopping list group is invalid.');
    }
    return {
      id: raw.id,
      recipeId: isStr(raw.recipeId) ? raw.recipeId : null,
      title: raw.title,
      subtitle: isStr(raw.subtitle) ? raw.subtitle : null,
      sourceKey: isStr(raw.sourceKey) ? raw.sourceKey : null,
      manual: raw.manual === true,
      order: isNum(raw.order) ? raw.order : 0,
      createdAt: isNum(raw.createdAt) ? raw.createdAt : Date.now(),
    };
  });
  const groupIds = new Set(shoppingGroups.map((g) => g.id));
  const shoppingItems: ShoppingItem[] = arrayField(data, 'shoppingItems').map((raw) => {
    if (!isObj(raw) || !isStr(raw.id) || !isStr(raw.groupId) || typeof raw.text !== 'string') {
      throw new BackupError('The backup is damaged: a shopping list item is invalid.');
    }
    if (!groupIds.has(raw.groupId)) throw new BackupError('The backup is damaged: a shopping list item has no group.');
    return {
      id: raw.id,
      groupId: raw.groupId,
      text: raw.text,
      checked: raw.checked === true,
      manual: raw.manual === true,
      order: isNum(raw.order) ? raw.order : 0,
      createdAt: isNum(raw.createdAt) ? raw.createdAt : Date.now(),
    };
  });

  const cookingProgress: CookingProgress[] = arrayField(data, 'cookingProgress')
    .filter((raw): raw is Obj => isObj(raw) && isStr(raw.recipeId) && recipeIds.has(raw.recipeId as string))
    .map((raw) => ({
      recipeId: raw.recipeId as string,
      checkedIngredients: Array.isArray(raw.checkedIngredients) ? raw.checkedIngredients.filter(isStr) : [],
      checkedSteps: Array.isArray(raw.checkedSteps) ? raw.checkedSteps.filter(isStr) : [],
      currentStep: isNum(raw.currentStep) ? raw.currentStep : 0,
      servings: isNum(raw.servings) ? raw.servings : null,
      stepMode: raw.stepMode === true,
      updatedAt: isNum(raw.updatedAt) ? raw.updatedAt : Date.now(),
    }));

  const settings: SettingRow[] = arrayField(data, 'settings')
    .filter((raw): raw is Obj => isObj(raw) && isStr(raw.key) && (BACKUP_SETTING_KEYS as readonly string[]).includes(raw.key as string))
    .map((raw) => ({ key: raw.key as string, value: raw.value }));

  return {
    manifest: manifest as unknown as BackupManifest,
    content: { recipes, categories, mealPlan, shoppingGroups, shoppingItems, cookingProgress, settings, images },
    warnings,
  };
}

export type ConflictPolicy = 'keep-newer' | 'keep-both' | 'keep-existing';

export interface MergePlan {
  recipesToPut: Recipe[];
  /** Incoming recipe id → id it is stored under (differs for "keep both" copies). */
  idMap: Map<string, string>;
  added: number;
  updated: number;
  copied: number;
  skippedIdentical: number;
  skippedDuplicates: number;
  keptExisting: number;
}

function sameContent(a: Recipe, b: Recipe): boolean {
  const key = (r: Recipe) =>
    JSON.stringify([
      normalizeTitle(r.title),
      allIngredients(r).map((i) => [i.originalText, i.quantity, i.unit, i.name]),
      r.steps.map((s) => s.text),
      r.servings,
      r.notes,
    ]);
  return key(a) === key(b);
}

/**
 * Decides what happens to each incoming recipe when merging a backup into
 * existing data. Existing recipes are never deleted.
 */
export function planRecipeMerge(existing: Recipe[], incoming: Recipe[], policy: ConflictPolicy): MergePlan {
  const byId = new Map(existing.map((r) => [r.id, r]));
  const plan: MergePlan = {
    recipesToPut: [],
    idMap: new Map(),
    added: 0,
    updated: 0,
    copied: 0,
    skippedIdentical: 0,
    skippedDuplicates: 0,
    keptExisting: 0,
  };

  for (const recipe of incoming) {
    const current = byId.get(recipe.id);
    if (!current) {
      // Same recipe stored under another id (e.g. imported twice on different devices).
      const twin = existing.find((r) => sameContent(r, recipe));
      if (twin) {
        plan.skippedDuplicates++;
        plan.idMap.set(recipe.id, twin.id);
        continue;
      }
      plan.recipesToPut.push(recipe);
      plan.idMap.set(recipe.id, recipe.id);
      plan.added++;
      continue;
    }
    if (sameContent(current, recipe) && current.updatedAt === recipe.updatedAt) {
      plan.skippedIdentical++;
      plan.idMap.set(recipe.id, recipe.id);
      continue;
    }
    if (policy === 'keep-existing' || (policy === 'keep-newer' && current.updatedAt >= recipe.updatedAt)) {
      plan.keptExisting++;
      plan.idMap.set(recipe.id, recipe.id);
      continue;
    }
    if (policy === 'keep-newer') {
      plan.recipesToPut.push(recipe);
      plan.idMap.set(recipe.id, recipe.id);
      plan.updated++;
      continue;
    }
    const copy: Recipe = { ...recipe, id: createId(), title: `${recipe.title || 'Untitled'} (from backup)` };
    plan.recipesToPut.push(copy);
    plan.idMap.set(recipe.id, copy.id);
    plan.copied++;
  }
  return plan;
}

/** Counts recipes in a backup that look like existing ones (informational, before merging). */
export function countSimilar(existing: Recipe[], incoming: Recipe[]): number {
  return incoming.filter((r) => findPossibleDuplicates(r, existing).length > 0).length;
}
