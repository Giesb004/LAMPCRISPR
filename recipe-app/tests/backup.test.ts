import { strToU8, unzipSync, zipSync } from 'fflate';
import { describe, expect, it } from 'vitest';
import { BackupError, createBackupZip, planRecipeMerge, readBackupZip, type BackupContent } from '../src/lib/backup';
import { parseRecipeText } from '../src/lib/recipeParser';

async function sha(bytes: Uint8Array): Promise<string> {
  const d = await crypto.subtle.digest('SHA-256', bytes as Uint8Array<ArrayBuffer>);
  return Array.from(new Uint8Array(d), (b) => b.toString(16).padStart(2, '0')).join('');
}

async function sampleContent(): Promise<BackupContent> {
  const bytes = new Uint8Array([1, 2, 3, 4, 5]);
  const imageId = await sha(bytes);
  const recipe = { ...parseRecipeText('Soep\n4 personen\nIngrediënten\n1 kg tomaten\nBereiding\nKook.').recipe, imageId, categories: ['Soep'] };
  return {
    recipes: [recipe],
    categories: [{ name: 'Soep', createdAt: 1 }],
    mealPlan: [{ id: 'm1', date: '2026-12-21', recipeId: recipe.id, servings: 6, order: 0, createdAt: 1 }],
    shoppingGroups: [{ id: 'g1', recipeId: recipe.id, title: 'Soep', subtitle: '6 servings', sourceKey: 'plan:m1', manual: false, order: 0, createdAt: 1 }],
    shoppingItems: [{ id: 'i1', groupId: 'g1', text: '1,5 kg tomaten', checked: true, manual: false, order: 0, createdAt: 1 }],
    cookingProgress: [{ recipeId: recipe.id, checkedIngredients: [], checkedSteps: [recipe.steps[0].id], currentStep: 0, servings: 4, stepMode: false, updatedAt: 1 }],
    settings: [
      { key: 'theme', value: 'dark' },
      { key: 'lastBackupAt', value: 123 },
    ],
    images: [{ meta: { id: imageId, mimeType: 'image/webp', width: 10, height: 10, size: 5, createdAt: 1 }, bytes }],
  };
}

describe('backup serialization', () => {
  it('round-trips all data including images', async () => {
    const content = await sampleContent();
    const zip = createBackupZip(content, '1.0.0');
    const files = unzipSync(zip);
    expect(Object.keys(files).sort()).toEqual(['data.json', 'images/' + content.images[0].meta.id + '.webp', 'manifest.json'].sort());

    const restored = await readBackupZip(zip);
    expect(restored.warnings).toEqual([]);
    expect(restored.manifest.formatVersion).toBe(1);
    expect(restored.content.recipes).toEqual(content.recipes);
    expect(restored.content.mealPlan).toEqual(content.mealPlan);
    expect(restored.content.shoppingItems).toEqual(content.shoppingItems);
    expect(restored.content.cookingProgress).toEqual(content.cookingProgress);
    expect(Array.from(restored.content.images[0].bytes)).toEqual([1, 2, 3, 4, 5]);
    // Device-specific settings are not part of a backup.
    expect(restored.content.settings).toEqual([{ key: 'theme', value: 'dark' }]);
  });
});

describe('backup validation', () => {
  it('rejects non-zip files', async () => {
    await expect(readBackupZip(strToU8('hello'))).rejects.toThrow(BackupError);
  });

  it('rejects zips that are not backups', async () => {
    await expect(readBackupZip(zipSync({ 'a.txt': strToU8('x') }))).rejects.toThrow(/not a Recipe Library backup/);
  });

  it('rejects newer format versions', async () => {
    const zip = zipSync({
      'manifest.json': strToU8(JSON.stringify({ format: 'recipe-library-backup', formatVersion: 99 })),
      'data.json': strToU8('{}'),
    });
    await expect(readBackupZip(zip)).rejects.toThrow(/newer version/);
  });

  it('rejects damaged images', async () => {
    const content = await sampleContent();
    const files = unzipSync(createBackupZip(content, '1.0.0'));
    const imageName = Object.keys(files).find((f) => f.startsWith('images/')) as string;
    files[imageName] = new Uint8Array([9, 9, 9]);
    await expect(readBackupZip(zipSync(files))).rejects.toThrow(/checksum/);
  });

  it('rejects invalid records', async () => {
    const content = await sampleContent();
    const files = unzipSync(createBackupZip(content, '1.0.0'));
    const data = JSON.parse(new TextDecoder().decode(files['data.json']));
    data.mealPlan[0].date = 'not a date';
    files['data.json'] = strToU8(JSON.stringify(data));
    await expect(readBackupZip(zipSync(files))).rejects.toThrow(/week planner/);
  });
});

describe('planRecipeMerge', () => {
  const base = parseRecipeText('Soep\nIngrediënten\n1 kg tomaten\nBereiding\nKook.').recipe;
  const other = parseRecipeText('Taart\nIngrediënten\n200 g bloem\nBereiding\nBak.').recipe;

  it('adds new recipes and skips identical ones', () => {
    const plan = planRecipeMerge([base], [base, other], 'keep-newer');
    expect(plan.added).toBe(1);
    expect(plan.skippedIdentical).toBe(1);
    expect(plan.recipesToPut.map((r) => r.id)).toEqual([other.id]);
  });

  it('keeps the newer version on conflict', () => {
    const newer = { ...base, title: 'Tomatensoep', updatedAt: base.updatedAt + 10 };
    expect(planRecipeMerge([base], [newer], 'keep-newer')).toMatchObject({ updated: 1 });
    expect(planRecipeMerge([newer], [base], 'keep-newer')).toMatchObject({ keptExisting: 1, recipesToPut: [] });
  });

  it('keeps both as a copy without overwriting', () => {
    const changed = { ...base, title: 'Tomatensoep', updatedAt: base.updatedAt + 10 };
    const plan = planRecipeMerge([base], [changed], 'keep-both');
    expect(plan.copied).toBe(1);
    expect(plan.recipesToPut[0].id).not.toBe(base.id);
    expect(plan.idMap.get(base.id)).toBe(plan.recipesToPut[0].id);
  });

  it('skips the same recipe stored under a different id', () => {
    const twin = { ...base, id: 'other-id' };
    const plan = planRecipeMerge([base], [twin], 'keep-newer');
    expect(plan.skippedDuplicates).toBe(1);
    expect(plan.idMap.get('other-id')).toBe(base.id);
  });
});
