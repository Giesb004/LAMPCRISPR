// End-to-end acceptance test in real Chromium against production builds served
// from a GitHub Pages style sub path.
//
//   npm run e2e
//
// Builds v1 and v2 of the app, then walks through the acceptance scenarios.
import { execSync } from 'node:child_process';
import { createRequire } from 'node:module';
import { mkdirSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { startServer } from './serve.mjs';

const { chromium } = createRequire(import.meta.url)('playwright');

const BASE = '/LAMPCRISPR/recipes/';
const PORT = 4319;
const ORIGIN = `http://localhost:${PORT}`;
const APP = `${ORIGIN}${BASE}`;
const OUT = process.env.E2E_OUT ?? join(tmpdir(), 'recipe-e2e');
const SKIP_BUILD = process.env.E2E_SKIP_BUILD === '1';
rmSync(OUT, { recursive: true, force: true });
mkdirSync(OUT, { recursive: true });

function build(version, outDir) {
  execSync(`npx vite build --outDir ${outDir} --emptyOutDir`, {
    stdio: 'inherit',
    env: { ...process.env, BASE_PATH: BASE, APP_VERSION: version },
  });
}
if (!SKIP_BUILD) {
  build('1.0.0', 'dist-e2e-v1');
  build('1.0.1-e2e', 'dist-e2e-v2');
}
let servedDir = 'dist-e2e-v1';
const server = await startServer(() => servedDir, BASE, PORT);

const results = [];
async function scenario(name, fn) {
  const t = Date.now();
  try {
    await fn();
    results.push({ name, ok: true, ms: Date.now() - t });
    console.log(`  ✓ ${name} (${Date.now() - t} ms)`);
  } catch (err) {
    results.push({ name, ok: false, err });
    for (const pg of context.pages()) await pg.screenshot({ path: join(OUT, `FAIL-${results.length}.png`) }).catch(() => undefined);
    console.log(`  ✗ ${name}\n    ${String(err?.stack ?? err).split('\n').slice(0, 4).join('\n    ')}`);
    throw err;
  }
}
function assert(cond, msg) {
  if (!cond) throw new Error(`Assertion failed: ${msg}`);
}

const browser = await chromium.launch();
const context = await browser.newContext({ viewport: { width: 390, height: 844 }, deviceScaleFactor: 1, acceptDownloads: true });
const page = await context.newPage();
page.on('dialog', (d) => void d.accept()); // window.confirm for "discard changes"
const consoleErrors = [];
page.on('pageerror', (e) => consoleErrors.push(String(e)));
page.on('console', (m) => {
  if (m.type() === 'error') consoleErrors.push(m.text());
});

const go = async (hash) => {
  await page.goto(`${APP}#${hash}`);
  await page.waitForLoadState('domcontentloaded');
};
const shot = async (name) => {
  await page.waitForTimeout(400); // let entrance animations finish
  await page.screenshot({ path: join(OUT, `${name}.png`) });
};
const ingredientLines = () => page.locator('section[aria-labelledby="ingredients-heading"] li').allInnerTexts();

const PASTED = `Ovenschotel met kip en spinazie

Dit recept maakte mijn oma altijd op zondag.
Advertentie
Bereidingstijd: 20 min | Oventijd: 35 min
4 personen

Ingrediënten
400 g kipfilet, in blokjes
2 el olijfolie
1 ui, gesnipperd
2-3 teentjes knoflook
300 g verse spinazie
½ tl nootmuskaat
zout en peper naar smaak

Voor de saus:
250 ml kookroom
100 g geraspte kaas

Bereiding
1. Verwarm de oven voor op 200 °C.
2. Verhit de olie in een pan en bak de kip in 5 minuten bruin.
3. Voeg de ui, knoflook en spinazie toe en laat slinken.
4. Schep alles in een ovenschaal, giet de kookroom erover en bestrooi met kaas. Bak 35 minuten.`;

try {
  console.log('\nRecipe Library – end-to-end');

  await scenario('App loads from a sub path and registers a service worker', async () => {
    await go('/');
    await page.getByRole('heading', { name: 'Recipes' }).waitFor();
    // First load installs the service worker; it controls the page after a reload.
    await page.evaluate(() => navigator.serviceWorker.ready);
    await page.reload();
    await page.waitForFunction(() => navigator.serviceWorker.controller !== null);
    const reg = await page.evaluate(async () => {
      const r = await navigator.serviceWorker.ready;
      return { scope: r.scope, active: Boolean(r.active) };
    });
    assert(reg.active && reg.scope.endsWith(BASE), `service worker scope ${reg.scope}`);
    const manifest = await page.evaluate(async () => {
      const href = document.querySelector('link[rel="manifest"]')?.getAttribute('href');
      const res = await fetch(href);
      return res.json();
    });
    assert(manifest.display === 'standalone', 'manifest standalone');
    assert(manifest.icons.some((i) => i.purpose === 'maskable'), 'maskable icon');
    assert(manifest.start_url === BASE && manifest.scope === BASE, 'manifest scope/start_url');
    const iconOk = await page.evaluate(async (base) => (await fetch(`${base}pwa-512x512.png`)).ok, BASE);
    assert(iconOk, 'icon served');
    await shot('01-empty-library');
  });

  await scenario('1. Import a recipe from pasted text', async () => {
    await go('/import');
    await page.getByLabel('Recipe text').fill(PASTED);
    await page.getByRole('button', { name: 'Read recipe' }).click();
    await page.getByRole('heading', { name: 'Review import' }).waitFor();
    assert((await page.locator('#recipe-title').inputValue()) === 'Ovenschotel met kip en spinazie', 'title parsed');
    assert((await page.getByLabel('Ingredient', { exact: true }).count()) === 9, 'nine ingredients');
    assert((await page.getByLabel(/^Step \d+$/).count()) === 4, 'four steps');
    await shot('02-import-review');
  });

  await scenario('3. Correct extracted information and save', async () => {
    await page.locator('#recipe-title').fill('Ovenschotel kip-spinazie');
    await page.getByRole('button', { name: 'Save recipe' }).click();
    await page.getByRole('heading', { name: 'Ovenschotel kip-spinazie' }).waitFor();
    await shot('03-detail');
  });

  await scenario('4. Change from four to eight servings: quantities double', async () => {
    const before = await ingredientLines();
    assert(before.some((l) => l.startsWith('400 g kipfilet')), `initial ${before}`);
    for (let i = 0; i < 4; i++) await page.getByRole('button', { name: 'More servings' }).click();
    await page.getByText('8 servings').waitFor();
    const after = await ingredientLines();
    const expect = ['800 g kipfilet', '4 el olijfolie', '2 ui', '4–6 teentjes knoflook', '600 g verse spinazie', '1 tl nootmuskaat', 'zout en peper naar smaak', '500 ml kookroom', '200 g geraspte kaas'];
    for (const e of expect) assert(after.some((l) => l.startsWith(e)), `expected "${e}" in ${JSON.stringify(after)}`);
  });

  await scenario('5. Return to four servings: original quantities restored', async () => {
    const original = ['400 g kipfilet', '2 el olijfolie', '1 ui', '2–3 teentjes knoflook', '300 g verse spinazie', '½ tl nootmuskaat', '250 ml kookroom', '100 g geraspte kaas'];
    // Wander through several values first, then reset.
    await page.getByRole('button', { name: 'Fewer servings' }).click();
    await page.getByRole('button', { name: 'Fewer servings' }).click();
    await page.getByRole('button', { name: 'Fewer servings' }).click();
    await page.getByRole('button', { name: /Reset to 4/ }).click();
    await page.getByText('4 servings').waitFor();
    const lines = await ingredientLines();
    for (const e of original) assert(lines.some((l) => l.startsWith(e)), `expected "${e}" in ${JSON.stringify(lines)}`);
    // Stored recipe untouched
    const stored = await page.evaluate(
      () =>
        new Promise((resolve) => {
          const req = indexedDB.open('recipe-library');
          req.onsuccess = () => {
            const tx = req.result.transaction('recipes');
            tx.objectStore('recipes').getAll().onsuccess = (e) => resolve(e.target.result);
          };
        }),
    );
    assert(stored[0].servings === 4 && stored[0].ingredientGroups[0].ingredients[0].quantity === 400, 'stored recipe unchanged');
  });

  await scenario('6. Edit and save a recipe', async () => {
    await page.getByRole('button', { name: 'Edit recipe' }).click();
    await page.getByRole('heading', { name: 'Edit recipe' }).waitFor();
    await page.getByLabel('Notes').fill('Lekker met rijst.');
    await page.getByLabel('New category').fill('Ovenschotels');
    await page.getByLabel('New category').press('Enter');
    await page.getByLabel('New tag').fill('doordeweeks');
    await page.getByLabel('New tag').press('Enter');
    // Edit an ingredient line and reorder steps
    const first = page.getByLabel('Ingredient', { exact: true }).first();
    await first.fill('450 g kipfilet, in blokjes');
    await first.press('Enter');
    await page.getByRole('button', { name: 'Move step 2 down' }).click();
    await shot('04-editor');
    await page.getByRole('button', { name: 'Save recipe' }).click();
    await page.getByRole('button', { name: 'Start cooking' }).waitFor();
    await page.getByText('Lekker met rijst.').waitFor();
    const lines = await ingredientLines();
    assert(lines.some((l) => l.startsWith('450 g kipfilet')), `edited ingredient: ${JSON.stringify(lines)}`);
    const steps = await page.locator('ol li').allInnerTexts();
    assert(steps[1].includes('Voeg de ui') && steps[2].includes('Verhit de olie'), `steps reordered: ${steps}`);
  });

  await scenario('Unsaved edits are kept as a draft and restored', async () => {
    await page.getByRole('button', { name: 'Edit recipe' }).click();
    await page.getByLabel('Notes').fill('Concept-notitie');
    await page.waitForTimeout(800); // autosave debounce
    await page.reload();
    await page.getByText('Your unsaved changes were restored.').waitFor();
    assert((await page.getByLabel('Notes').inputValue()) === 'Concept-notitie', 'draft restored');
    await page.getByRole('button', { name: 'Discard' }).click();
    assert((await page.getByLabel('Notes').inputValue()) === 'Lekker met rijst.', 'draft discarded');
    await page.getByRole('button', { name: 'Cancel' }).last().click();
  });

  await scenario('2. Import a recipe from multiple screenshots (OCR)', async () => {
    // Render a recipe as a phone screen and take two overlapping screenshots.
    const phone = await browser.newPage({ viewport: { width: 390, height: 640 }, deviceScaleFactor: 2 });
    await phone.setContent(`<html><body style="margin:0;font:18px/1.5 Helvetica,Arial,sans-serif;color:#111;background:#fff;padding:24px">
      <h1 style="font-size:28px">Classic Banana Bread</h1>
      <p>Prep Time: 15 minutes</p><p>Cook Time: 1 hour</p><p>Servings: 8</p>
      <h2>Ingredients</h2>
      <p>3 ripe bananas, mashed</p><p>1/3 cup melted butter</p><p>3/4 cup sugar</p><p>1 large egg, beaten</p>
      <p>1 teaspoon baking soda</p><p>Pinch of salt</p><p>1 1/2 cups all-purpose flour</p>
      <h2>Instructions</h2>
      <p>1. Preheat the oven to 350°F and butter a loaf pan.</p>
      <p>2. Mash the bananas with a fork until smooth.</p>
      <p>3. Stir in the butter, sugar, egg and baking soda.</p>
      <p>4. Mix in the flour and salt, pour into the pan and bake for 60 minutes.</p>
    </body></html>`);
    const a = join(OUT, 'shot-a.png');
    const b = join(OUT, 'shot-b.png');
    await phone.screenshot({ path: a, clip: { x: 0, y: 0, width: 390, height: 640 } });
    await phone.screenshot({ path: b, fullPage: true, clip: { x: 0, y: 470, width: 390, height: 640 } });
    await phone.close();

    await go('/import');
    await page.getByRole('radio', { name: 'Screenshots' }).click();
    // Add in the wrong order, then fix the order.
    await page.locator('input[type=file][multiple]').setInputFiles([b, a]);
    await page.getByText('Screenshot 2').waitFor();
    await page.getByRole('button', { name: 'Move screenshot 2 up' }).click();
    await page.getByRole('checkbox', { name: 'Use as cover image' }).first().check();
    await shot('05-screenshots');
    await page.getByRole('button', { name: 'Read text' }).click();
    await page.getByLabel(/Recognised text/).waitFor({ timeout: 120000 });
    const text = await page.getByLabel(/Recognised text/).inputValue();
    assert(/Banana Bread/i.test(text), 'OCR found the title');
    assert((text.match(/Mash the bananas/gi) ?? []).length === 1, `overlap removed once: ${text}`);
    await shot('06-ocr-text');
    await page.getByRole('button', { name: 'Read recipe' }).click();
    await page.getByRole('heading', { name: 'Review import' }).waitFor();
    const title = await page.locator('#recipe-title').inputValue();
    assert(/Banana Bread/i.test(title), `title ${title}`);
    assert((await page.getByLabel('Ingredient', { exact: true }).count()) >= 6, 'ingredients recognised');
    assert(await page.getByAltText('Cover').isVisible(), 'cover image set from screenshot');
    await page.getByRole('button', { name: 'Save recipe' }).click();
    await page.getByRole('button', { name: 'Start cooking' }).waitFor();
    const steps = await page.locator('ol li').allInnerTexts();
    assert(steps.some((s) => s.includes('°C')), `Fahrenheit converted: ${steps}`);
    // Screenshots are not kept: exactly one image (the chosen cover) is stored.
    const images = await page.evaluate(
      () =>
        new Promise((resolve) => {
          const req = indexedDB.open('recipe-library');
          req.onsuccess = () => {
            req.result.transaction('images').objectStore('images').count().onsuccess = (e) => resolve(e.target.result);
          };
        }),
    );
    assert(images === 1, `one stored image, got ${images}`);
    const cached = await page.evaluate(async () => (await (await caches.open('ocr-assets')).keys()).length);
    assert(cached >= 4, `OCR files cached for offline use after the first online run (${cached})`);
    await shot('07-ocr-detail');
  });

  await scenario('Duplicate detection asks before saving', async () => {
    await go('/import');
    await page.getByRole('radio', { name: 'Paste text' }).click();
    await page.getByLabel('Recipe text').fill(PASTED.replace('Ovenschotel met kip en spinazie', 'Ovenschotel kip-spinazie'));
    await page.getByRole('button', { name: 'Read recipe' }).click();
    await page.getByRole('button', { name: 'Save recipe' }).click();
    await page.getByRole('heading', { name: 'Similar recipe found' }).waitFor();
    await page.getByRole('button', { name: 'Cancel' }).last().click();
    await page.getByRole('button', { name: 'Cancel' }).first().click();
    await page.getByRole('button', { name: 'Discard' }).click();
    await page.getByRole('heading', { name: 'Add recipe' }).waitFor();
    await go('/');
    await page.getByText('2 recipes').waitFor();
    assert((await page.getByRole('list', { name: 'Recipes' }).locator('> li').count()) === 2, 'still two recipes');
  });

  await scenario('7. Close and reopen the application without losing data', async () => {
    await page.close();
    const reopened = await context.newPage();
    reopened.on('dialog', (d) => void d.accept());
    await reopened.goto(`${APP}#/`);
    await reopened.getByText('Ovenschotel kip-spinazie').waitFor();
    await reopened.getByText(/Banana Bread/i).first().waitFor();
    await reopened.close();
  });

  const p = await context.newPage();
  p.on('dialog', (d) => void d.accept());
  p.on('pageerror', (e) => consoleErrors.push(String(e)));

  await scenario('8. Add recipes to the weekly dinner planner', async () => {
    await p.goto(`${APP}#/planner?week=2026-12-21`);
    await p.getByRole('heading', { name: 'Week planner' }).waitFor();
    const addButtons = p.getByRole('button', { name: 'Add', exact: true });
    await addButtons.nth(0).click();
    await p.getByRole('button', { name: /Ovenschotel kip-spinazie/ }).click();
    await addButtons.nth(2).click();
    await p.getByRole('button', { name: /Banana Bread/i }).click();
    await p.getByRole('link', { name: /Ovenschotel kip-spinazie/ }).waitFor();
    // Plan 6 servings for Monday
    await p.getByRole('button', { name: 'More servings' }).first().click();
    await p.getByRole('button', { name: 'More servings' }).first().click();
    await p.getByLabel('6 servings').waitFor();
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '08-planner.png') });
  });

  await scenario('9. Generate a shopping list grouped by recipe', async () => {
    await p.getByRole('button', { name: 'Shop whole week' }).click();
    await p.getByRole('button', { name: 'View' }).click();
    await p.getByRole('heading', { name: 'Shopping list' }).waitFor();
    const groups = p.locator('section[aria-label]');
    assert((await groups.count()) === 2, 'two recipe groups');
    const first = await groups.nth(0).innerText();
    assert(first.includes('675 g kipfilet') && first.includes('6 servings'), `scaled for 6 servings: ${first}`);
    await p.getByLabel('New shopping item').fill('Koffie');
    await p.getByRole('button', { name: 'Add', exact: true }).click();
    await p.getByText('Added by you').waitFor();
    await p.getByText('675 g kipfilet, in blokjes').click();
    await p.waitForFunction(() => document.querySelectorAll('input[type=checkbox]:checked').length === 1);
    await p.reload();
    await p.getByText('Added by you').waitFor();
    assert(await p.getByRole('checkbox', { name: /675 g kipfilet/ }).isChecked(), 'checkbox state persisted');
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '09-shopping.png') });
  });

  await scenario('10. Use cooking mode and persist progress', async () => {
    await p.goto(`${APP}#/`);
    await p.getByText('Ovenschotel kip-spinazie').click();
    await p.getByRole('button', { name: 'Start cooking' }).click();
    await p.getByText('Screen stays on').or(p.getByText(/Screen may dim|may dim/)).first().waitFor();
    await p.getByRole('checkbox', { name: /kipfilet/ }).check({ force: true });
    await p.getByRole('radio', { name: 'Steps' }).click();
    await p.getByRole('checkbox', { name: /Step 1/ }).check({ force: true });
    await p.getByRole('button', { name: 'One step at a time' }).click();
    await p.getByRole('button', { name: /Next/ }).click();
    await p.getByText('Step 3 of 4').or(p.getByText('Step 2 of 4')).first().waitFor();
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '10-cooking.png') });
    await p.reload();
    await p.getByText(/Step \d of 4/).waitFor();
    await p.getByText(/2\/4 steps|1\/4 steps/).waitFor();
    await p.getByRole('radio', { name: 'Ingredients' }).click();
    assert(await p.getByRole('checkbox', { name: /kipfilet/ }).isChecked(), 'ingredient check persisted');
  });

  await scenario('11. Export a complete backup and restore it', async () => {
    await p.goto(`${APP}#/settings`);
    const [download] = await Promise.all([p.waitForEvent('download'), p.getByRole('button', { name: 'Download backup' }).click()]);
    const file = join(OUT, download.suggestedFilename());
    await download.saveAs(file);
    assert(/recipe-library-backup-\d{4}-\d{2}-\d{2}\.zip/.test(file), 'backup filename');
    await p.getByText(/Last backup:/).filter({ hasNotText: 'never' }).waitFor();
    // Wipe everything, then restore.
    await p.getByRole('button', { name: 'Reset all data' }).click();
    await p.getByLabel(/Type DELETE/).fill('DELETE');
    await p.getByRole('button', { name: 'Delete everything' }).click();
    await p.waitForURL(/#\/$/);
    await p.getByText('Your recipe library is empty').waitFor();
    await p.goto(`${APP}#/settings`);
    await p.locator('input[accept=".zip,application/zip"]').setInputFiles(file);
    await p.getByRole('heading', { name: 'Restore backup' }).waitFor();
    await p.getByText(/2 recipes · 1 images/).waitFor();
    await p.getByRole('button', { name: 'Merge backup' }).click();
    await p.getByText(/Backup restored/).waitFor();
    await p.goto(`${APP}#/`);
    await p.getByText('Ovenschotel kip-spinazie').waitFor();
    await p.goto(`${APP}#/shopping`);
    await p.getByText('Koffie').waitFor();
    await p.goto(`${APP}#/planner?week=2026-12-21`);
    await p.getByRole('link', { name: /Banana Bread/i }).waitFor();
    // Invalid file is rejected without touching data
    const bad = join(OUT, 'bad.zip');
    (await import('node:fs')).writeFileSync(bad, 'not a zip');
    await p.goto(`${APP}#/settings`);
    await p.locator('input[accept=".zip,application/zip"]').setInputFiles(bad);
    await p.getByText(/not a valid backup/).waitFor();
  });

  await scenario('14. Perform OCR offline after downloading the resources', async () => {
    await p.goto(`${APP}#/settings?section=ocr`);
    await p.getByText('Available offline', { exact: true }).or(p.getByRole('button', { name: 'Download for offline use' })).first().waitFor();
    // Scenario 11 reset all data (including the OCR cache), so this exercises the explicit download.
    if (await p.getByRole('button', { name: 'Download for offline use' }).isVisible()) {
      await p.getByRole('button', { name: 'Download for offline use' }).click();
    }
    await p.getByText('Available offline', { exact: true }).waitFor({ timeout: 60000 });
    await context.setOffline(true);
    await p.goto(`${APP}#/import`);
    await p.getByRole('radio', { name: 'Screenshots' }).click();
    await p.locator('input[type=file][multiple]').setInputFiles([join(OUT, 'shot-a.png')]);
    await p.getByRole('button', { name: 'Read text' }).click();
    await p.getByLabel(/Recognised text/).waitFor({ timeout: 120000 });
    assert(/Banana/i.test(await p.getByLabel(/Recognised text/).inputValue()), 'offline OCR text');
  });

  await scenario('13. Use saved recipes offline', async () => {
    await p.goto(`${APP}#/`);
    await p.reload();
    await p.getByText('Ovenschotel kip-spinazie').click();
    await p.getByRole('heading', { name: 'Ovenschotel kip-spinazie' }).waitFor();
    await context.setOffline(false);
  });

  await scenario('15. Update the application without losing stored data', async () => {
    servedDir = 'dist-e2e-v2';
    await p.goto(`${APP}#/settings`);
    await p.evaluate(async () => (await navigator.serviceWorker.getRegistration())?.update());
    await p.getByText('A new version is available').waitFor({ timeout: 30000 });
    await p.getByRole('button', { name: 'Update' }).click();
    await p.waitForLoadState('load');
    await p.getByText('1.0.1-e2e').waitFor({ timeout: 30000 });
    await p.goto(`${APP}#/`);
    await p.getByText('Ovenschotel kip-spinazie').waitFor();
    await p.getByText(/Banana Bread/i).first().waitFor();
  });

  await scenario('Visual check: desktop and dark mode', async () => {
    await p.setViewportSize({ width: 1280, height: 860 });
    await p.goto(`${APP}#/`);
    await p.getByText('Ovenschotel kip-spinazie').waitFor();
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '11-desktop-library.png') });
    await p.getByText('Ovenschotel kip-spinazie').click();
    await p.getByRole('button', { name: 'Start cooking' }).waitFor();
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '12-desktop-detail.png') });
    await p.goto(`${APP}#/settings`);
    await p.getByRole('radio', { name: 'Dark' }).click();
    await p.goto(`${APP}#/`);
    await p.getByText('Ovenschotel kip-spinazie').waitFor();
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '13-desktop-dark.png') });
    await p.setViewportSize({ width: 390, height: 844 });
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '14-mobile-dark.png') });
    await p.goto(`${APP}#/settings`);
    await p.waitForTimeout(400);
    await p.screenshot({ path: join(OUT, '15-mobile-settings-dark.png'), fullPage: true });
  });

  const relevant = consoleErrors.filter((e) => !/net::ERR_INTERNET_DISCONNECTED|Failed to fetch|ERR_FAILED/.test(e));
  if (relevant.length) console.log('\nConsole errors:\n  ' + relevant.join('\n  '));
} finally {
  await browser.close();
  server.close();
  const failed = results.filter((r) => !r.ok).length;
  console.log(`\n${results.length - failed}/${results.length} scenarios passed. Screenshots: ${OUT}`);
  process.exitCode = failed ? 1 : 0;
}
