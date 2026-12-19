# Recipe Library

A personal recipe app that runs entirely in your browser. You can import recipes by pasting text or from screenshots (text recognition runs on your device), scale servings, cook step by step, plan weekly dinners and build shopping lists.

- **Free to host and run**: a static site on GitHub Pages, with no server, database, accounts or paid APIs.
- **Private**: all data lives in your browser's IndexedDB on your device. Nothing is uploaded.
- **Installable and offline**: a Progressive Web App for Android, iOS and desktop.

---

## Contents

1. [Features](#features)
2. [Tech stack](#tech-stack)
3. [Project structure](#project-structure)
4. [Local development](#local-development)
5. [Deploying to GitHub Pages](#deploying-to-github-pages)
6. [Installing the app (Android, iOS, desktop)](#installing-the-app)
7. [Backup and restore](#backup-and-restore)
8. [How data is stored](#how-data-is-stored)
9. [Known limitations](#known-limitations)

---

## Features

| Area | What you get |
| --- | --- |
| Library | Grid and list views. Search across titles, ingredients, categories and tags. Filter by favourites, category or tag. Sort by recently added, recently edited, A–Z or quickest first. Duplicate and delete recipes. Possible duplicates are flagged before saving and never merged automatically. |
| Import | **Paste text**: a rule-based parser finds the title, servings, prep/cook/total time, ingredient groups, ingredients and steps, and drops stories, ads, comments and nutrition blocks. **Screenshots**: several images per recipe that you can reorder or remove. OCR runs locally with Tesseract.js in Dutch and English, shows progress, and removes text that overlaps between consecutive screenshots. **Manual** entry. Every import opens as an editable preview with review warnings before it is saved. |
| Parsing | Handles integers, decimal points and commas, `½ ¼ ¾ ⅓…`, `1 1/2`, ranges (`2-3`, `2 tot 3`, `1 to 2`) and number words (`een`, `anderhalve`, `a`, `two`…). Understands Dutch and English units (`el`, `tl`, `tbsp`, `tsp`, `gr`, `teentjes`, `cloves`, `blik`, `ons`, `pond`, …). Never invents missing data: unreadable values stay empty and are flagged. |
| Metric | Converts oz, lb, fl oz and cups to g/ml, switches between g/kg and ml/l, and converts °F in steps to °C with the original kept in brackets. Spoons and counts stay as they are. Pints, quarts and gallons (US and UK sizes differ) are kept and flagged rather than guessed. Volume is never converted to weight. The original ingredient text is always kept. |
| Servings | Plus and minus controls with a reset button. Amounts are always computed from the stored originals (`original × selected / original servings`), so repeated changes never drift and the recipe is never changed. Results are shown as practical fractions and avoid floating-point artefacts. Ingredients can be marked as not scalable. Times and temperatures are never scaled. If the original servings are unknown, the app asks for them first. |
| Editing | Every field is editable: ingredient groups, adding/removing/reordering ingredients and steps, structured quantity/unit/name/note fields, categories, tags, notes and a cover image (photo library or camera). Drafts are saved automatically and restored after an accidental close. You are warned before unsaved changes are discarded. |
| Cooking mode | Large type, ingredient and step check boxes, an optional one-step-at-a-time view with previous/next, a progress bar and serving adjustment. Uses the Screen Wake Lock API where supported and says so when it isn't. Progress survives closing the app and can be reset. Checking items never changes the recipe. |
| Week planner | Monday to Sunday, dinners only. Plan one or more recipes per day, each with its own servings. Replace, remove, open, and move between weeks. Build a shopping list from selected days or the whole week. |
| Shopping list | Grouped by recipe and never merged across recipes, at the planned servings. Check boxes, manual items (shown separately), edit or remove items, remove whole recipe groups, clear completed, uncheck all, copy as text and share through the Web Share API. Everything persists. |
| Backup | Versioned ZIP (JSON plus image files). It is fully validated before import. You can merge (with a conflict policy) or replace (only after you confirm). Restores run as one atomic transaction. The app shows the last backup date and gives a monthly reminder. |
| PWA | Manifest, maskable icons, standalone mode, offline app shell, an update prompt, and install instructions per platform. OCR files are cached for offline use only after they have been downloaded. |
| Settings | Light, dark or system theme. Storage usage and persistent-storage status. Backup and restore. OCR offline download. Category management. Install help, app version, and a full reset with typed confirmation. |

## Tech stack

React 19, TypeScript (strict), Vite 8, Tailwind CSS 4, Dexie 4 (IndexedDB), Tesseract.js 7, lucide-react, vite-plugin-pwa (Workbox), fflate (ZIP), Vitest, ESLint, and Playwright for the end-to-end script.

All dependencies are bundled. The OCR engine and the Dutch and English language files are copied from `node_modules` into the build (`/ocr/…`), so no CDN is ever contacted.

## Project structure

```
recipe-app/
├── index.html                 App shell (theme applied before first paint)
├── vite.config.ts             Base path, PWA/Workbox config, OCR asset bundling, Vitest
├── public/                    Favicon and PWA icons
├── scripts/
│   ├── e2e.mjs                End-to-end acceptance run in Chromium (npm run e2e)
│   ├── serve.mjs              Static server that mimics GitHub Pages sub-paths
│   └── generate-icons.mjs     Re-renders the PNG icons from public/favicon.svg
├── src/
│   ├── types.ts               Versioned data model
│   ├── db/
│   │   ├── db.ts              Dexie schema and migrations
│   │   └── repo.ts            All reads and writes (transactions, backup/restore)
│   ├── lib/                   Framework-free logic (unit-tested)
│   │   ├── quantity.ts        Numbers, fractions, ranges, formatting
│   │   ├── units.ts           Unit recognition and metric conversion
│   │   ├── ingredientParser.ts
│   │   ├── recipeParser.ts    Sections, metadata, noise removal, steps
│   │   ├── duration.ts        "1 uur 20 min" → 80
│   │   ├── scaling.ts         Serving calculator and display
│   │   ├── shoppingList.ts
│   │   ├── backup.ts          ZIP format, validation, merge planning
│   │   ├── recipeModel.ts     Normalisation of old or imported records
│   │   ├── duplicates.ts      Duplicate detection
│   │   ├── ocr.ts / ocrMerge.ts
│   │   ├── image.ts           Resize, compress, hash
│   │   ├── router.tsx         Hash router with an unsaved-changes guard
│   │   └── …
│   ├── hooks/                 Theme, wake lock, PWA install, settings, image URLs
│   ├── components/            UI primitives, dialogs, editor parts
│   └── pages/                 Recipes, detail, editor, cooking, planner, import, shopping, settings
└── tests/                     Vitest unit and IndexedDB integration tests
```

## Local development

Requirements: Node.js 20 or newer (22 recommended) and npm.

```bash
cd recipe-app
npm ci              # install exact dependency versions
npm run dev         # http://localhost:5173 (service worker disabled in dev)
npm test            # unit and integration tests (Vitest, fake IndexedDB)
npm run lint        # ESLint
npm run typecheck   # TypeScript
npm run build       # type-check + production build into dist/
npm run preview     # serve dist/ locally, with the service worker enabled
npm run e2e         # build v1 and v2, then run the full acceptance scenario in Chromium
```

`npm run e2e` needs Playwright with Chromium available (`npm i -g playwright && npx playwright install chromium`). It serves the build under `/LAMPCRISPR/recipes/` to mimic GitHub Pages. It covers paste import, multi-screenshot OCR, editing, scaling 4 → 8 → 4, drafts, duplicates, persistence across restarts, the planner, the shopping list, cooking-mode persistence, backup export and restore, offline use, offline OCR, and an app update from v1 to v2 without data loss. It writes screenshots to `$E2E_OUT` (default: a temp folder).

To test against a sub-path manually:

```bash
BASE_PATH=/my-repo/recipes/ npm run build
node scripts/serve.mjs dist /my-repo/recipes/ 4173   # http://localhost:4173/my-repo/recipes/
```

## Deploying to GitHub Pages

The workflow `.github/workflows/deploy-pages.yml` (at the repository root) runs on every push to `main`. It lints, tests and builds the app, then publishes:

- `https://<user>.github.io/<repository>/`: the existing contents of `docs/` (the LAMP crRNA Designer), unchanged
- `https://<user>.github.io/<repository>/recipes/`: this app

### One-time setup

1. Merge this work into `main` (or push it there).
2. On GitHub, open **Settings → Pages**.
3. Under **Build and deployment → Source**, choose **GitHub Actions**. This replaces "Deploy from a branch"; the workflow still publishes `docs/` at the root.
4. Open the **Actions** tab and wait for **Deploy GitHub Pages** to finish, or start it with **Run workflow**.
5. Open `https://<user>.github.io/<repository>/recipes/`.

The base path is computed from the repository name (`BASE_PATH=/<repository>/recipes/`). Vite uses it for asset URLs, the manifest `start_url` and `scope`, and the service-worker scope. Routing uses URL hashes (`#/recipe/…`), so deep links work on GitHub Pages without 404 workarounds and keep working offline.

### Moving the app to its own repository (optional)

1. Copy the `recipe-app/` folder into the new repository.
2. Copy the workflow and change it to build in that folder and upload `recipe-app/dist` directly, with `BASE_PATH: /${{ github.event.repository.name }}/`. Remove the "Assemble site" step.
3. For a user site (`<user>.github.io`) or a custom domain, use `BASE_PATH: /`.

Installed copies of the app keep the data of the URL they were installed from. If you change the URL, make a backup at the old address and restore it at the new one.

## Installing the app

**Android (Chrome, Edge, Samsung Internet)**
1. Open the app URL.
2. Tap **Install** in **Settings → Install the app**, or use the browser menu **⋮ → Install app / Add to Home screen**.

**iPhone and iPad (Safari)**
1. Open the app URL in **Safari**.
2. Tap the **Share** button, then **Add to Home Screen**, then **Add**.
3. Start the app from the home-screen icon. On iOS, data in an installed web app is kept separately from Safari's, so import or restore your recipes inside the installed app.

**Desktop (Chrome / Edge)**: click the install icon in the address bar. **Safari on macOS**: File → Add to Dock.

After the first visit, the app shell works offline. To use screenshot import offline, open **Settings → Offline text recognition → Download for offline use** once (about 10 MB). The first screenshot import you do online also caches these files.

When a new version is deployed, the app shows **"A new version is available"**. Tap **Update** to reload. Your data in IndexedDB is not touched by updates.

## Backup and restore

**Create a backup**: Settings → Backup and restore → **Download backup**. On phones that support it, **Save to Files…** opens the share sheet so you can save to iCloud Drive or Google Drive. The date of the last successful backup is shown. A monthly reminder appears in the library (you can turn it off).

**File format** (`recipe-library-backup-YYYY-MM-DD.zip`):

```
manifest.json      { "format": "recipe-library-backup", "formatVersion": 1, "appVersion", "createdAt", "counts" }
data.json          recipes, categories, mealPlan, shoppingGroups, shoppingItems, cookingProgress, settings, images (metadata)
images/<sha256>.webp|jpg|png
```

- Image files are named after the SHA-256 of their contents. Identical images are stored once, and their integrity is checked on import.
- Included settings: theme, view, sort and reminder preference. Device-specific values (such as the last backup date) and unsaved editing drafts are not included.

**Restore**: Settings → **Restore from file**. The whole file is validated first (ZIP structure, format version, every record, every image checksum). If anything is wrong, nothing is changed and you see what failed. Then choose:

- **Merge with existing data** (default). Adds what is missing and never deletes anything. If the same recipe exists on both sides, you choose: keep the most recently edited version, keep this device's version, or keep both (the backup's version is added as a copy). Identical recipes, including the same recipe stored under a different id, are skipped.
- **Replace all data**. Wipes this device's data and restores the backup exactly. You must type `REPLACE` to confirm.

Both run inside a single IndexedDB transaction: a failure part-way rolls everything back. Backups made by a newer app version are refused with a request to update the app first.

## How data is stored

| Table | Contents |
| --- | --- |
| `recipes` | Recipe documents (`schemaVersion` 2) |
| `images` | Compressed cover images (WebP or JPEG, max. 1600 px), keyed by SHA-256 |
| `categories` | Custom categories |
| `mealPlan` | Planned dinners (date, recipe, servings) |
| `shoppingGroups`, `shoppingItems` | Shopping list |
| `cookingProgress` | Check marks and current step per recipe |
| `drafts` | Autosaved editor and import drafts |
| `settings` | Preferences and the last backup date |

Schema changes go through Dexie versions in `src/db/db.ts`. Never edit an existing version. Add `this.version(n + 1)` with an `upgrade()` function, and extend `normalizeRecipe()` for the new fields. `tests/migrations.test.ts` shows how to test an upgrade from an older database.

The app asks the browser for persistent storage (`navigator.storage.persist()`) after the first recipe is saved. Settings shows whether it was granted, along with current usage. Storage-quota errors are reported with advice, and existing data is never discarded. Screenshots used for OCR are only kept if you choose one as the cover image. Images no longer used by any recipe or draft are removed automatically.

## Known limitations

- **Browser storage is not a backup.** Clearing site data, uninstalling the browser, or losing the device deletes your library. Safari can remove data of websites (not installed home-screen apps) that have not been used for a while. Install the app and export backups regularly.
- **No sync between devices.** This is by design: there is no server. To move data, export a backup on one device and restore it on the other.
- **Text recognition** quality depends on the screenshot: sharp, uncropped text on a plain background works best. HEIC photos are not supported (screenshots are PNG or JPEG). OCR uses a lot of memory on very old phones. Offline OCR has been verified in Chromium. Safari stores the files in the same way, but has not been tested here on a real iPhone.
- **Parsing is rule-based.** It handles common Dutch and English layouts well, but unusual layouts, several recipes on one page, or heavily formatted text may need manual corrections in the preview. Only Dutch and English are recognised for parsing and OCR. Other languages can still be pasted and edited manually.
- **Conversions**: cups use the US cup (236.6 ml) and fluid ounces the US fl oz. Pints, quarts and gallons are flagged instead of converted. Nothing is converted from volume to weight. Word forms are not adjusted when scaling ("1 uien").
- **Wake lock** needs browser support (Chrome, Edge, Safari 16.4+). Elsewhere the screen may dim, and cooking mode says so.
- **Web Share** (share list, save backup to Files) is only offered where the browser supports it. Otherwise use copy or download.
- URLs use a hash (`…/recipes/#/recipe/<id>`) so they work on GitHub Pages and offline.
- `npm audit` reports moderate advisories in `glob`/`minimatch` pulled in by `workbox-build`. They are build-time tools only and are not shipped to the browser.
