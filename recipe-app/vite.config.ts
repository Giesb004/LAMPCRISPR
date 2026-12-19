/// <reference types="vitest/config" />
import { readFileSync, existsSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, join } from 'node:path';
import { defineConfig, type Plugin } from 'vite';
import react from '@vitejs/plugin-react';
import tailwindcss from '@tailwindcss/vite';
import { VitePWA } from 'vite-plugin-pwa';

const require = createRequire(import.meta.url);
const pkg = JSON.parse(readFileSync(new URL('./package.json', import.meta.url), 'utf8')) as { version: string };

/**
 * GitHub Pages serves the app from a sub path such as /<repo>/recipes/.
 * The deployment workflow sets BASE_PATH; locally the app runs from /.
 */
const rawBase = process.env.BASE_PATH ?? '/';
const base = rawBase.endsWith('/') ? rawBase : `${rawBase}/`;

/** OCR engine files served from the app's own origin (no CDN). */
function ocrAssets(): Plugin {
  const tesseractDist = join(dirname(require.resolve('tesseract.js/package.json')), 'dist');
  const coreDir = dirname(require.resolve('tesseract.js-core/package.json'));
  const langDir = (lang: string) =>
    join(dirname(require.resolve(`@tesseract.js-data/${lang}/package.json`)), '4.0.0_best_int');

  const files: Record<string, string> = {
    'ocr/worker.min.js': join(tesseractDist, 'worker.min.js'),
    'ocr/core/tesseract-core-lstm.wasm.js': join(coreDir, 'tesseract-core-lstm.wasm.js'),
    'ocr/core/tesseract-core-simd-lstm.wasm.js': join(coreDir, 'tesseract-core-simd-lstm.wasm.js'),
    'ocr/core/tesseract-core-relaxedsimd-lstm.wasm.js': join(coreDir, 'tesseract-core-relaxedsimd-lstm.wasm.js'),
    'ocr/lang/eng.traineddata.gz': join(langDir('eng'), 'eng.traineddata.gz'),
    'ocr/lang/nld.traineddata.gz': join(langDir('nld'), 'nld.traineddata.gz'),
  };
  for (const [name, path] of Object.entries(files)) {
    if (!existsSync(path)) throw new Error(`OCR asset missing for ${name}: ${path}`);
  }

  return {
    name: 'recipe-ocr-assets',
    configureServer(server) {
      server.middlewares.use((req, res, next) => {
        const url = (req.url ?? '').split('?')[0];
        const rel = url.startsWith(base) ? url.slice(base.length) : url.replace(/^\//, '');
        const file = files[rel];
        if (!file) return next();
        res.setHeader('Content-Type', rel.endsWith('.gz') ? 'application/octet-stream' : 'text/javascript');
        res.end(readFileSync(file));
      });
    },
    generateBundle() {
      for (const [fileName, path] of Object.entries(files)) {
        this.emitFile({ type: 'asset', fileName, source: readFileSync(path) });
      }
    },
  };
}

export default defineConfig({
  base,
  define: {
    __APP_VERSION__: JSON.stringify(process.env.APP_VERSION ?? pkg.version),
  },
  plugins: [
    react(),
    tailwindcss(),
    ocrAssets(),
    VitePWA({
      registerType: 'prompt',
      injectRegister: false,
      includeAssets: ['favicon.svg', 'apple-touch-icon.png'],
      manifest: {
        id: base,
        name: 'Recipe Library',
        short_name: 'Recipes',
        description: 'Your personal recipe library, week planner and shopping list. Works offline; your data stays on your device.',
        lang: 'en',
        start_url: base,
        scope: base,
        display: 'standalone',
        orientation: 'portrait',
        background_color: '#f7f5f0',
        theme_color: '#f7f5f0',
        categories: ['food', 'lifestyle', 'productivity'],
        icons: [
          { src: 'pwa-192x192.png', sizes: '192x192', type: 'image/png' },
          { src: 'pwa-512x512.png', sizes: '512x512', type: 'image/png' },
          { src: 'maskable-512x512.png', sizes: '512x512', type: 'image/png', purpose: 'maskable' },
        ],
      },
      workbox: {
        globPatterns: ['**/*.{js,css,html,svg,png,ico,webmanifest}'],
        globIgnores: ['ocr/**'],
        navigateFallback: 'index.html',
        cleanupOutdatedCaches: true,
        maximumFileSizeToCacheInBytes: 4 * 1024 * 1024,
        runtimeCaching: [
          {
            // OCR engine and language files: downloaded once, then served offline.
            urlPattern: ({ url }) => url.pathname.includes('/ocr/'),
            handler: 'CacheFirst',
            options: {
              cacheName: 'ocr-assets',
              cacheableResponse: { statuses: [200] },
            },
          },
        ],
      },
      devOptions: { enabled: false },
    }),
  ],
  build: {
    target: 'es2022',
    chunkSizeWarningLimit: 900,
  },
  test: {
    environment: 'node',
    include: ['tests/**/*.test.ts'],
  },
});
