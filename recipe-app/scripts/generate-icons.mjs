// Renders the PWA icons from SVG with the pre-installed Playwright Chromium.
// Usage: node scripts/generate-icons.mjs
import { createRequire } from 'node:module';
const { chromium } = createRequire(import.meta.url)('playwright');
import { readFileSync, writeFileSync } from 'node:fs';

const svg = readFileSync(new URL('../public/favicon.svg', import.meta.url), 'utf8');
// Maskable icons need the motif inside the central 80 % safe zone and a full-bleed background.
const maskable = svg
  .replace('rx="112"', 'rx="0"')
  .replace('<g ', '<g transform="translate(51.2 51.2) scale(0.8)" ');

const targets = [
  { file: 'pwa-192x192.png', size: 192, src: svg, transparent: true },
  { file: 'pwa-512x512.png', size: 512, src: svg, transparent: true },
  { file: 'maskable-512x512.png', size: 512, src: maskable, transparent: false },
  // iOS ignores transparency; use the full-bleed variant with the same safe zone.
  { file: 'apple-touch-icon.png', size: 180, src: maskable, transparent: false },
];

const browser = await chromium.launch();
const page = await browser.newPage({ deviceScaleFactor: 1 });
for (const t of targets) {
  await page.setViewportSize({ width: t.size, height: t.size });
  await page.setContent(
    `<html><body style="margin:0;background:transparent">${t.src.replace('<svg ', `<svg width="${t.size}" height="${t.size}" `)}</body></html>`,
  );
  const buf = await page.screenshot({ omitBackground: t.transparent, clip: { x: 0, y: 0, width: t.size, height: t.size } });
  writeFileSync(new URL(`../public/${t.file}`, import.meta.url), buf);
  console.log('wrote', t.file);
}
await browser.close();
