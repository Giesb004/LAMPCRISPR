import { parseNumber } from './quantity';

const NUM = '(\\d+(?:[.,]\\d+)?\\s*[½¼¾]?|[½¼¾])';

/**
 * Parses a free-text duration ("1 uur 20 min", "1h20", "45 minutes",
 * "anderhalf uur", "1:30") to minutes. Returns null when no duration is found.
 */
export function parseDuration(input: string): number | null {
  const text = input.toLowerCase().replace(/\s+/g, ' ').trim();
  if (!text) return null;

  if (/\banderhalf uur\b/.test(text)) return 90;
  if (/\bdrie kwartier\b/.test(text)) return 45;
  if (/\b(een |1 )?half uur\b/.test(text) && !/\d+\s*(?:uur|u)\b/.test(text)) return 30;
  if (/\b(een |1 )?kwartier\b/.test(text) && !/\d/.test(text)) return 15;

  // "1:30" (h:mm) when followed by an hour word or standing alone
  const clock = /\b(\d{1,2}):([0-5]\d)\s*(?:h|uur|hours?|hrs?)?\b/.exec(text);
  if (clock && !/\d+\s*min/.test(text)) return Number(clock[1]) * 60 + Number(clock[2]);

  // Compact "1h20", "1u20", "1h 20m"
  const compact = /\b(\d+)\s*(?:h|u)\s*(\d{1,2})\s*(?:m|min)?\b/.exec(text);
  if (compact) return Number(compact[1]) * 60 + Number(compact[2]);

  let total = 0;
  let found = false;
  const hourRe = new RegExp(`${NUM}\\s*(?:hours?|hrs?\\.?|h\\b|uur|uren|u\\b)`, 'g');
  for (const m of text.matchAll(hourRe)) {
    const n = parseNumber(m[1].replace(/\s+/g, ''));
    if (n) {
      total += n.value * 60;
      found = true;
    }
  }
  const minRe = new RegExp(`${NUM}\\s*(?:minutes?|minuten|minuut|mins?\\.?|m\\b|min\\.)`, 'g');
  for (const m of text.matchAll(minRe)) {
    const n = parseNumber(m[1].replace(/\s+/g, ''));
    if (n) {
      total += n.value;
      found = true;
    }
  }
  if (!found) return null;
  const minutes = Math.round(total);
  return minutes > 0 && minutes < 60 * 24 * 7 ? minutes : null;
}

/** Formats minutes as "45 min", "1 h 20 min". */
export function formatDuration(minutes: number | null | undefined): string {
  if (minutes === null || minutes === undefined || !Number.isFinite(minutes) || minutes <= 0) return '';
  const h = Math.floor(minutes / 60);
  const m = Math.round(minutes % 60);
  if (h === 0) return `${m} min`;
  if (m === 0) return `${h} h`;
  return `${h} h ${m} min`;
}
