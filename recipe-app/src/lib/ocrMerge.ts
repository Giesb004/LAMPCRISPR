/**
 * Merges OCR text from consecutive screenshots of one recipe, removing lines
 * that appear at the bottom of one screenshot and again at the top of the next.
 */

function normalizeLine(line: string): string {
  return line
    .toLowerCase()
    .normalize('NFKD')
    .replace(/[\u0300-\u036f]/g, '')
    .replace(/[^a-z0-9½¼¾]+/g, '');
}

/** Normalised Levenshtein similarity in [0, 1]. */
export function similarity(a: string, b: string): number {
  if (a === b) return 1;
  if (!a.length || !b.length) return 0;
  const prev = new Array<number>(b.length + 1);
  const curr = new Array<number>(b.length + 1);
  for (let j = 0; j <= b.length; j++) prev[j] = j;
  for (let i = 1; i <= a.length; i++) {
    curr[0] = i;
    for (let j = 1; j <= b.length; j++) {
      const cost = a[i - 1] === b[j - 1] ? 0 : 1;
      curr[j] = Math.min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost);
    }
    for (let j = 0; j <= b.length; j++) prev[j] = curr[j];
  }
  return 1 - prev[b.length] / Math.max(a.length, b.length);
}

function linesMatch(a: string, b: string): boolean {
  const na = normalizeLine(a);
  const nb = normalizeLine(b);
  if (!na || !nb) return na === nb;
  return similarity(na, nb) >= 0.85;
}

export interface MergeResult {
  text: string;
  removedLines: number;
}

const MAX_OVERLAP = 25;
const MAX_LEADING_SKIP = 4;

/** Finds how many lines at the start of `next` repeat the end of `prev`. */
export function findOverlap(prev: string[], next: string[]): { skip: number; length: number } {
  const prevLines = prev.filter((l) => l.trim() !== '');
  const nextLines = next.filter((l) => l.trim() !== '');
  let best = { skip: 0, length: 0 };
  for (let skip = 0; skip <= Math.min(MAX_LEADING_SKIP, nextLines.length - 1); skip++) {
    const maxK = Math.min(MAX_OVERLAP, prevLines.length, nextLines.length - skip);
    for (let k = maxK; k >= 1; k--) {
      let ok = true;
      for (let i = 0; i < k; i++) {
        if (!linesMatch(prevLines[prevLines.length - k + i], nextLines[skip + i])) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      // A single short matching line is too weak to count as overlap.
      const chars = nextLines.slice(skip, skip + k).join('').length;
      if (k === 1 && chars < 12) continue;
      if (k > best.length) best = { skip, length: k };
      break;
    }
  }
  return best;
}

/** Joins OCR texts in order, removing duplicated overlap between neighbours. */
export function mergeOcrTexts(texts: string[]): MergeResult {
  let removedLines = 0;
  const parts: string[] = [];
  let previous: string[] = [];
  for (const raw of texts) {
    const lines = raw.replace(/\r\n?/g, '\n').split('\n').map((l) => l.trimEnd());
    if (previous.length) {
      const { skip, length } = findOverlap(previous, lines);
      if (length > 0) {
        // Remove the skipped header lines (status bar) and the overlapping lines.
        let nonEmptySeen = 0;
        let cut = 0;
        while (cut < lines.length && nonEmptySeen < skip + length) {
          if (lines[cut].trim() !== '') nonEmptySeen++;
          cut++;
        }
        removedLines += length;
        const rest = lines.slice(cut);
        parts.push(rest.join('\n'));
        previous = previous.concat(rest);
        continue;
      }
    }
    parts.push(lines.join('\n'));
    previous = previous.concat(lines);
  }
  const text = parts
    .map((p) => p.trim())
    .filter(Boolean)
    .join('\n\n')
    .replace(/\n{3,}/g, '\n\n');
  return { text, removedLines };
}
