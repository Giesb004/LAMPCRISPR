/**
 * Deterministic, rule-based recipe text parser.
 *
 * Works on pasted text and OCR output in Dutch and English. It never invents
 * content: anything it cannot read reliably is left empty and reported as a
 * warning so the user can review it before saving.
 */
import type { Ingredient, IngredientGroup, Recipe, RecipeLanguage, Step } from '../types';
import { RECIPE_SCHEMA_VERSION } from '../types';
import { parseDuration } from './duration';
import { createId } from './ids';
import { looksLikeIngredient, parseIngredient, stripBullet } from './ingredientParser';
import { parseLeadingQuantity } from './quantity';
import { convertTemperaturesInText } from './units';

export interface ParseResult {
  recipe: Recipe;
  warnings: string[];
}

type Section = 'preamble' | 'ingredients' | 'steps' | 'notes' | 'ignore';

const INGREDIENT_HEADER =
  /^(?:ingredi[eë]nten|ingredients?|benodigdheden|nodig|wat heb je nodig|wat je nodig hebt|boodschappen(?:lijst)?|you(?:'|’)?ll need|you will need|what you(?:'|’)?ll need|what you need|shopping list)\b(?:\s*\(.*\))?\s*:?$/i;
const STEP_HEADER =
  /^(?:bereiding(?:swijze)?|werkwijze|instructies|aan de slag|zo maak je het|zo maak je dit|zo maak je 't|stappenplan|instructions?|directions?|method|preparation|steps|how to make(?: it)?|to make|bereiden)\b\s*:?$/i;
const NOTES_HEADER =
  /^(?:tips?|notes?|recipe notes|opmerkingen|notities|variatie(?:s|tips?)?|variations?|serving suggestions?|serveertips?|bewaartips?|storage|cook(?:'|’)?s notes?|good to know|goed om te weten)\b\s*:?$/i;
const COMMENTS_HEADER =
  /^(?:\d+\s+)?(?:comments?|reacties|reviews?|leave a (?:comment|reply|review)|laat een reactie achter|plaats een reactie|reageer)\b/i;
const NUTRITION_HEADER = /^(?:nutrition(?:al)?(?: info(?:rmation)?| facts)?|voedingswaarden?(?: per portie)?|per portie|per serving)\b\s*:?/i;

const NOISE_PATTERNS: RegExp[] = [
  /^(?:advertisement|advertentie|advertenties|sponsored|gesponsord|ad|reclame|scroll to continue)$/i,
  /\b(?:subscribe|abonneer|newsletter|nieuwsbrief|sign up|aanmelden|log ?in|inloggen|cookies?|privacy(?: policy)?|terms of (?:use|service)|all rights reserved|alle rechten voorbehouden)\b/i,
  /©|\bcopyright\b/i,
  /^(?:jump to recipe|jump to video|print(?: recipe)?|pin(?: recipe)?|save(?: recipe)?|bewaar(?: recept)?|rate (?:this )?recipe|beoordeel|share|deel(?: dit)?(?: recept)?|delen|opslaan|favoriet)$/i,
  /\b(?:facebook|instagram|pinterest|twitter|whatsapp|tiktok|youtube)\b/i,
  /^(?:https?:\/\/|www\.)\S+$/i,
  /^\d{1,2}[:.]\d{2}(?:\s*(?:am|pm))?(?:\s.*)?$/i, // phone status bar clock
  /^\d{1,3}\s?%$/,
  /^(?:<|←|‹|terug|back|home|menu|zoeken|search|sluiten|close)\b.{0,20}$/i,
  /^(?:read more|lees meer|lees ook|bekijk ook|meer recepten|more recipes|related(?: recipes)?|gerelateerd|you may also like|dit vind je misschien ook lekker|also try|probeer ook)\b/i,
  /^(?:video|watch the video|bekijk de video|afbeelding|image|foto|photo)$/i,
  /^[^\p{L}\p{N}]+$/u, // only symbols / emoji
  /^.$/,
];

const SHORT_NOISE = /\b(?:share|deel|print|pin|save|bewaar|like|volg ons|follow us|klik hier|click here|tap|swipe|download the app|download de app)\b/i;

const META_SERVINGS = [
  /\b(?:serves|servings?|yield|yields|makes|porties?|personen|aantal personen|voor)\s*:?\s*(\d+)(?:\s*(?:-|–|tot|to)\s*(\d+))?/i,
  /\b(\d+)(?:\s*(?:-|–|tot|to)\s*(\d+))?\s*(?:personen|persoon|pers\.?|porties?|servings?|people|persons|eters)\b/i,
];

const PREP_LABEL = /\b(?:prep(?:aration)?(?:\s*time)?|voorbereiding(?:stijd)?|voorbereiden|bereidingstijd|bereiden|actief|active time|hands[- ]on)\b/i;
const COOK_LABEL = /\b(?:cook(?:ing)?(?:\s*time)?|bake(?:\s*time)?|baking time|kooktijd|baktijd|oventijd|in de oven|stooftijd|grilltijd)\b/i;
const TOTAL_LABEL = /\b(?:total(?:\s*time)?|totale?\s*tijd|totaal|ready in|klaar in|tijd|time)\b/i;
const WAIT_LABEL = /\b(?:wachttijd|rusttijd|marineren|rest(?:ing)? time|chill(?:ing)? time|marinate|koeltijd)\b/i;

export function detectLanguage(text: string): RecipeLanguage | null {
  const words = text.toLowerCase().match(/[a-zà-ÿ]+/g) ?? [];
  if (words.length < 5) return null;
  const nl = new Set(['de', 'het', 'een', 'en', 'met', 'van', 'voor', 'je', 'in', 'op', 'tot', 'snijd', 'voeg', 'toe', 'bak', 'kook', 'minuten', 'eetlepel', 'theelepel', 'peper', 'zout', 'ui', 'boter', 'personen', 'bereiding', 'ingrediënten', 'ingredienten', 'dan', 'tot', 'laat', 'roer', 'ongeveer', 'goed', 'pan', 'oven', 'graden', 'stukjes', 'fijn', 'aan', 'uit', 'om']);
  const en = new Set(['the', 'and', 'with', 'of', 'to', 'a', 'in', 'for', 'into', 'add', 'until', 'minutes', 'cup', 'cups', 'tablespoon', 'teaspoon', 'pepper', 'salt', 'onion', 'butter', 'servings', 'instructions', 'ingredients', 'then', 'stir', 'heat', 'about', 'over', 'large', 'chopped', 'bake', 'preheat', 'oven', 'degrees', 'it', 'your', 'from']);
  let nlScore = 0;
  let enScore = 0;
  for (const w of words) {
    if (nl.has(w)) nlScore += 1;
    if (en.has(w)) enScore += 1;
  }
  if (nlScore === 0 && enScore === 0) return null;
  if (nlScore > enScore * 1.3) return 'nl';
  if (enScore > nlScore * 1.3) return 'en';
  return null;
}

function normalizeText(raw: string): string[] {
  return raw
    .replace(/\r\n?/g, '\n')
    .replace(/\u00a0/g, ' ')
    .replace(/[\u200b-\u200d\ufeff]/g, '')
    .replace(/[ \t]+/g, ' ')
    .split('\n')
    .map((l) => l.trim());
}

function isNoise(line: string): boolean {
  if (!line) return false;
  if (NOISE_PATTERNS.some((re) => re.test(line))) return true;
  if (line.length <= 40 && SHORT_NOISE.test(line) && !parseLeadingQuantity(line)) return true;
  return false;
}

function headerText(line: string): string {
  return stripBullet(line).replace(/^#+\s*/, '').replace(/[*_]+/g, '').trim();
}

interface Metadata {
  servings: number | null;
  servingsRange: boolean;
  prepTime: number | null;
  cookTime: number | null;
  totalTime: number | null;
  unlabeledTime: number | null;
}

/** Extracts servings and times from a line; returns true when the line was metadata. */
function readMetadata(line: string, meta: Metadata, allowLoose: boolean): boolean {
  const segments = line.split(/\s*(?:\||•|·|—|–\s|\s-\s|;|\/\s)\s*/).filter(Boolean);
  let consumedAll = true;
  let consumedAny = false;

  for (const segment of segments) {
    let consumed = false;
    const hasDuration = parseDuration(segment) !== null;
    if (hasDuration && !WAIT_LABEL.test(segment) && segment.length <= 60) {
      const minutes = parseDuration(segment);
      if (PREP_LABEL.test(segment)) {
        meta.prepTime ??= minutes;
        consumed = true;
      } else if (COOK_LABEL.test(segment)) {
        meta.cookTime ??= minutes;
        consumed = true;
      } else if (TOTAL_LABEL.test(segment)) {
        meta.totalTime ??= minutes;
        consumed = true;
      } else if (allowLoose && /^[^\p{L}]*\d[\d\s.,½¼¾]*(?:h|u|uur|uren|hours?|hrs?|min(?:uten|utes?|s)?\.?)(?:\s*\d+\s*(?:min(?:uten|utes?|s)?\.?|m))?[^\p{L}]*$/iu.test(segment)) {
        meta.unlabeledTime ??= minutes;
        consumed = true;
      }
    } else if (hasDuration && WAIT_LABEL.test(segment) && segment.length <= 60) {
      consumed = true; // waiting time is informational only
    }
    if (!consumed && segment.length <= 60) {
      for (const re of META_SERVINGS) {
        const m = re.exec(segment);
        if (!m) continue;
        // "voor 4" must not swallow ingredient lines like "voor de saus"
        const n = Number(m[1]);
        if (n > 0 && n <= 100) {
          if (meta.servings === null) {
            meta.servings = n;
            meta.servingsRange = Boolean(m[2]);
          }
          consumed = true;
        }
        break;
      }
    }
    if (consumed) consumedAny = true;
    else consumedAll = false;
  }
  return consumedAny && (consumedAll || line.length <= 80);
}

function isGroupHeader(line: string): boolean {
  const text = headerText(line);
  if (!text || text.length > 50) return false;
  if (parseLeadingQuantity(text) && !/^(?:voor|for)\b/i.test(text)) return false;
  const words = text.split(/\s+/).length;
  if (words > 7) return false;
  if (/:$/.test(text)) return true;
  if (/^(?:voor (?:de|het|een)|for (?:the|a))\b/i.test(text)) return true;
  if (text === text.toUpperCase() && /\p{L}{3,}/u.test(text) && words <= 4) return true;
  return false;
}

function cleanGroupName(line: string): string {
  return headerText(line).replace(/:$/, '').trim();
}

function shouldJoinIngredient(prev: string, line: string): boolean {
  if (!prev) return false;
  if (/[,(\-–/]$/.test(prev) || /\b(?:en|and|of|or|met|with|in)$/i.test(prev)) return true;
  if (/^\(/.test(line)) return true;
  if (/^(?:en|and|of|or|met|with|plus)\s/.test(line)) return true;
  // Unbalanced parenthesis on the previous line
  const open = (prev.match(/\(/g) ?? []).length;
  const close = (prev.match(/\)/g) ?? []).length;
  return open > close;
}

const STEP_MARKER = /^(?:(?:stap|step)\s*)?(\d{1,2})\s*[.):]\s+(?=\S)/i;
const STEP_ONLY = /^(?:stap|step)\s*(\d{1,2})\s*:?$/i;

function joinLines(a: string, b: string): string {
  if (!a) return b;
  if (/[A-Za-zÀ-ÿ]-$/.test(a) && /^[a-zà-ÿ]/.test(b)) return a.slice(0, -1) + b;
  return `${a} ${b}`;
}

function buildSteps(lines: string[]): Step[] {
  // lines include '' to mark paragraph breaks
  const hasNumbers = lines.some((l) => STEP_MARKER.test(l) || STEP_ONLY.test(l));
  const content = lines.filter((l) => l !== '');
  const unfinished = content.filter((l) => !/[.!?:)]$/.test(l)).length;
  // OCR output wraps sentences over several lines; pasted text usually has one step per line.
  const wrapped = content.length > 0 && unfinished / content.length >= 0.3;
  const hasParagraphs = wrapped && lines.some((l, i) => l === '' && i > 0 && i < lines.length - 1);
  const steps: string[] = [];
  let current = '';
  let pendingHeading = '';

  const flush = () => {
    const text = current.trim();
    if (text) steps.push(text);
    current = '';
  };

  for (const raw of lines) {
    if (raw === '') {
      if (!hasNumbers) flush();
      continue;
    }
    const line = raw.replace(/^\s*[-–—•·*▪◦●]\s*/, '');
    if (STEP_ONLY.test(line)) {
      flush();
      continue;
    }
    const marker = STEP_MARKER.exec(line);
    if (marker) {
      flush();
      current = pendingHeading ? `${pendingHeading}: ` : '';
      pendingHeading = '';
      current += line.slice(marker[0].length);
      continue;
    }
    const heading = /^([^.!?]{2,40}):$/.exec(line);
    if (heading && !current.endsWith(',')) {
      flush();
      pendingHeading = heading[1];
      continue;
    }
    if (pendingHeading && !current) {
      current = `${pendingHeading}: `;
      pendingHeading = '';
    }
    if (hasNumbers || hasParagraphs) {
      current = joinLines(current, line);
    } else {
      current = joinLines(current, line);
      if (/[.!?)]$/.test(line)) flush();
    }
  }
  flush();
  return steps.map((text) => ({ id: createId(), text: convertTemperaturesInText(text).text }));
}

function pickTitle(candidates: string[]): string {
  for (const line of candidates) {
    const text = headerText(line);
    if (text.length < 3 || text.length > 90) continue;
    if (!/\p{L}{2,}/u.test(text)) continue;
    if (/:$/.test(text)) continue;
    if (text.split(/\s+/).length > 14) continue;
    if (looksLikeIngredient(text) && parseLeadingQuantity(text)) continue;
    if (/^(?:recept|recipe)$/i.test(text)) continue;
    return text.replace(/^(?:recept|recipe)\s*[:\-–]\s*/i, '').trim();
  }
  return '';
}

export function emptyRecipe(): Recipe {
  const now = Date.now();
  return {
    id: createId(),
    schemaVersion: RECIPE_SCHEMA_VERSION,
    title: '',
    language: null,
    servings: null,
    prepTime: null,
    cookTime: null,
    totalTime: null,
    ingredientGroups: [{ id: createId(), name: null, ingredients: [] }],
    steps: [],
    notes: '',
    imageId: null,
    categories: [],
    tags: [],
    favorite: false,
    createdAt: now,
    updatedAt: now,
  };
}

/** Parses unstructured recipe text into an editable recipe draft. */
export function parseRecipeText(raw: string): ParseResult {
  const allLines = normalizeText(raw);
  const language = detectLanguage(raw);
  const warnings: string[] = [];
  const meta: Metadata = {
    servings: null,
    servingsRange: false,
    prepTime: null,
    cookTime: null,
    totalTime: null,
    unlabeledTime: null,
  };

  const preamble: string[] = [];
  const ingredientLines: { text: string; group: string | null }[] = [];
  const stepLines: string[] = [];
  const noteLines: string[] = [];
  let section: Section = 'preamble';
  let sawHeader = false;
  let currentGroup: string | null = null;

  for (const line of allLines) {
    if (line === '') {
      if (section === 'steps') stepLines.push('');
      if (section === 'notes') noteLines.push('');
      continue;
    }
    const header = headerText(line);
    if (COMMENTS_HEADER.test(header) && header.length <= 40 && (sawHeader || section !== 'preamble')) {
      section = 'ignore';
      continue;
    }
    if (INGREDIENT_HEADER.test(header)) {
      section = 'ingredients';
      sawHeader = true;
      currentGroup = null;
      // "Ingrediënten (4 personen)" carries servings
      readMetadata(header, meta, false);
      continue;
    }
    if (STEP_HEADER.test(header)) {
      section = 'steps';
      sawHeader = true;
      continue;
    }
    if (NOTES_HEADER.test(header)) {
      section = 'notes';
      sawHeader = true;
      continue;
    }
    if (NUTRITION_HEADER.test(header)) {
      section = 'ignore';
      continue;
    }
    if (section === 'ignore') {
      // A later real header re-enables parsing (handled above); everything else is skipped.
      continue;
    }
    if (isNoise(line)) continue;
    if (section !== 'steps' && section !== 'notes' && readMetadata(line, meta, section === 'preamble')) continue;

    switch (section) {
      case 'preamble':
        preamble.push(line);
        break;
      case 'ingredients': {
        if (isGroupHeader(line) && !looksLikeIngredient(line)) {
          currentGroup = cleanGroupName(line);
          continue;
        }
        const prev = ingredientLines[ingredientLines.length - 1];
        if (prev && prev.group === currentGroup && shouldJoinIngredient(prev.text, line)) {
          prev.text = `${prev.text} ${line}`;
        } else {
          ingredientLines.push({ text: line, group: currentGroup });
        }
        break;
      }
      case 'steps':
        stepLines.push(line);
        break;
      case 'notes':
        noteLines.push(line);
        break;
    }
  }

  // Without explicit headers, find the ingredient block heuristically.
  let titleCandidates = preamble;
  if (!sawHeader || (ingredientLines.length === 0 && stepLines.length === 0)) {
    const lines = preamble;
    let start = -1;
    for (let i = 0; i < lines.length; i++) {
      if (looksLikeIngredient(lines[i]) && (i + 1 >= lines.length || looksLikeIngredient(lines[i + 1]) || STEP_MARKER.test(lines[i + 1]))) {
        start = i;
        break;
      }
    }
    if (start >= 0) {
      titleCandidates = lines.slice(0, start);
      let i = start;
      let group: string | null = null;
      for (; i < lines.length; i++) {
        const line = lines[i];
        if (STEP_MARKER.test(line) || STEP_ONLY.test(line)) break;
        if (looksLikeIngredient(line)) {
          const prev = ingredientLines[ingredientLines.length - 1];
          if (prev && shouldJoinIngredient(prev.text, line)) prev.text = `${prev.text} ${line}`;
          else ingredientLines.push({ text: line, group });
          continue;
        }
        if (isGroupHeader(line) && i + 1 < lines.length && looksLikeIngredient(lines[i + 1])) {
          group = cleanGroupName(line);
          continue;
        }
        const words = line.split(/\s+/).length;
        if (words <= 3 && !/[.!?]$/.test(line)) {
          ingredientLines.push({ text: line, group });
          continue;
        }
        break;
      }
      stepLines.push(...lines.slice(i));
    } else {
      // No ingredients found: numbered or long lines become steps, the rest is the title / story.
      const firstStep = lines.findIndex((l) => STEP_MARKER.test(l));
      if (firstStep >= 0) {
        titleCandidates = lines.slice(0, firstStep);
        stepLines.push(...lines.slice(firstStep));
      }
    }
  }

  const title = pickTitle(titleCandidates);

  // Group ingredients, preserving order of first appearance.
  const groups: IngredientGroup[] = [];
  for (const { text, group } of ingredientLines) {
    let target = groups[groups.length - 1];
    if (!target || target.name !== group) {
      target = { id: createId(), name: group, ingredients: [] };
      groups.push(target);
    }
    const ingredient: Ingredient = parseIngredient(text);
    if (ingredient.name || ingredient.quantity !== null) target.ingredients.push(ingredient);
  }
  if (groups.length === 0) groups.push({ id: createId(), name: null, ingredients: [] });

  const steps = buildSteps(stepLines);
  const notes = noteLines
    .join('\n')
    .replace(/\n{3,}/g, '\n\n')
    .trim();

  if (meta.totalTime === null && meta.unlabeledTime !== null) {
    meta.totalTime = meta.unlabeledTime;
    warnings.push('A time was found without a label; it was used as the total time. Please check it.');
  }

  if (!title) warnings.push('No title could be found. Please enter one.');
  if (meta.servings === null) {
    warnings.push('The number of servings was not found. Set it to enable the serving calculator.');
  } else if (meta.servingsRange) {
    warnings.push(`The servings were given as a range; ${meta.servings} was used. Please check it.`);
  }
  const ingredientCount = groups.reduce((n, g) => n + g.ingredients.length, 0);
  if (ingredientCount === 0) warnings.push('No ingredients were recognised.');
  if (steps.length === 0) warnings.push('No preparation steps were recognised.');
  const flagged = groups.flatMap((g) => g.ingredients).filter((i) => i.warning).length;
  if (flagged > 0) warnings.push(`${flagged} ingredient line${flagged === 1 ? ' needs' : 's need'} review.`);

  const recipe: Recipe = {
    ...emptyRecipe(),
    title,
    language,
    servings: meta.servings,
    prepTime: meta.prepTime,
    cookTime: meta.cookTime,
    totalTime: meta.totalTime,
    ingredientGroups: groups,
    steps,
    notes,
  };
  return { recipe, warnings };
}
