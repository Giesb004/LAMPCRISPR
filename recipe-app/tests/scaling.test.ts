import { describe, expect, it } from 'vitest';
import { parseIngredient } from '../src/lib/ingredientParser';
import { displayIngredient, scaleFactor, scaleIngredient } from '../src/lib/scaling';

const line = (text: string, factor: number, lang: 'nl' | 'en' = 'nl') =>
  displayIngredient(parseIngredient(text), factor, lang).line;

describe('serving calculator', () => {
  it('uses adjusted = original × selected / original', () => {
    expect(scaleFactor(4, 8)).toBe(2);
    expect(scaleFactor(4, 2)).toBe(0.5);
    expect(scaleFactor(null, 8)).toBe(1);
  });

  it('doubles from four to eight servings', () => {
    const f = scaleFactor(4, 8);
    expect(line('200 g bloem', f)).toBe('400 g bloem');
    expect(line('2 el olijfolie', f)).toBe('4 el olijfolie');
    expect(line('½ tl zout', f)).toBe('1 tl zout');
    expect(line('2-3 teentjes knoflook', f)).toBe('4–6 teentjes knoflook');
    expect(line('1,5 kg aardappelen', f)).toBe('3 kg aardappelen');
  });

  it('restores the original quantities exactly when returning to four', () => {
    const ingredients = ['187 g boter', '1/3 cup sugar', '1 ½ eieren', '0,75 l bouillon'].map((t) => parseIngredient(t));
    const original = ingredients.map((i) => displayIngredient(i, 1, 'nl').line);
    // Simulate repeated adjustments: 4 → 7 → 3 → 11 → 4, always from the stored original
    for (const servings of [7, 3, 11, 4]) {
      const f = scaleFactor(4, servings);
      ingredients.forEach((i) => displayIngredient(i, f, 'nl'));
    }
    expect(ingredients.map((i) => displayIngredient(i, scaleFactor(4, 4), 'nl').line)).toEqual(original);
  });

  it('never mutates the stored ingredient', () => {
    const i = parseIngredient('300 g rijst');
    const before = structuredClone(i);
    scaleIngredient(i, 3);
    expect(i).toEqual(before);
  });

  it('switches between g and kg, ml and l', () => {
    expect(line('600 g gehakt', 2)).toBe('1,2 kg gehakt');
    expect(line('750 ml melk', 2)).toBe('1,5 l melk');
    expect(line('1 kg kip', 0.25)).toBe('250 g kip');
  });

  it('shows practical fractions for spoons and counts', () => {
    expect(line('1 el honing', 1.5)).toBe('1½ el honing');
    expect(line('3 eieren', 0.5)).toBe('1½ eieren');
    expect(line('1 tsp salt', 1 / 3, 'en')).toBe('⅓ tsp salt');
  });

  it('keeps unscalable and quantity-less ingredients unchanged', () => {
    expect(line('zout naar smaak', 3)).toBe('zout naar smaak');
    const fixed = { ...parseIngredient('1 laurierblad'), scalable: false };
    expect(displayIngredient(fixed, 4, 'nl').line).toBe('1 laurierblad');
  });

  it('uses a decimal point for English recipes', () => {
    expect(line('1.5 kg potatoes', 1.5, 'en')).toBe('2.25 kg potatoes');
  });

  it('avoids floating point errors', () => {
    expect(line('0,1 l room', 3)).toBe('300 ml room');
    expect(line('110 g suiker', 3 / 4)).toBe('82,5 g suiker');
  });
});
