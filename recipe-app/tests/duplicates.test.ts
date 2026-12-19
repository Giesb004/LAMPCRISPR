import { describe, expect, it } from 'vitest';
import { findPossibleDuplicates } from '../src/lib/duplicates';
import { parseRecipeText } from '../src/lib/recipeParser';

const make = (text: string) => parseRecipeText(text).recipe;

describe('findPossibleDuplicates', () => {
  const existing = make('Spaghetti Carbonara\nIngredients\n400 g spaghetti\n4 eggs\n100 g pecorino\n150 g guanciale\nInstructions\nCook.');

  it('detects equal or near-equal titles', () => {
    expect(findPossibleDuplicates(make('Spaghetti carbonara!\nIngredients\n1 egg'), [existing])).toHaveLength(1);
    expect(findPossibleDuplicates(make('Spaghetti Carbonarra\nIngredients\n1 egg'), [existing])).toHaveLength(1);
  });

  it('detects the same ingredient list under another title', () => {
    const other = make('Roman pasta\nIngredients\n400 g spaghetti\n4 eggs\n100 g pecorino\n150 g guanciale\nInstructions\nCook.');
    expect(findPossibleDuplicates(other, [existing])[0]?.reason).toBe('ingredients');
  });

  it('ignores different recipes and itself', () => {
    expect(findPossibleDuplicates(make('Tomatensoep\nIngrediënten\n1 kg tomaten'), [existing])).toHaveLength(0);
    expect(findPossibleDuplicates(existing, [existing])).toHaveLength(0);
  });
});
