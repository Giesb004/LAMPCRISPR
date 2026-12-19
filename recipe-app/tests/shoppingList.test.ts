import { describe, expect, it } from 'vitest';
import { parseRecipeText } from '../src/lib/recipeParser';
import { formatShoppingListText, shoppingLinesForRecipe } from '../src/lib/shoppingList';
import type { ShoppingGroup, ShoppingItem } from '../src/types';

const recipe = parseRecipeText(`Pasta
4 personen
Ingrediënten
400 g spaghetti
2 el olijfolie
zout naar smaak
Bereiding
Kook de pasta.`).recipe;

describe('shoppingLinesForRecipe', () => {
  it('uses the planned servings', () => {
    expect(shoppingLinesForRecipe(recipe, 8)).toEqual(['800 g spaghetti', '4 el olijfolie', 'zout naar smaak']);
    expect(shoppingLinesForRecipe(recipe, 2)).toEqual(['200 g spaghetti', '1 el olijfolie', 'zout naar smaak']);
  });

  it('does not scale recipes without known servings', () => {
    expect(shoppingLinesForRecipe({ ...recipe, servings: null }, 8)[0]).toBe('400 g spaghetti');
  });

  it('does not change the recipe', () => {
    const before = JSON.stringify(recipe);
    shoppingLinesForRecipe(recipe, 12);
    expect(JSON.stringify(recipe)).toBe(before);
  });
});

describe('formatShoppingListText', () => {
  const groups: ShoppingGroup[] = [
    { id: 'g2', recipeId: null, title: 'Extra items', subtitle: null, sourceKey: null, manual: true, order: 1, createdAt: 0 },
    { id: 'g1', recipeId: 'r', title: 'Pasta', subtitle: '8 servings', sourceKey: 'x', manual: false, order: 0, createdAt: 0 },
  ];
  const items: ShoppingItem[] = [
    { id: 'a', groupId: 'g1', text: '800 g spaghetti', checked: true, manual: false, order: 0, createdAt: 0 },
    { id: 'b', groupId: 'g1', text: 'zout', checked: false, manual: false, order: 1, createdAt: 0 },
    { id: 'c', groupId: 'g2', text: 'Koffie', checked: false, manual: true, order: 0, createdAt: 0 },
  ];

  it('groups by recipe in order', () => {
    expect(formatShoppingListText(groups, items)).toBe(
      'Shopping list\n\nPasta (8 servings)\n☑ 800 g spaghetti\n☐ zout\n\nExtra items\n☐ Koffie',
    );
  });

  it('can leave out checked items', () => {
    expect(formatShoppingListText(groups, items, false)).not.toMatch(/spaghetti/);
  });
});
