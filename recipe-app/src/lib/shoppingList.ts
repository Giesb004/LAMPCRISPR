import type { Recipe, ShoppingGroup, ShoppingItem } from '../types';
import { canScale, displayIngredient, scaleFactor } from './scaling';

/**
 * Builds shopping list lines for one recipe at the selected servings.
 * Ingredients are kept per recipe and never merged across recipes.
 */
export function shoppingLinesForRecipe(recipe: Recipe, servings: number | null): string[] {
  const factor = canScale(recipe) ? scaleFactor(recipe.servings, servings) : 1;
  const lines: string[] = [];
  for (const group of recipe.ingredientGroups) {
    for (const ingredient of group.ingredients) {
      const { line } = displayIngredient(ingredient, factor, recipe.language);
      const text = line.trim() || ingredient.originalText.trim();
      if (text) lines.push(text);
    }
  }
  return lines;
}

export function formatShoppingListText(groups: ShoppingGroup[], items: ShoppingItem[], includeChecked = true): string {
  const out: string[] = ['Shopping list'];
  const sorted = [...groups].sort((a, b) => a.order - b.order);
  for (const group of sorted) {
    const groupItems = items
      .filter((i) => i.groupId === group.id && (includeChecked || !i.checked))
      .sort((a, b) => a.order - b.order);
    if (!groupItems.length) continue;
    out.push('');
    out.push(group.subtitle ? `${group.title} (${group.subtitle})` : group.title);
    for (const item of groupItems) out.push(`${item.checked ? '☑' : '☐'} ${item.text}`);
  }
  return out.join('\n');
}
