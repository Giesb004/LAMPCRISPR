import { describe, expect, it } from 'vitest';
import { detectLanguage, parseRecipeText } from '../src/lib/recipeParser';

const DUTCH = `
Ovenschotel met kip en spinazie

Dit recept maakte mijn oma altijd op zondag. Het is echt een van mijn favorieten!
Advertentie
Bereidingstijd: 20 min | Oventijd: 35 min
4 personen

Ingrediënten
400 g kipfilet, in blokjes
2 el olijfolie
1 ui, gesnipperd
2-3 teentjes knoflook
300 g verse spinazie
1 blik tomatenblokjes (400 g)
zout en peper naar smaak

Voor de saus:
250 ml kookroom
100 g geraspte kaas

Bereiding
1. Verwarm de oven voor op 200 °C.
2. Verhit de olie in een pan en bak de kip in 5 minuten bruin. Voeg de ui en
knoflook toe en bak 2 minuten mee.
3. Doe de spinazie erbij en laat slinken.
4. Schep alles in een ovenschaal, giet de kookroom erover en bestrooi met kaas.
Bak 35 minuten in de oven.

Tips
Lekker met rijst.

Reacties (12)
Heerlijk recept! Gemaakt voor de hele familie.
`;

const ENGLISH = `
Jump to Recipe
The Best Banana Bread
I have been baking this banana bread for years and my kids love it. Sign up for our newsletter!
Prep Time: 15 minutes
Cook Time: 1 hour
Total Time: 1 hour 15 minutes
Servings: 8 slices

Ingredients
▢ 3 ripe bananas, mashed
▢ 1/3 cup melted butter
▢ ¾ cup sugar
▢ 1 large egg, beaten
▢ 1 teaspoon baking soda
▢ Pinch of salt
▢ 1 ½ cups all-purpose flour

Instructions
Preheat the oven to 350°F. Butter a 4x8-inch loaf pan.
In a mixing bowl, mash the ripe bananas with a fork until completely smooth. Stir the melted butter into the mashed bananas.

Mix in the baking soda and salt. Stir in the sugar, beaten egg, and vanilla extract. Mix in the flour.

Pour the batter into your prepared loaf pan. Bake for 55 to 65 minutes.
Notes
Freezes well.
Nutrition
Calories: 240kcal
`;

describe('parseRecipeText – Dutch', () => {
  const { recipe, warnings } = parseRecipeText(DUTCH);

  it('detects title, language, servings and times', () => {
    expect(recipe.title).toBe('Ovenschotel met kip en spinazie');
    expect(recipe.language).toBe('nl');
    expect(recipe.servings).toBe(4);
    expect(recipe.prepTime).toBe(20);
    expect(recipe.cookTime).toBe(35);
  });

  it('extracts ingredient groups', () => {
    expect(recipe.ingredientGroups).toHaveLength(2);
    const [main, sauce] = recipe.ingredientGroups;
    expect(main.name).toBeNull();
    expect(main.ingredients.map((i) => i.name)).toEqual([
      'kipfilet',
      'olijfolie',
      'ui',
      'knoflook',
      'verse spinazie',
      'tomatenblokjes',
      'zout en peper naar smaak',
    ]);
    expect(sauce.name).toBe('Voor de saus');
    expect(sauce.ingredients.map((i) => [i.quantity, i.unit, i.name])).toEqual([
      [250, 'ml', 'kookroom'],
      [100, 'g', 'geraspte kaas'],
    ]);
  });

  it('extracts numbered steps and joins wrapped lines', () => {
    expect(recipe.steps).toHaveLength(4);
    expect(recipe.steps[1].text).toBe(
      'Verhit de olie in een pan en bak de kip in 5 minuten bruin. Voeg de ui en knoflook toe en bak 2 minuten mee.',
    );
    expect(recipe.steps[3].text).toMatch(/Bak 35 minuten in de oven\.$/);
  });

  it('removes stories, ads and comments, keeps tips as notes', () => {
    const all = JSON.stringify(recipe);
    expect(all).not.toMatch(/mijn oma/);
    expect(all).not.toMatch(/Advertentie/);
    expect(all).not.toMatch(/Heerlijk recept/);
    expect(recipe.notes).toBe('Lekker met rijst.');
    expect(warnings).toEqual([]);
  });
});

describe('parseRecipeText – English', () => {
  const { recipe, warnings } = parseRecipeText(ENGLISH);

  it('detects metadata', () => {
    expect(recipe.title).toBe('The Best Banana Bread');
    expect(recipe.language).toBe('en');
    expect(recipe.servings).toBe(8);
    expect(recipe.prepTime).toBe(15);
    expect(recipe.cookTime).toBe(60);
    expect(recipe.totalTime).toBe(75);
  });

  it('extracts and converts ingredients', () => {
    const ings = recipe.ingredientGroups[0].ingredients;
    expect(ings).toHaveLength(7);
    expect(ings[1]).toMatchObject({ quantity: 79, unit: 'ml', name: 'melted butter', originalText: '▢ 1/3 cup melted butter' });
    expect(ings[5]).toMatchObject({ quantity: null, name: 'Pinch of salt' });
  });

  it('splits paragraphs into steps and converts Fahrenheit', () => {
    expect(recipe.steps).toHaveLength(4);
    expect(recipe.steps[0].text).toBe('Preheat the oven to 175 °C (350 °F). Butter a 4x8-inch loaf pan.');
    expect(recipe.steps[3].text).toBe('Pour the batter into your prepared loaf pan. Bake for 55 to 65 minutes.');
  });

  it('drops nutrition and noise', () => {
    expect(recipe.notes).toBe('Freezes well.');
    expect(JSON.stringify(recipe)).not.toMatch(/kcal|newsletter|Jump to/);
    expect(warnings).toEqual([]);
  });
});

describe('parseRecipeText – without headers', () => {
  it('finds the ingredient block heuristically', () => {
    const { recipe } = parseRecipeText(`Pannenkoeken
250 g bloem
500 ml melk
2 eieren
snufje zout
Meng de bloem met het zout. Voeg de eieren en de helft van de melk toe en klop glad.
Voeg de rest van de melk toe en bak dunne pannenkoeken.`);
    expect(recipe.title).toBe('Pannenkoeken');
    expect(recipe.ingredientGroups[0].ingredients.map((i) => i.name)).toEqual(['bloem', 'melk', 'eieren', 'snufje zout']);
    expect(recipe.steps).toHaveLength(2);
    expect(recipe.servings).toBeNull();
  });

  it('never invents missing data and reports it', () => {
    const { recipe, warnings } = parseRecipeText('Just some text without anything useful in it at all.');
    expect(recipe.ingredientGroups[0].ingredients).toHaveLength(0);
    expect(recipe.servings).toBeNull();
    expect(recipe.prepTime).toBeNull();
    expect(warnings.join(' ')).toMatch(/servings/);
    expect(warnings.join(' ')).toMatch(/No ingredients/);
  });

  it('flags unlabeled times', () => {
    const { recipe, warnings } = parseRecipeText(`Tomatensoep\n35 min\n4 personen\nIngrediënten\n1 kg tomaten\nBereiding\nKook alles.`);
    expect(recipe.totalTime).toBe(35);
    expect(warnings.join(' ')).toMatch(/without a label/);
  });
});

describe('detectLanguage', () => {
  it('detects Dutch and English', () => {
    expect(detectLanguage('Snijd de ui en bak deze met de boter in een pan tot hij glazig is.')).toBe('nl');
    expect(detectLanguage('Chop the onion and fry it in the butter until it is translucent.')).toBe('en');
  });
});
