import { describe, expect, it } from 'vitest';
import { looksLikeIngredient, parseIngredient } from '../src/lib/ingredientParser';

describe('parseIngredient – Dutch', () => {
  it('parses grams with a preparation note', () => {
    const i = parseIngredient('200 g bloem, gezeefd');
    expect(i).toMatchObject({ quantity: 200, unit: 'g', name: 'bloem', note: 'gezeefd', scalable: true, warning: null });
    expect(i.originalText).toBe('200 g bloem, gezeefd');
  });

  it('parses glued units and decimal commas', () => {
    expect(parseIngredient('1,5kg aardappelen')).toMatchObject({ quantity: 1.5, unit: 'kg', name: 'aardappelen' });
    expect(parseIngredient('250ml slagroom')).toMatchObject({ quantity: 250, unit: 'ml', name: 'slagroom' });
  });

  it('parses spoons, cloves and ranges', () => {
    expect(parseIngredient('2 el olijfolie')).toMatchObject({ quantity: 2, unit: 'el', name: 'olijfolie' });
    expect(parseIngredient('½ tl komijnpoeder')).toMatchObject({ quantity: 0.5, unit: 'tl', name: 'komijnpoeder' });
    expect(parseIngredient('2-3 teentjes knoflook (fijngehakt)')).toMatchObject({
      quantity: 2,
      quantityMax: 3,
      unit: 'teentjes',
      name: 'knoflook',
      note: 'fijngehakt',
    });
  });

  it('parses counts without units', () => {
    expect(parseIngredient('2 uien')).toMatchObject({ quantity: 2, unit: null, name: 'uien' });
    expect(parseIngredient('1 rode paprika, in reepjes')).toMatchObject({ quantity: 1, name: 'rode paprika', note: 'in reepjes' });
  });

  it('keeps to-taste ingredients unscaled and without quantity', () => {
    expect(parseIngredient('zout en peper naar smaak')).toMatchObject({ quantity: null, scalable: false, name: 'zout en peper naar smaak' });
  });

  it('converts the Dutch ons and pond exactly', () => {
    expect(parseIngredient('1 ons kaas')).toMatchObject({ quantity: 100, unit: 'g', name: 'kaas' });
    expect(parseIngredient('1 pond gehakt')).toMatchObject({ quantity: 500, unit: 'g', name: 'gehakt' });
  });

  it('strips bullets', () => {
    expect(parseIngredient('• 400 g spaghetti')).toMatchObject({ quantity: 400, unit: 'g', name: 'spaghetti' });
    expect(parseIngredient('▢ 1 blik tomatenblokjes (400 g)')).toMatchObject({ quantity: 1, unit: 'blik', name: 'tomatenblokjes', note: '400 g' });
  });

  it('chooses the decimal reading for kg with an ambiguous separator', () => {
    expect(parseIngredient('1,250 kg kip')).toMatchObject({ quantity: 1.25, unit: 'kg' });
  });

  it('flags ambiguous separators for grams', () => {
    const i = parseIngredient('1.500 g bloem');
    expect(i.quantity).toBe(1500);
    expect(i.unit).toBe('g');
    expect(i.warning).toMatch(/separator/);
  });
});

describe('parseIngredient – English', () => {
  it('converts cups, ounces and pounds to metric', () => {
    expect(parseIngredient('1 cup milk')).toMatchObject({ quantity: 237, unit: 'ml', name: 'milk' });
    expect(parseIngredient('8 oz cheddar, grated')).toMatchObject({ quantity: 227, unit: 'g', name: 'cheddar', note: 'grated' });
    expect(parseIngredient('2 lbs chicken thighs')).toMatchObject({ quantity: 907, unit: 'g', name: 'chicken thighs' });
    expect(parseIngredient('3 lb beef chuck')).toMatchObject({ quantity: 1.36, unit: 'kg' });
    expect(parseIngredient('4 fl oz cream')).toMatchObject({ quantity: 118, unit: 'ml' });
  });

  it('keeps the original text after conversion', () => {
    expect(parseIngredient('1 ½ cups of flour').originalText).toBe('1 ½ cups of flour');
    expect(parseIngredient('1 ½ cups of flour')).toMatchObject({ quantity: 355, unit: 'ml', name: 'flour' });
  });

  it('keeps spoons as practical units, case-sensitive T/t', () => {
    expect(parseIngredient('2 tbsp. olive oil')).toMatchObject({ quantity: 2, unit: 'tbsp', name: 'olive oil' });
    expect(parseIngredient('1 T butter')).toMatchObject({ unit: 'T', name: 'butter' });
    expect(parseIngredient('1 t salt')).toMatchObject({ unit: 't', name: 'salt' });
  });

  it('does not convert ambiguous pints and flags them', () => {
    const i = parseIngredient('1 pint stock');
    expect(i).toMatchObject({ quantity: 1, unit: 'pint', name: 'stock' });
    expect(i.warning).toMatch(/pints differ/);
  });

  it('never converts volume to weight', () => {
    expect(parseIngredient('2 cups sugar').unit).toBe('ml');
  });

  it('reads words and pinches', () => {
    expect(parseIngredient('a pinch of salt')).toMatchObject({ quantity: 1, unit: 'pinch', name: 'salt' });
    expect(parseIngredient('one large onion, diced')).toMatchObject({ quantity: 1, name: 'large onion', note: 'diced' });
    expect(parseIngredient('salt to taste')).toMatchObject({ quantity: null, scalable: false });
  });

  it('handles multipacks', () => {
    expect(parseIngredient('2 x 400 g chopped tomatoes')).toMatchObject({ quantity: 2, unit: '× 400 g', name: 'chopped tomatoes' });
  });

  it('flags numbers it cannot place', () => {
    expect(parseIngredient('salt 2 pinches').warning).toMatch(/number/);
  });
});

describe('looksLikeIngredient', () => {
  it('distinguishes ingredients from instructions', () => {
    expect(looksLikeIngredient('200 g bloem')).toBe(true);
    expect(looksLikeIngredient('zout naar smaak')).toBe(true);
    expect(looksLikeIngredient('Verwarm de oven voor op 200 graden en bak de taart in 30 minuten gaar.')).toBe(false);
  });
});
