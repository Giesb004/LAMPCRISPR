import { describe, expect, it } from 'vitest';
import { convertTemperaturesInText, convertToMetric, fahrenheitToCelsius, findUnit, matchLeadingUnit } from '../src/lib/units';

describe('unit recognition', () => {
  it('recognises Dutch and English abbreviations', () => {
    for (const [alias, id] of [
      ['el', 'tbsp'], ['eetlepels', 'tbsp'], ['tbsp', 'tbsp'], ['tl', 'tsp'], ['theelepel', 'tsp'],
      ['gr', 'g'], ['gram', 'g'], ['kilo', 'kg'], ['liter', 'l'], ['dl', 'dl'], ['ounces', 'oz'], ['lbs', 'lb'],
      ['fl oz', 'floz'], ['cups', 'cup'], ['teentjes', 'count'], ['cloves', 'count'],
    ] as const) {
      expect(findUnit(alias)?.id, alias).toBe(id);
    }
  });

  it('requires a word boundary', () => {
    expect(matchLeadingUnit('gehakt')).toBeNull();
    expect(matchLeadingUnit('eieren')).toBeNull();
    expect(matchLeadingUnit('g bloem')?.unit).toBe('g');
    expect(matchLeadingUnit('fl. oz. milk')?.def.id).toBe('floz');
  });
});

describe('convertToMetric', () => {
  it('converts mass and volume', () => {
    expect(convertToMetric(16, null, 'oz')).toMatchObject({ quantity: 454, unit: 'g', converted: true });
    expect(convertToMetric(1, null, 'lb')).toMatchObject({ quantity: 454, unit: 'g' });
    expect(convertToMetric(2.5, null, 'lb')).toMatchObject({ quantity: 1.13, unit: 'kg' });
    expect(convertToMetric(8, null, 'fl oz')).toMatchObject({ quantity: 237, unit: 'ml' });
    expect(convertToMetric(5, null, 'cups')).toMatchObject({ quantity: 1.18, unit: 'l' });
    expect(convertToMetric(0.25, null, 'cup')).toMatchObject({ quantity: 59, unit: 'ml' });
    expect(convertToMetric(1, 2, 'cups')).toMatchObject({ quantity: 237, quantityMax: 473 });
  });

  it('keeps metric, spoons and counts as they are', () => {
    expect(convertToMetric(2, null, 'tbsp')).toMatchObject({ quantity: 2, unit: 'tbsp', converted: false });
    expect(convertToMetric(200, null, 'g')).toMatchObject({ quantity: 200, unit: 'g', converted: false });
    expect(convertToMetric(3, null, 'cloves')).toMatchObject({ converted: false });
  });

  it('flags ambiguous units and keeps the value', () => {
    const r = convertToMetric(2, null, 'quarts');
    expect(r).toMatchObject({ quantity: 2, unit: 'quarts', converted: false });
    expect(r.warning).toBeTruthy();
  });
});

describe('temperatures', () => {
  it('converts Fahrenheit to Celsius in steps of 5', () => {
    expect(fahrenheitToCelsius(350)).toBe(175);
    expect(fahrenheitToCelsius(400)).toBe(205);
    expect(fahrenheitToCelsius(425)).toBe(220);
  });

  it('rewrites temperatures in text and keeps the original', () => {
    expect(convertTemperaturesInText('Bake at 350°F for 20 minutes').text).toBe('Bake at 175 °C (350 °F) for 20 minutes');
    expect(convertTemperaturesInText('Heat to 375 degrees F.').text).toBe('Heat to 190 °C (375 °F).');
    expect(convertTemperaturesInText('400-425 F').text).toBe('205–220 °C (400–425 °F)');
    expect(convertTemperaturesInText('Verwarm de oven op 200 °C').converted).toBe(false);
    expect(convertTemperaturesInText('Use 2 F-sized pans').converted).toBe(false);
  });
});
