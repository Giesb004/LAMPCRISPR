import { describe, expect, it } from 'vitest';
import { formatNumber, parseLeadingQuantity, parseNumber } from '../src/lib/quantity';

describe('parseNumber', () => {
  it.each([
    ['2', 2],
    ['1.5', 1.5],
    ['1,5', 1.5],
    ['½', 0.5],
    ['¾', 0.75],
    ['1½', 1.5],
    ['1 ½', 1.5],
    ['1/2', 0.5],
    ['1 1/2', 1.5],
    ['3⁄4', 0.75],
    ['0,25', 0.25],
  ])('parses %s', (input, expected) => {
    expect(parseNumber(input)?.value).toBeCloseTo(expected, 10);
  });

  it('marks a single thousands group as ambiguous', () => {
    const n = parseNumber('1.250');
    expect(n?.value).toBe(1250);
    expect(n?.ambiguousDecimal).toBe(1.25);
  });

  it('rejects division by zero and garbage', () => {
    expect(parseNumber('1/0')).toBeNull();
    expect(parseNumber('abc')).toBeNull();
  });
});

describe('parseLeadingQuantity', () => {
  it('reads ranges with dashes and words', () => {
    expect(parseLeadingQuantity('2-3 teentjes knoflook')).toMatchObject({ quantity: 2, quantityMax: 3 });
    expect(parseLeadingQuantity('2 – 3 cloves')).toMatchObject({ quantity: 2, quantityMax: 3 });
    expect(parseLeadingQuantity('2 tot 3 eetlepels')).toMatchObject({ quantity: 2, quantityMax: 3 });
    expect(parseLeadingQuantity('1 to 2 tbsp oil')).toMatchObject({ quantity: 1, quantityMax: 2 });
    expect(parseLeadingQuantity('½-1 tl chilivlokken')).toMatchObject({ quantity: 0.5, quantityMax: 1 });
  });

  it('reads number words but not vague amounts', () => {
    expect(parseLeadingQuantity('een snufje zout')).toMatchObject({ quantity: 1, fromWord: true });
    expect(parseLeadingQuantity('two eggs')).toMatchObject({ quantity: 2 });
    expect(parseLeadingQuantity('anderhalve ui')).toMatchObject({ quantity: 1.5 });
    expect(parseLeadingQuantity('a few sprigs thyme')).toBeNull();
    expect(parseLeadingQuantity('een paar blaadjes basilicum')).toBeNull();
  });

  it('skips approximation prefixes', () => {
    expect(parseLeadingQuantity('ca. 200 g')).toMatchObject({ quantity: 200 });
    expect(parseLeadingQuantity('about 3 cups')).toMatchObject({ quantity: 3 });
  });

  it('returns null without a quantity', () => {
    expect(parseLeadingQuantity('zout en peper')).toBeNull();
  });
});

describe('formatNumber', () => {
  it('shows kitchen fractions', () => {
    expect(formatNumber(0.5)).toBe('½');
    expect(formatNumber(1.5)).toBe('1½');
    expect(formatNumber(1 / 3)).toBe('⅓');
    expect(formatNumber(2.75)).toBe('2¾');
  });

  it('avoids floating point artefacts', () => {
    expect(formatNumber(0.1 + 0.2, { style: 'decimal' })).toBe('0.3');
    expect(formatNumber(3 * 1.1, { style: 'decimal' })).toBe('3.3');
  });

  it('uses the requested decimal separator', () => {
    expect(formatNumber(1.25, { style: 'decimal', decimalSeparator: ',' })).toBe('1,25');
  });
});
