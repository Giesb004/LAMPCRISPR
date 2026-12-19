import { describe, expect, it } from 'vitest';
import { mergeOcrTexts, similarity } from '../src/lib/ocrMerge';

describe('mergeOcrTexts', () => {
  it('removes lines repeated at the boundary between screenshots', () => {
    const a = 'Ingrediënten\n200 g bloem\n2 eieren\n500 ml melk';
    const b = '9:41\n2 eieren\n500 ml melk\nsnufje zout\nBereiding';
    const { text, removedLines } = mergeOcrTexts([a, b]);
    expect(removedLines).toBe(2);
    expect(text).toBe('Ingrediënten\n200 g bloem\n2 eieren\n500 ml melk\n\nsnufje zout\nBereiding');
  });

  it('tolerates small OCR differences in the overlap', () => {
    const a = 'Verhit de olie in een grote pan.\nVoeg de ui toe en bak glazig.';
    const b = 'Voeg de ui toe en bak glaz1g.\nBreng op smaak met zout.';
    const { text, removedLines } = mergeOcrTexts([a, b]);
    expect(removedLines).toBe(1);
    expect(text.match(/Voeg de ui/g)).toHaveLength(1);
  });

  it('keeps everything when there is no overlap', () => {
    const { text, removedLines } = mergeOcrTexts(['Eerste deel', 'Tweede deel']);
    expect(removedLines).toBe(0);
    expect(text).toBe('Eerste deel\n\nTweede deel');
  });

  it('does not treat one short common line as overlap', () => {
    const { removedLines } = mergeOcrTexts(['Saus\nzout', 'zout\nPeper']);
    expect(removedLines).toBe(0);
  });
});

describe('similarity', () => {
  it('is 1 for identical and lower for different strings', () => {
    expect(similarity('abc', 'abc')).toBe(1);
    expect(similarity('abc', 'abd')).toBeCloseTo(2 / 3);
  });
});
