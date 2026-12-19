import { AlertTriangle, Check } from 'lucide-react';
import type { Recipe } from '../types';
import { displayIngredient } from '../lib/scaling';
import { cx } from './ui';

export function IngredientList({
  recipe,
  factor,
  checked,
  onToggle,
  large = false,
}: {
  recipe: Recipe;
  factor: number;
  checked?: Set<string>;
  onToggle?: (id: string) => void;
  large?: boolean;
}) {
  const nonEmpty = recipe.ingredientGroups.filter((g) => g.ingredients.length > 0);
  if (!nonEmpty.length) return <p className="text-[15px] text-ink-3">No ingredients yet.</p>;
  return (
    <div className="space-y-5">
      {nonEmpty.map((group) => (
        <div key={group.id}>
          {group.name && <h3 className={cx('mb-1.5 font-semibold text-ink', large ? 'text-[18px]' : 'text-[15px]')}>{group.name}</h3>}
          <ul className="divide-y divide-line/70">
            {group.ingredients.map((ing) => {
              const d = displayIngredient(ing, factor, recipe.language);
              const isChecked = checked?.has(ing.id) ?? false;
              const content = (
                <>
                  <span className={cx('min-w-0 flex-1', isChecked && 'text-ink-3 line-through decoration-ink-3/60')}>
                    {d.amount && <span className="font-semibold tabular-nums">{d.amount} </span>}
                    <span>{d.name}</span>
                    {d.note && <span className="text-ink-3">, {d.note}</span>}
                    {!ing.scalable && factor !== 1 && ing.quantity !== null && (
                      <span className="ml-1.5 text-[12px] text-ink-3">(not scaled)</span>
                    )}
                  </span>
                  {ing.warning && (
                    <span title={ing.warning} className="shrink-0 text-warn">
                      <AlertTriangle className="size-4" aria-hidden />
                      <span className="sr-only">Needs review: {ing.warning}</span>
                    </span>
                  )}
                </>
              );
              if (!onToggle) {
                return (
                  <li key={ing.id} className={cx('flex items-start gap-3 leading-snug', large ? 'py-3 text-[19px]' : 'py-2.5 text-[16px]')}>
                    <span className="mt-[0.55em] size-1.5 shrink-0 rounded-full bg-accent" aria-hidden />
                    {content}
                  </li>
                );
              }
              return (
                <li key={ing.id}>
                  <label className={cx('flex cursor-pointer items-start gap-3 leading-snug', large ? 'py-3.5 text-[19px]' : 'py-2.5 text-[16px]')}>
                    <input type="checkbox" className="peer sr-only" checked={isChecked} onChange={() => onToggle(ing.id)} />
                    <span
                      aria-hidden
                      className={cx(
                        'mt-0.5 flex size-6 shrink-0 items-center justify-center rounded-md border-2 transition-colors peer-focus-visible:outline-2 peer-focus-visible:outline-offset-2 peer-focus-visible:outline-accent',
                        isChecked ? 'border-accent bg-accent text-accent-ink' : 'border-line',
                      )}
                    >
                      {isChecked && <Check className="size-4" strokeWidth={3} />}
                    </span>
                    {content}
                  </label>
                </li>
              );
            })}
          </ul>
        </div>
      ))}
    </div>
  );
}
