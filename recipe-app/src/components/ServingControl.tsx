import { Minus, Plus, RotateCcw } from 'lucide-react';
import { IconButton, cx } from './ui';

export function ServingControl({
  value,
  base,
  onChange,
  large = false,
}: {
  value: number;
  base: number;
  onChange: (value: number) => void;
  large?: boolean;
}) {
  const changed = value !== base;
  return (
    <div className="flex items-center gap-2">
      <div className={cx('inline-flex items-center rounded-full border border-line bg-surface', large ? 'p-1' : 'p-0.5')}>
        <IconButton label="Fewer servings" size={large ? 'md' : 'sm'} disabled={value <= 1} onClick={() => onChange(Math.max(1, value - 1))}>
          <Minus className="size-4" />
        </IconButton>
        <output aria-live="polite" className={cx('min-w-[5.5rem] text-center font-medium tabular-nums', large ? 'text-[17px]' : 'text-[15px]')}>
          {value} {value === 1 ? 'serving' : 'servings'}
        </output>
        <IconButton label="More servings" size={large ? 'md' : 'sm'} disabled={value >= 99} onClick={() => onChange(Math.min(99, value + 1))}>
          <Plus className="size-4" />
        </IconButton>
      </div>
      {changed && (
        <button
          type="button"
          onClick={() => onChange(base)}
          className="inline-flex h-9 items-center gap-1 rounded-full px-3 text-[13px] font-medium text-accent hover:bg-accent-soft"
        >
          <RotateCcw className="size-3.5" aria-hidden /> Reset to {base}
        </button>
      )}
    </div>
  );
}
