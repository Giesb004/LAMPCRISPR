import { useEffect, useRef, useState } from 'react';
import { ArrowDown, ArrowUp, Plus, X } from 'lucide-react';
import type { Step } from '../../types';
import { createId } from '../../lib/ids';
import { Button, IconButton } from '../ui';

function AutoTextarea({ value, onChange, autoFocus, label }: { value: string; onChange: (v: string) => void; autoFocus: boolean; label: string }) {
  const ref = useRef<HTMLTextAreaElement>(null);
  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    el.style.height = 'auto';
    el.style.height = `${el.scrollHeight + 2}px`;
  }, [value]);
  return (
    <textarea
      ref={ref}
      rows={2}
      autoFocus={autoFocus}
      aria-label={label}
      className="field min-h-[4.5rem] resize-none leading-relaxed"
      value={value}
      onChange={(e) => onChange(e.target.value)}
    />
  );
}

export function StepsEditor({ steps, onChange }: { steps: Step[]; onChange: (steps: Step[]) => void }) {
  const [focusId, setFocusId] = useState<string | null>(null);
  const move = (i: number, dir: -1 | 1) => {
    const next = [...steps];
    [next[i], next[i + dir]] = [next[i + dir], next[i]];
    onChange(next);
  };
  return (
    <div>
      <ol className="space-y-3">
        {steps.map((step, i) => (
          <li key={step.id} className="flex gap-3">
            <span className="mt-2.5 flex size-7 shrink-0 items-center justify-center rounded-full bg-accent-soft text-[13px] font-semibold text-accent" aria-hidden>
              {i + 1}
            </span>
            <div className="min-w-0 flex-1">
              <AutoTextarea
                label={`Step ${i + 1}`}
                value={step.text}
                autoFocus={focusId === step.id}
                onChange={(text) => onChange(steps.map((s) => (s.id === step.id ? { ...s, text } : s)))}
              />
              <div className="mt-1 flex justify-end gap-0.5">
                <IconButton label={`Move step ${i + 1} up`} size="sm" disabled={i === 0} onClick={() => move(i, -1)}>
                  <ArrowUp className="size-4" />
                </IconButton>
                <IconButton label={`Move step ${i + 1} down`} size="sm" disabled={i === steps.length - 1} onClick={() => move(i, 1)}>
                  <ArrowDown className="size-4" />
                </IconButton>
                <IconButton label={`Remove step ${i + 1}`} size="sm" onClick={() => onChange(steps.filter((s) => s.id !== step.id))}>
                  <X className="size-4" />
                </IconButton>
              </div>
            </div>
          </li>
        ))}
      </ol>
      <Button
        variant="ghost"
        size="sm"
        className="mt-1"
        icon={<Plus className="size-4" />}
        onClick={() => {
          const step = { id: createId(), text: '' };
          setFocusId(step.id);
          onChange([...steps, step]);
        }}
      >
        Add step
      </Button>
    </div>
  );
}
