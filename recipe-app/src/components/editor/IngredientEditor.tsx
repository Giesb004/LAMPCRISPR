import { useState } from 'react';
import { AlertTriangle, ArrowDown, ArrowUp, ChevronDown, FolderPlus, Plus, Trash2, X } from 'lucide-react';
import type { Ingredient, IngredientGroup, RecipeLanguage } from '../../types';
import { createId } from '../../lib/ids';
import { parseIngredient } from '../../lib/ingredientParser';
import { formatNumber, parseLeadingQuantity } from '../../lib/quantity';
import { displayIngredient } from '../../lib/scaling';
import { Button, IconButton, cx } from '../ui';

export function ingredientEditText(ing: Ingredient, language: RecipeLanguage | null): string {
  if (ing.quantity === null && !ing.unit && !ing.note) return ing.name || ing.originalText;
  return displayIngredient(ing, 1, language).line;
}

function numberText(value: number | null, language: RecipeLanguage | null): string {
  if (value === null) return '';
  return formatNumber(value, { style: 'decimal', decimalSeparator: language === 'nl' ? ',' : '.', maxDecimals: 3 });
}

function parseQuantityInput(text: string): number | null | 'invalid' {
  const t = text.trim();
  if (!t) return null;
  const q = parseLeadingQuantity(t);
  if (!q || q.length !== t.length || q.quantityMax !== null) return 'invalid';
  return q.quantity;
}

function QuantityField({
  label,
  value,
  language,
  onChange,
}: {
  label: string;
  value: number | null;
  language: RecipeLanguage | null;
  onChange: (v: number | null) => void;
}) {
  const formatted = numberText(value, language);
  const [text, setText] = useState(formatted);
  const [shown, setShown] = useState(formatted);
  const [invalid, setInvalid] = useState(false);
  // Follow external changes (e.g. after re-parsing the line) without an effect.
  if (formatted !== shown) {
    setShown(formatted);
    setText(formatted);
  }
  return (
    <label className="block">
      <span className="label">{label}</span>
      <input
        className={cx('field h-10', invalid && 'border-danger')}
        inputMode="decimal"
        value={text}
        aria-invalid={invalid}
        onChange={(e) => setText(e.target.value)}
        onBlur={() => {
          const parsed = parseQuantityInput(text);
          if (parsed === 'invalid') {
            setInvalid(true);
            return;
          }
          setInvalid(false);
          onChange(parsed);
        }}
      />
      {invalid && <span className="mt-1 block text-[12px] text-danger">Use a number such as 2, 1.5 or ½</span>}
    </label>
  );
}

function IngredientRow({
  ingredient,
  language,
  expanded,
  onToggleExpanded,
  onChange,
  onRemove,
  onMove,
  canMoveUp,
  canMoveDown,
  autoFocus,
}: {
  ingredient: Ingredient;
  language: RecipeLanguage | null;
  expanded: boolean;
  onToggleExpanded: () => void;
  onChange: (next: Ingredient) => void;
  onRemove: () => void;
  onMove: (dir: -1 | 1) => void;
  canMoveUp: boolean;
  canMoveDown: boolean;
  autoFocus: boolean;
}) {
  const lineText = ingredientEditText(ingredient, language);
  const [text, setText] = useState(lineText);
  const [shown, setShown] = useState(lineText);
  if (lineText !== shown) {
    setShown(lineText);
    setText(lineText);
  }

  const commit = () => {
    const current = ingredientEditText(ingredient, language);
    if (text.trim() === current.trim()) return;
    if (!text.trim()) {
      onChange({ ...ingredient, name: '', originalText: '', quantity: null, quantityMax: null, unit: null, note: null, warning: null });
      return;
    }
    const parsed = parseIngredient(text);
    onChange({ ...parsed, id: ingredient.id, scalable: ingredient.scalable && parsed.scalable });
  };

  const showOriginal =
    ingredient.originalText.trim() && ingredient.originalText.trim() !== ingredientEditText(ingredient, language).trim();

  return (
    <li className="rounded-xl border border-transparent transition-colors data-[expanded=true]:border-line data-[expanded=true]:bg-surface-2/50" data-expanded={expanded}>
      <div className="flex items-center gap-1">
        <input
          className="field h-11 flex-1"
          value={text}
          autoFocus={autoFocus}
          placeholder="e.g. 200 g flour, sifted"
          aria-label="Ingredient"
          onChange={(e) => setText(e.target.value)}
          onBlur={commit}
          onKeyDown={(e) => {
            if (e.key === 'Enter') {
              e.preventDefault();
              (e.target as HTMLInputElement).blur();
            }
          }}
        />
        {ingredient.warning && !expanded && (
          <span className="text-warn" title={ingredient.warning}>
            <AlertTriangle className="size-4" aria-hidden />
            <span className="sr-only">Needs review</span>
          </span>
        )}
        <IconButton label={expanded ? 'Hide details' : 'Edit details'} size="sm" onClick={onToggleExpanded} aria-expanded={expanded}>
          <ChevronDown className={cx('size-4 transition-transform', expanded && 'rotate-180')} />
        </IconButton>
        <IconButton label="Remove ingredient" size="sm" onClick={onRemove}>
          <X className="size-4" />
        </IconButton>
      </div>
      {expanded && (
        <div className="space-y-3 px-2 pt-3 pb-3 animate-fade-in">
          {ingredient.warning && (
            <div className="flex items-start gap-2 rounded-lg bg-warn-soft px-3 py-2 text-[13px] text-warn">
              <AlertTriangle className="mt-0.5 size-4 shrink-0" aria-hidden />
              <span className="flex-1">{ingredient.warning}</span>
              <button type="button" className="font-semibold underline-offset-2 hover:underline" onClick={() => onChange({ ...ingredient, warning: null })}>
                Mark as checked
              </button>
            </div>
          )}
          {showOriginal && (
            <p className="text-[13px] text-ink-3">
              Original: <span className="text-ink-2">{ingredient.originalText}</span>
            </p>
          )}
          <div className="grid grid-cols-3 gap-2">
            <QuantityField label="Amount" value={ingredient.quantity} language={language} onChange={(quantity) => onChange({ ...ingredient, quantity, quantityMax: quantity === null ? null : ingredient.quantityMax })} />
            <QuantityField label="Up to" value={ingredient.quantityMax} language={language} onChange={(quantityMax) => onChange({ ...ingredient, quantityMax: quantityMax !== null && ingredient.quantity !== null && quantityMax > ingredient.quantity ? quantityMax : null })} />
            <label className="block">
              <span className="label">Unit</span>
              <input className="field h-10" value={ingredient.unit ?? ''} onChange={(e) => onChange({ ...ingredient, unit: e.target.value.trim() ? e.target.value : null })} />
            </label>
          </div>
          <div className="grid grid-cols-2 gap-2">
            <label className="block">
              <span className="label">Name</span>
              <input className="field h-10" value={ingredient.name} onChange={(e) => onChange({ ...ingredient, name: e.target.value })} />
            </label>
            <label className="block">
              <span className="label">Note</span>
              <input className="field h-10" value={ingredient.note ?? ''} placeholder="finely chopped" onChange={(e) => onChange({ ...ingredient, note: e.target.value.trim() ? e.target.value : null })} />
            </label>
          </div>
          <div className="flex flex-wrap items-center justify-between gap-2">
            <label className="inline-flex cursor-pointer items-center gap-2 text-[14px]">
              <input type="checkbox" className="size-4 accent-[var(--c-accent)]" checked={ingredient.scalable} onChange={(e) => onChange({ ...ingredient, scalable: e.target.checked })} />
              Scale with servings
            </label>
            <div className="flex gap-1">
              <IconButton label="Move up" size="sm" variant="secondary" disabled={!canMoveUp} onClick={() => onMove(-1)}>
                <ArrowUp className="size-4" />
              </IconButton>
              <IconButton label="Move down" size="sm" variant="secondary" disabled={!canMoveDown} onClick={() => onMove(1)}>
                <ArrowDown className="size-4" />
              </IconButton>
            </div>
          </div>
        </div>
      )}
    </li>
  );
}

function emptyIngredient(): Ingredient {
  return { id: createId(), name: '', originalText: '', quantity: null, quantityMax: null, unit: null, note: null, scalable: true, warning: null };
}

export function IngredientGroupsEditor({
  groups,
  language,
  onChange,
}: {
  groups: IngredientGroup[];
  language: RecipeLanguage | null;
  onChange: (groups: IngredientGroup[]) => void;
}) {
  const [expanded, setExpanded] = useState<Set<string>>(new Set());
  const [focusId, setFocusId] = useState<string | null>(null);
  const showGroupNames = groups.length > 1 || groups.some((g) => g.name);

  const updateGroup = (gi: number, next: IngredientGroup) => onChange(groups.map((g, i) => (i === gi ? next : g)));

  // Flattened positions allow moving an ingredient across group boundaries.
  const move = (gi: number, ii: number, dir: -1 | 1) => {
    const next = groups.map((g) => ({ ...g, ingredients: [...g.ingredients] }));
    const [item] = next[gi].ingredients.splice(ii, 1);
    let targetGroup = gi;
    let targetIndex = ii + dir;
    if (targetIndex < 0) {
      targetGroup = gi - 1;
      targetIndex = next[targetGroup].ingredients.length;
    } else if (targetIndex > next[gi].ingredients.length) {
      targetGroup = gi + 1;
      targetIndex = 0;
    }
    next[targetGroup].ingredients.splice(targetIndex, 0, item);
    onChange(next);
  };

  return (
    <div className="space-y-5">
      {groups.map((group, gi) => (
        <div key={group.id} className={cx(showGroupNames && 'rounded-2xl border border-line p-3')}>
          {showGroupNames && (
            <div className="mb-2 flex items-center gap-1">
              <input
                className="field h-10 flex-1 font-semibold"
                placeholder={gi === 0 ? 'Heading (optional)' : 'Group name, e.g. Sauce'}
                aria-label="Group name"
                value={group.name ?? ''}
                onChange={(e) => updateGroup(gi, { ...group, name: e.target.value || null })}
              />
              <IconButton label="Move group up" size="sm" disabled={gi === 0} onClick={() => {
                const next = [...groups];
                [next[gi - 1], next[gi]] = [next[gi], next[gi - 1]];
                onChange(next);
              }}>
                <ArrowUp className="size-4" />
              </IconButton>
              <IconButton label="Move group down" size="sm" disabled={gi === groups.length - 1} onClick={() => {
                const next = [...groups];
                [next[gi + 1], next[gi]] = [next[gi], next[gi + 1]];
                onChange(next);
              }}>
                <ArrowDown className="size-4" />
              </IconButton>
              <IconButton
                label="Remove group"
                size="sm"
                disabled={groups.length === 1}
                onClick={() => {
                  // Keep the ingredients: move them into the neighbouring group.
                  const next = groups.filter((_, i) => i !== gi);
                  const target = gi === 0 ? 0 : gi - 1;
                  next[target] = { ...next[target], ingredients: [...next[target].ingredients, ...group.ingredients] };
                  onChange(next);
                }}
              >
                <Trash2 className="size-4" />
              </IconButton>
            </div>
          )}
          <ul className="space-y-1.5">
            {group.ingredients.map((ing, ii) => (
              <IngredientRow
                key={ing.id}
                ingredient={ing}
                language={language}
                autoFocus={focusId === ing.id}
                expanded={expanded.has(ing.id)}
                onToggleExpanded={() =>
                  setExpanded((s) => {
                    const n = new Set(s);
                    if (n.has(ing.id)) n.delete(ing.id);
                    else n.add(ing.id);
                    return n;
                  })
                }
                onChange={(nextIng) => updateGroup(gi, { ...group, ingredients: group.ingredients.map((x) => (x.id === ing.id ? nextIng : x)) })}
                onRemove={() => updateGroup(gi, { ...group, ingredients: group.ingredients.filter((x) => x.id !== ing.id) })}
                onMove={(dir) => move(gi, ii, dir)}
                canMoveUp={gi > 0 || ii > 0}
                canMoveDown={gi < groups.length - 1 || ii < group.ingredients.length - 1}
              />
            ))}
          </ul>
          <Button
            variant="ghost"
            size="sm"
            className="mt-2"
            icon={<Plus className="size-4" />}
            onClick={() => {
              const ing = emptyIngredient();
              setFocusId(ing.id);
              updateGroup(gi, { ...group, ingredients: [...group.ingredients, ing] });
            }}
          >
            Add ingredient
          </Button>
        </div>
      ))}
      <Button
        variant="ghost"
        size="sm"
        icon={<FolderPlus className="size-4" />}
        onClick={() => {
          const ing = emptyIngredient();
          setFocusId(ing.id);
          onChange([...groups, { id: createId(), name: '', ingredients: [ing] }]);
        }}
      >
        Add ingredient group
      </Button>
    </div>
  );
}
