import { useLiveQuery } from 'dexie-react-hooks';
import { useMemo, useState } from 'react';
import { ArrowLeftRight, CalendarDays, ChevronLeft, ChevronRight, Plus, Search, ShoppingBasket, Trash2 } from 'lucide-react';
import { db } from '../db/db';
import { addRecipesToShoppingList, addToPlan, removePlanEntry, updatePlanEntry, type ShoppingSource } from '../db/repo';
import { Dialog } from '../components/Dialog';
import { useFeedback } from '../components/feedback';
import { RecipeThumb } from '../components/RecipeVisuals';
import { Button, EmptyState, IconButton, PageHeader, cx } from '../components/ui';
import { addDays, formatDay, formatWeekRange, fromDateKey, isDateKey, isoWeek, startOfWeek, toDateKey, weekDays } from '../lib/dates';
import { toUserMessage } from '../lib/errors';
import { Link, navigate, useRoute } from '../lib/router';
import type { MealPlanEntry, Recipe } from '../types';

function RecipePicker({ open, onClose, onPick, title }: { open: boolean; onClose: () => void; onPick: (r: Recipe) => void; title: string }) {
  const recipes = useLiveQuery(() => db.recipes.orderBy('title').toArray(), []);
  const [query, setQuery] = useState('');
  const list = useMemo(() => {
    const q = query.trim().toLowerCase();
    return (recipes ?? []).filter((r) => !q || r.title.toLowerCase().includes(q) || r.tags.some((t) => t.toLowerCase().includes(q)));
  }, [recipes, query]);
  return (
    <Dialog open={open} onClose={onClose} title={title}>
      {recipes && recipes.length === 0 ? (
        <div className="py-6 text-center text-ink-2">
          <p>You have no recipes yet.</p>
          <Button className="mt-4" variant="primary" onClick={() => navigate('/import')}>
            Add a recipe
          </Button>
        </div>
      ) : (
        <>
          <div className="relative mb-3">
            <Search className="pointer-events-none absolute top-1/2 left-3.5 size-5 -translate-y-1/2 text-ink-3" aria-hidden />
            <input type="search" className="field h-11 pl-11" placeholder="Search recipes" aria-label="Search recipes" value={query} onChange={(e) => setQuery(e.target.value)} />
          </div>
          <ul className="-mx-2 max-h-[55dvh] overflow-y-auto">
            {list.map((r) => (
              <li key={r.id}>
                <button type="button" className="flex w-full items-center gap-3 rounded-xl px-2 py-2 text-left hover:bg-surface-2" onClick={() => onPick(r)}>
                  <RecipeThumb recipe={r} className="size-11 shrink-0 rounded-lg text-[14px]" />
                  <span className="min-w-0 flex-1 truncate text-[16px]">{r.title}</span>
                  {r.favorite && <span className="text-[12px] text-ink-3">♥</span>}
                </button>
              </li>
            ))}
            {list.length === 0 && <li className="py-6 text-center text-ink-3">No matching recipes</li>}
          </ul>
        </>
      )}
    </Dialog>
  );
}

function Stepper({ value, onChange }: { value: number; onChange: (v: number) => void }) {
  return (
    <div className="inline-flex items-center rounded-full border border-line">
      <button type="button" aria-label="Fewer servings" className="flex size-8 items-center justify-center rounded-full text-ink-2 hover:bg-surface-2 disabled:opacity-40" disabled={value <= 1} onClick={() => onChange(value - 1)}>
        −
      </button>
      <span className="min-w-6 text-center text-[13px] font-medium tabular-nums" aria-label={`${value} servings`}>
        {value}
      </span>
      <button type="button" aria-label="More servings" className="flex size-8 items-center justify-center rounded-full text-ink-2 hover:bg-surface-2 disabled:opacity-40" disabled={value >= 99} onClick={() => onChange(value + 1)}>
        +
      </button>
    </div>
  );
}

function PlanEntryRow({ entry, recipe, onReplace }: { entry: MealPlanEntry; recipe: Recipe | undefined; onReplace: () => void }) {
  const { toast } = useFeedback();
  const fail = (err: unknown) => toast(toUserMessage(err), 'error');
  if (!recipe) return null;
  return (
    <li className="flex gap-3 py-2.5">
      <Link to={`/recipe/${recipe.id}`} tabIndex={-1} aria-hidden className="shrink-0">
        <RecipeThumb recipe={recipe} className="size-14 rounded-xl text-[16px]" />
      </Link>
      <div className="min-w-0 flex-1">
        <Link to={`/recipe/${recipe.id}`} className="line-clamp-2 text-[15px] leading-snug font-medium hover:underline">
          {recipe.title}
        </Link>
        {!recipe.servings && <p className="text-[12px] text-ink-3">Servings unknown: amounts not scaled</p>}
        <div className="mt-1.5 flex items-center gap-1">
          <Stepper value={entry.servings} onChange={(servings) => void updatePlanEntry(entry.id, { servings }).catch(fail)} />
          <span className="ml-1 text-[13px] text-ink-3">servings</span>
          <div className="flex-1" />
          <IconButton label={`Replace ${recipe.title}`} size="sm" onClick={onReplace}>
            <ArrowLeftRight className="size-4" />
          </IconButton>
          <IconButton label={`Remove ${recipe.title}`} size="sm" onClick={() => void removePlanEntry(entry.id).catch(fail)}>
            <Trash2 className="size-4" />
          </IconButton>
        </div>
      </div>
    </li>
  );
}

export function PlannerPage() {
  const route = useRoute();
  const weekParam = route.query.get('week');
  const weekStart = startOfWeek(isDateKey(weekParam) ? fromDateKey(weekParam) : new Date());
  const days = weekDays(weekStart);
  const startKey = toDateKey(days[0]);
  const endKey = toDateKey(days[6]);
  const todayKey = toDateKey(new Date());

  const entries = useLiveQuery(() => db.mealPlan.where('date').between(startKey, endKey, true, true).toArray(), [startKey, endKey]);
  const recipeIds = useMemo(() => Array.from(new Set((entries ?? []).map((e) => e.recipeId))), [entries]);
  const recipes = useLiveQuery(() => db.recipes.bulkGet(recipeIds), [recipeIds]);
  const recipeMap = useMemo(() => new Map((recipes ?? []).filter((r): r is Recipe => Boolean(r)).map((r) => [r.id, r])), [recipes]);

  const [picker, setPicker] = useState<{ date: string; replace?: MealPlanEntry } | null>(null);
  const [selected, setSelected] = useState<Set<string>>(new Set());
  const { toast } = useFeedback();

  const goWeek = (offset: number) => navigate(`/planner?week=${toDateKey(addDays(weekStart, offset * 7))}`, { replace: true });

  const pick = (recipe: Recipe) => {
    if (!picker) return;
    const task = picker.replace
      ? updatePlanEntry(picker.replace.id, { recipeId: recipe.id })
      : addToPlan(picker.date, recipe.id, recipe.servings ?? 2);
    task.then(() => setPicker(null)).catch((err: unknown) => toast(toUserMessage(err), 'error'));
  };

  const generate = () => {
    const dates = selected.size ? selected : new Set(days.map(toDateKey));
    const sources: ShoppingSource[] = (entries ?? [])
      .filter((e) => dates.has(e.date) && recipeMap.has(e.recipeId))
      .sort((a, b) => a.date.localeCompare(b.date) || a.order - b.order)
      .map((e) => {
        const recipe = recipeMap.get(e.recipeId) as Recipe;
        return {
          recipe,
          servings: e.servings,
          subtitle: `${formatDay(fromDateKey(e.date))} · ${e.servings} servings`,
          sourceKey: `plan:${e.id}`,
        };
      });
    if (!sources.length) {
      toast(selected.size ? 'No dinners planned on the selected days.' : 'No dinners planned this week.', 'info');
      return;
    }
    addRecipesToShoppingList(sources)
      .then(({ added, updated }) => {
        setSelected(new Set());
        toast(
          `${added + updated} recipe${added + updated === 1 ? '' : 's'} on your shopping list${updated ? ` (${updated} updated)` : ''}`,
          'success',
          { label: 'View', onClick: () => navigate('/shopping') },
        );
      })
      .catch((err: unknown) => toast(toUserMessage(err), 'error'));
  };

  const plannedCount = (entries ?? []).length;
  const isCurrentWeek = toDateKey(startOfWeek(new Date())) === startKey;

  return (
    <div>
      <PageHeader title="Week planner" subtitle={`Week ${isoWeek(weekStart)} · ${formatWeekRange(weekStart)}`} />

      <div className="mb-4 flex items-center gap-2">
        <IconButton label="Previous week" variant="secondary" onClick={() => goWeek(-1)}>
          <ChevronLeft className="size-5" />
        </IconButton>
        <IconButton label="Next week" variant="secondary" onClick={() => goWeek(1)}>
          <ChevronRight className="size-5" />
        </IconButton>
        {!isCurrentWeek && (
          <Button size="sm" variant="ghost" onClick={() => navigate('/planner', { replace: true })}>
            This week
          </Button>
        )}
        <div className="flex-1" />
        <Button variant="soft" size="sm" icon={<ShoppingBasket className="size-4" />} disabled={!plannedCount} onClick={generate}>
          {selected.size ? `Shop ${selected.size} day${selected.size === 1 ? '' : 's'}` : 'Shop whole week'}
        </Button>
      </div>

      {entries === undefined ? null : (
        <ul className="space-y-3">
          {days.map((day) => {
            const key = toDateKey(day);
            const dayEntries = entries.filter((e) => e.date === key).sort((a, b) => a.order - b.order || a.createdAt - b.createdAt);
            const isToday = key === todayKey;
            return (
              <li key={key} className={cx('card px-4 py-3', isToday && 'border-accent/60')}>
                <div className="flex items-center gap-3">
                  <label className="flex flex-1 cursor-pointer items-center gap-3">
                    <input
                      type="checkbox"
                      className="size-5 accent-[var(--c-accent)]"
                      aria-label={`Select ${formatDay(day, { weekday: 'long' })} for the shopping list`}
                      checked={selected.has(key)}
                      disabled={dayEntries.length === 0}
                      onChange={() =>
                        setSelected((s) => {
                          const n = new Set(s);
                          if (n.has(key)) n.delete(key);
                          else n.add(key);
                          return n;
                        })
                      }
                    />
                    <span>
                      <span className="block text-[16px] font-semibold">
                        {formatDay(day, { weekday: 'long' })}
                        {isToday && <span className="ml-2 rounded-full bg-accent-soft px-2 py-0.5 text-[11px] font-semibold text-accent uppercase">Today</span>}
                      </span>
                      <span className="block text-[13px] text-ink-3">{formatDay(day, { day: 'numeric', month: 'long' })}</span>
                    </span>
                  </label>
                  <Button size="sm" variant="ghost" icon={<Plus className="size-4" />} onClick={() => setPicker({ date: key })}>
                    Add
                  </Button>
                </div>
                {dayEntries.length > 0 && (
                  <ul className="mt-2 divide-y divide-line/70 border-t border-line/70">
                    {dayEntries.map((e) => (
                      <PlanEntryRow key={e.id} entry={e} recipe={recipeMap.get(e.recipeId)} onReplace={() => setPicker({ date: key, replace: e })} />
                    ))}
                  </ul>
                )}
              </li>
            );
          })}
        </ul>
      )}

      {entries !== undefined && plannedCount === 0 && (
        <div className="mt-2">
          <EmptyState icon={<CalendarDays className="size-7" />} title="Nothing planned yet">
            Tap “Add” on a day to plan a dinner. You can then turn the whole week into a shopping list.
          </EmptyState>
        </div>
      )}

      <RecipePicker
        open={picker !== null}
        onClose={() => setPicker(null)}
        onPick={pick}
        title={picker?.replace ? 'Replace dinner' : picker ? `Dinner on ${formatDay(fromDateKey(picker.date), { weekday: 'long' })}` : 'Choose recipe'}
      />
    </div>
  );
}
