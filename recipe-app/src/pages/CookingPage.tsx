import { useLiveQuery } from 'dexie-react-hooks';
import { useEffect, useMemo, useState } from 'react';
import { Check, ChevronLeft, ChevronRight, ListChecks, RotateCcw, Sun, SunDim, X } from 'lucide-react';
import { db } from '../db/db';
import { resetCookingProgress, saveCookingProgress } from '../db/repo';
import { useFeedback } from '../components/feedback';
import { IngredientList } from '../components/IngredientList';
import { ServingControl } from '../components/ServingControl';
import { Button, EmptyState, IconButton, ProgressBar, Segmented, cx } from '../components/ui';
import { useWakeLock } from '../hooks/useWakeLock';
import { goBack, navigate } from '../lib/router';
import { canScale, scaleFactor } from '../lib/scaling';
import type { CookingProgress, Recipe } from '../types';

function freshProgress(recipe: Recipe): CookingProgress {
  return {
    recipeId: recipe.id,
    checkedIngredients: [],
    checkedSteps: [],
    currentStep: 0,
    servings: recipe.servings,
    stepMode: false,
    updatedAt: Date.now(),
  };
}

export function CookingPage({ recipeId }: { recipeId: string }) {
  const recipe = useLiveQuery(() => db.recipes.get(recipeId).then((r) => r ?? null), [recipeId]);
  const stored = useLiveQuery(() => db.cookingProgress.get(recipeId).then((p) => p ?? null), [recipeId]);
  const [progress, setProgress] = useState<CookingProgress | null>(null);
  const [tab, setTab] = useState<'ingredients' | 'steps'>('ingredients');
  const { confirm, toast } = useFeedback();
  const wakeLock = useWakeLock(true);

  // Load persisted progress once, as soon as both queries have answered.
  if (progress === null && recipe && stored !== undefined) {
    const p = stored ?? freshProgress(recipe);
    setProgress(p);
    if (p.checkedIngredients.length > 0 || p.checkedSteps.length > 0) setTab('steps');
  }

  // Persist on every change so progress survives closing the app.
  useEffect(() => {
    if (!progress) return;
    saveCookingProgress(progress).catch(() => toast('Cooking progress could not be saved on this device.', 'error'));
  }, [progress, toast]);

  const stepIds = useMemo(() => recipe?.steps.map((s) => s.id) ?? [], [recipe]);

  if (recipe === undefined || (recipe && !progress)) return null;
  if (recipe === null || !progress) {
    return (
      <div className="px-4">
        <EmptyState icon={<X className="size-7" />} title="Recipe not found" action={<Button onClick={() => navigate('/')}>Back to recipes</Button>} />
      </div>
    );
  }

  const checkedIngredients = new Set(progress.checkedIngredients);
  const checkedSteps = new Set(progress.checkedSteps.filter((id) => stepIds.includes(id)));
  const scalable = canScale(recipe);
  const servings = progress.servings ?? recipe.servings ?? 1;
  const factor = scalable ? scaleFactor(recipe.servings, servings) : 1;
  const total = recipe.steps.length;
  const doneSteps = checkedSteps.size;
  const current = Math.min(progress.currentStep, Math.max(0, total - 1));

  const update = (patch: Partial<CookingProgress>) => setProgress((p) => (p ? { ...p, ...patch } : p));
  const toggleIn = (list: string[], id: string) => (list.includes(id) ? list.filter((x) => x !== id) : [...list, id]);

  const reset = async () => {
    const ok = await confirm({
      title: 'Reset cooking progress?',
      message: 'All check marks for this recipe will be cleared. The recipe itself is not changed.',
      confirmLabel: 'Reset',
    });
    if (!ok) return;
    await resetCookingProgress(recipe.id);
    setProgress(freshProgress(recipe));
    setTab('ingredients');
  };

  return (
    <div className="min-h-dvh bg-canvas">
      <header className="sticky top-0 z-20 border-b border-line bg-canvas/95 px-3 pt-[max(env(safe-area-inset-top),0.5rem)] pb-3 backdrop-blur-md">
        <div className="mx-auto flex max-w-3xl items-center gap-2">
          <IconButton label="Close cooking mode" onClick={() => goBack(`/recipe/${recipe.id}`)}>
            <X className="size-6" />
          </IconButton>
          <div className="min-w-0 flex-1">
            <p className="truncate font-serif text-[19px] font-semibold">{recipe.title}</p>
            <p className="flex items-center gap-1 text-[12px] text-ink-3">
              {wakeLock === 'active' ? <Sun className="size-3.5" aria-hidden /> : <SunDim className="size-3.5" aria-hidden />}
              {wakeLock === 'active'
                ? 'Screen stays on'
                : wakeLock === 'unsupported'
                  ? 'Your device may dim the screen'
                  : wakeLock === 'denied'
                    ? 'Screen may dim (keep-awake not allowed)'
                    : 'Screen may dim'}
            </p>
          </div>
          <IconButton label="Reset cooking progress" onClick={() => void reset()}>
            <RotateCcw className="size-5" />
          </IconButton>
        </div>
        {total > 0 && (
          <div className="mx-auto mt-3 flex max-w-3xl items-center gap-3 px-1">
            <ProgressBar value={doneSteps / total} label="Cooking progress" />
            <span className="shrink-0 text-[13px] font-medium text-ink-2 tabular-nums">
              {doneSteps}/{total} steps
            </span>
          </div>
        )}
      </header>

      <div className="mx-auto max-w-3xl px-4 pt-4 pb-[calc(6rem+env(safe-area-inset-bottom))]">
        <div className="mb-5 flex flex-wrap items-center justify-between gap-3">
          <Segmented
            label="Show"
            value={tab}
            onChange={setTab}
            options={[
              { value: 'ingredients', label: 'Ingredients' },
              { value: 'steps', label: 'Steps' },
            ]}
          />
          {tab === 'steps' && total > 0 && (
            <button
              type="button"
              className="inline-flex h-9 items-center gap-1.5 rounded-full px-3 text-[14px] font-medium text-accent hover:bg-accent-soft"
              aria-pressed={progress.stepMode}
              onClick={() => update({ stepMode: !progress.stepMode })}
            >
              <ListChecks className="size-4" aria-hidden />
              {progress.stepMode ? 'Show all steps' : 'One step at a time'}
            </button>
          )}
        </div>

        {tab === 'ingredients' && (
          <div className="animate-fade-in">
            {scalable && (
              <div className="mb-4">
                <ServingControl large value={servings} base={recipe.servings as number} onChange={(s) => update({ servings: s })} />
              </div>
            )}
            <IngredientList
              recipe={recipe}
              factor={factor}
              large
              checked={checkedIngredients}
              onToggle={(id) => update({ checkedIngredients: toggleIn(progress.checkedIngredients, id) })}
            />
            {total > 0 && (
              <Button variant="primary" size="lg" className="mt-8 w-full" onClick={() => setTab('steps')} icon={<ChevronRight className="size-5" />}>
                Go to steps
              </Button>
            )}
          </div>
        )}

        {tab === 'steps' && total === 0 && <p className="text-[17px] text-ink-3">This recipe has no steps.</p>}

        {tab === 'steps' && total > 0 && !progress.stepMode && (
          <ol className="space-y-3 animate-fade-in">
            {recipe.steps.map((step, i) => {
              const done = checkedSteps.has(step.id);
              return (
                <li key={step.id}>
                  <label className={cx('flex cursor-pointer gap-4 rounded-2xl border p-4 transition-colors', done ? 'border-transparent bg-surface-2' : 'border-line bg-surface')}>
                    <input
                      type="checkbox"
                      className="peer sr-only"
                      checked={done}
                      onChange={() => update({ checkedSteps: toggleIn(progress.checkedSteps, step.id), currentStep: i })}
                    />
                    <span
                      aria-hidden
                      className={cx(
                        'flex size-9 shrink-0 items-center justify-center rounded-full text-[15px] font-semibold transition-colors peer-focus-visible:outline-2 peer-focus-visible:outline-offset-2 peer-focus-visible:outline-accent',
                        done ? 'bg-accent text-accent-ink' : 'bg-accent-soft text-accent',
                      )}
                    >
                      {done ? <Check className="size-5" strokeWidth={3} /> : i + 1}
                    </span>
                    <span className="sr-only">Step {i + 1}: </span>
                    <span className={cx('pt-1 text-[19px] leading-relaxed whitespace-pre-line', done && 'text-ink-3')}>{step.text}</span>
                  </label>
                </li>
              );
            })}
          </ol>
        )}

        {tab === 'steps' && total > 0 && progress.stepMode && (
          <div className="animate-fade-in" key={current}>
            <p className="mb-2 text-[14px] font-medium text-ink-3">
              Step {current + 1} of {total}
            </p>
            <p className="font-serif text-[26px] leading-snug whitespace-pre-line md:text-[30px]">{recipe.steps[current].text}</p>
            <label className="mt-6 inline-flex cursor-pointer items-center gap-3 rounded-full border border-line bg-surface px-4 py-2.5 text-[16px]">
              <input
                type="checkbox"
                className="size-5 accent-[var(--c-accent)]"
                checked={checkedSteps.has(recipe.steps[current].id)}
                onChange={() => update({ checkedSteps: toggleIn(progress.checkedSteps, recipe.steps[current].id) })}
              />
              Done
            </label>
          </div>
        )}
      </div>

      {tab === 'steps' && total > 0 && progress.stepMode && (
        <div className="fixed inset-x-0 bottom-0 border-t border-line bg-surface/95 px-4 pt-3 pb-[max(env(safe-area-inset-bottom),0.75rem)] backdrop-blur-md">
          <div className="mx-auto flex max-w-3xl gap-3">
            <Button size="lg" className="flex-1" disabled={current === 0} icon={<ChevronLeft className="size-5" />} onClick={() => update({ currentStep: current - 1 })}>
              Previous
            </Button>
            {current < total - 1 ? (
              <Button
                size="lg"
                variant="primary"
                className="flex-1"
                onClick={() =>
                  update({
                    currentStep: current + 1,
                    checkedSteps: checkedSteps.has(recipe.steps[current].id) ? progress.checkedSteps : [...progress.checkedSteps, recipe.steps[current].id],
                  })
                }
              >
                Next <ChevronRight className="size-5" aria-hidden />
              </Button>
            ) : (
              <Button
                size="lg"
                variant="primary"
                className="flex-1"
                icon={<Check className="size-5" />}
                onClick={() => {
                  update({ checkedSteps: Array.from(new Set([...progress.checkedSteps, recipe.steps[current].id])) });
                  toast('Enjoy your meal!');
                }}
              >
                Finish
              </Button>
            )}
          </div>
        </div>
      )}
    </div>
  );
}
