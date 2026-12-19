import { useLiveQuery } from 'dexie-react-hooks';
import { useCallback, useEffect, useRef, useState, type ReactNode } from 'react';
import { AlertTriangle, Camera, ChevronDown, FileText, ImagePlus, Loader2, Plus, Trash2, X } from 'lucide-react';
import { db } from '../db/db';
import { deleteDraft, findDuplicatesFor, getSetting, saveDraft, saveImage, saveRecipe, setSetting } from '../db/repo';
import { IngredientGroupsEditor } from '../components/editor/IngredientEditor';
import { StepsEditor } from '../components/editor/StepsEditor';
import { useFeedback } from '../components/feedback';
import { Button, Chip, EmptyState, IconButton, Notice, PageHeader, cx } from '../components/ui';
import { useImageUrl } from '../hooks/useImageUrl';
import { toUserMessage } from '../lib/errors';
import { ACCEPT_ATTRIBUTE, validateImageFile } from '../lib/image';
import { emptyRecipe } from '../lib/recipeParser';
import { goBack, Link, navigate, setNavigationGuard } from '../lib/router';
import { requestPersistentStorage } from '../lib/storage';
import type { Recipe, RecipeLanguage } from '../types';

type Mode = 'new' | 'edit' | 'import';

function draftKeyFor(mode: Mode, recipeId?: string): string {
  if (mode === 'edit') return `edit:${recipeId}`;
  return mode;
}

function Section({ title, children, action }: { title: string; children: ReactNode; action?: ReactNode }) {
  return (
    <section className="card p-4 md:p-5">
      <div className="mb-3 flex items-center justify-between">
        <h2 className="section-title">{title}</h2>
        {action}
      </div>
      {children}
    </section>
  );
}

function MinutesField({ label, value, onChange }: { label: string; value: number | null; onChange: (v: number | null) => void }) {
  return (
    <label className="block">
      <span className="label">{label}</span>
      <div className="relative">
        <input
          type="number"
          inputMode="numeric"
          min={0}
          max={10080}
          className="field h-11 pr-12"
          value={value ?? ''}
          onChange={(e) => {
            const n = Number(e.target.value);
            onChange(e.target.value === '' || !Number.isFinite(n) || n <= 0 ? null : Math.round(n));
          }}
        />
        <span className="pointer-events-none absolute top-1/2 right-3.5 -translate-y-1/2 text-[13px] text-ink-3">min</span>
      </div>
    </label>
  );
}

function CoverImageField({ imageId, onChange }: { imageId: string | null; onChange: (id: string | null) => void }) {
  const url = useImageUrl(imageId);
  const [busy, setBusy] = useState(false);
  const { toast } = useFeedback();
  const fileRef = useRef<HTMLInputElement>(null);
  const cameraRef = useRef<HTMLInputElement>(null);

  const handle = async (file: File | undefined) => {
    if (!file) return;
    const problem = validateImageFile(file);
    if (problem) {
      toast(problem, 'error');
      return;
    }
    setBusy(true);
    try {
      onChange(await saveImage(file));
    } catch (err) {
      toast(toUserMessage(err, 'This image could not be processed. Try another image.'), 'error');
    } finally {
      setBusy(false);
      if (fileRef.current) fileRef.current.value = '';
      if (cameraRef.current) cameraRef.current.value = '';
    }
  };

  return (
    <div>
      <input ref={fileRef} type="file" accept={ACCEPT_ATTRIBUTE} className="sr-only" tabIndex={-1} onChange={(e) => void handle(e.target.files?.[0])} />
      <input ref={cameraRef} type="file" accept="image/*" capture="environment" className="sr-only" tabIndex={-1} onChange={(e) => void handle(e.target.files?.[0])} />
      {url ? (
        <div className="relative overflow-hidden rounded-2xl bg-surface-2">
          <img src={url} alt="Cover" className="max-h-64 w-full object-cover" />
          <div className="absolute right-2 bottom-2 flex gap-2">
            <Button size="sm" className="bg-surface/90 backdrop-blur" loading={busy} icon={<ImagePlus className="size-4" />} onClick={() => fileRef.current?.click()}>
              Replace
            </Button>
            <Button size="sm" className="bg-surface/90 backdrop-blur" icon={<Trash2 className="size-4" />} onClick={() => onChange(null)}>
              Remove
            </Button>
          </div>
        </div>
      ) : (
        <div className="flex flex-wrap gap-2">
          <Button loading={busy} icon={<ImagePlus className="size-5" />} onClick={() => fileRef.current?.click()}>
            Choose photo
          </Button>
          <Button icon={<Camera className="size-5" />} disabled={busy} onClick={() => cameraRef.current?.click()}>
            Take photo
          </Button>
        </div>
      )}
    </div>
  );
}

function TagsField({ tags, onChange }: { tags: string[]; onChange: (tags: string[]) => void }) {
  const [text, setText] = useState('');
  const add = () => {
    const parts = text
      .split(',')
      .map((t) => t.trim().replace(/^#/, ''))
      .filter(Boolean);
    if (parts.length) onChange(Array.from(new Set([...tags, ...parts])));
    setText('');
  };
  return (
    <div>
      {tags.length > 0 && (
        <ul className="mb-2 flex flex-wrap gap-1.5">
          {tags.map((t) => (
            <li key={t} className="inline-flex items-center gap-1 rounded-full bg-surface-2 py-1 pr-1 pl-3 text-[14px]">
              #{t}
              <button type="button" aria-label={`Remove tag ${t}`} className="rounded-full p-1 text-ink-3 hover:text-ink" onClick={() => onChange(tags.filter((x) => x !== t))}>
                <X className="size-3.5" />
              </button>
            </li>
          ))}
        </ul>
      )}
      <div className="flex gap-2">
        <input
          className="field h-11"
          placeholder="Add tags, e.g. vegetarian, quick"
          aria-label="New tag"
          value={text}
          onChange={(e) => setText(e.target.value)}
          onKeyDown={(e) => {
            if (e.key === 'Enter' || e.key === ',') {
              e.preventDefault();
              add();
            }
          }}
          onBlur={() => text.trim() && add()}
        />
        <Button onClick={add} disabled={!text.trim()}>
          Add
        </Button>
      </div>
    </div>
  );
}

function CategoriesField({ selected, onChange }: { selected: string[]; onChange: (c: string[]) => void }) {
  const stored = useLiveQuery(() => db.categories.toArray(), []);
  const [adding, setAdding] = useState('');
  const names = Array.from(new Set([...(stored ?? []).map((c) => c.name), ...selected])).sort((a, b) => a.localeCompare(b));
  const toggle = (name: string) => onChange(selected.includes(name) ? selected.filter((c) => c !== name) : [...selected, name]);
  return (
    <div>
      {names.length > 0 && (
        <div className="mb-3 flex flex-wrap gap-2">
          {names.map((n) => (
            <Chip key={n} active={selected.includes(n)} onClick={() => toggle(n)}>
              {n}
            </Chip>
          ))}
        </div>
      )}
      <form
        className="flex gap-2"
        onSubmit={(e) => {
          e.preventDefault();
          const name = adding.trim();
          if (!name) return;
          if (!selected.includes(name)) onChange([...selected, name]);
          setAdding('');
        }}
      >
        <input className="field h-11" placeholder="New category, e.g. Pasta" aria-label="New category" value={adding} onChange={(e) => setAdding(e.target.value)} />
        <Button type="submit" icon={<Plus className="size-4" />} disabled={!adding.trim()}>
          Add
        </Button>
      </form>
    </div>
  );
}

interface LoadedState {
  recipe: Recipe;
  original: Recipe | null;
  warnings: string[];
  sourceText: string | null;
  restoredDraft: boolean;
}

export function RecipeEditorPage({ mode, recipeId }: { mode: Mode; recipeId?: string }) {
  const draftKey = draftKeyFor(mode, recipeId);
  const { toast, confirm } = useFeedback();
  const [state, setState] = useState<LoadedState | null | 'missing'>(null);
  const [dirty, setDirty] = useState(false);
  const [saving, setSaving] = useState(false);
  const [showSource, setShowSource] = useState(false);
  const dirtyRef = useRef(false);
  useEffect(() => {
    dirtyRef.current = dirty;
  }, [dirty]);

  // Load recipe and any saved draft.
  useEffect(() => {
    let cancelled = false;
    (async () => {
      const draft = await db.drafts.get(draftKey);
      if (mode === 'edit') {
        const original = (await db.recipes.get(recipeId as string)) ?? null;
        if (!original) return 'missing' as const;
        const useDraft = draft && draft.updatedAt > original.updatedAt;
        return {
          recipe: useDraft ? draft.recipe : structuredClone(original),
          original,
          warnings: [],
          sourceText: null,
          restoredDraft: Boolean(useDraft),
        };
      }
      if (mode === 'import') {
        if (!draft) return 'missing' as const;
        return { recipe: draft.recipe, original: null, warnings: draft.warnings, sourceText: draft.sourceText, restoredDraft: false };
      }
      if (draft) return { recipe: draft.recipe, original: null, warnings: [], sourceText: null, restoredDraft: true };
      return { recipe: emptyRecipe(), original: null, warnings: [], sourceText: null, restoredDraft: false };
    })()
      .then((result) => {
        if (cancelled) return;
        setState(result);
        // A restored draft or an import that hasn't been saved yet counts as unsaved work.
        if (result !== 'missing' && (result.restoredDraft || mode === 'import')) setDirty(true);
      })
      .catch((err: unknown) => {
        if (!cancelled) toast(toUserMessage(err), 'error');
      });
    return () => {
      cancelled = true;
    };
  }, [draftKey, mode, recipeId, toast]);

  // Autosave the draft shortly after each change.
  const recipe = state && state !== 'missing' ? state.recipe : null;
  useEffect(() => {
    if (!recipe || !dirty || state === null || state === 'missing') return;
    const t = window.setTimeout(() => {
      saveDraft({ key: draftKey, recipe, sourceText: state.sourceText, warnings: state.warnings }).catch(() => undefined);
    }, 500);
    return () => window.clearTimeout(t);
  }, [recipe, dirty, draftKey, state]);

  // Warn before leaving with unsaved changes.
  useEffect(() => {
    setNavigationGuard(() => {
      if (!dirtyRef.current) return true;
      const ok = window.confirm('Discard your unsaved changes?');
      if (ok) {
        dirtyRef.current = false;
        void deleteDraft(draftKey);
      }
      return ok;
    });
    const beforeUnload = (e: BeforeUnloadEvent) => {
      if (dirtyRef.current) e.preventDefault();
    };
    window.addEventListener('beforeunload', beforeUnload);
    return () => {
      setNavigationGuard(null);
      window.removeEventListener('beforeunload', beforeUnload);
    };
  }, [draftKey]);

  const update = useCallback((patch: Partial<Recipe>) => {
    setState((s) => (s && s !== 'missing' ? { ...s, recipe: { ...s.recipe, ...patch } } : s));
    setDirty(true);
  }, []);

  if (state === null) return null;
  if (state === 'missing') {
    return (
      <EmptyState
        icon={<FileText className="size-7" />}
        title={mode === 'import' ? 'Nothing to review' : 'Recipe not found'}
        action={<Button onClick={() => navigate(mode === 'import' ? '/import' : '/', { force: true })}>{mode === 'import' ? 'Import a recipe' : 'Back to recipes'}</Button>}
      >
        {mode === 'import' ? 'Start an import by pasting text or adding screenshots.' : 'It may have been deleted.'}
      </EmptyState>
    );
  }

  const r = state.recipe;
  const leaveTo = mode === 'edit' ? `/recipe/${recipeId}` : mode === 'import' ? '/import' : '/';

  const cancel = async () => {
    if (dirty) {
      const ok = await confirm({
        title: 'Discard changes?',
        message: mode === 'import' ? 'The imported recipe will not be saved.' : 'Your unsaved changes will be lost.',
        confirmLabel: 'Discard',
        danger: true,
      });
      if (!ok) return;
    }
    setDirty(false);
    dirtyRef.current = false;
    await deleteDraft(draftKey).catch(() => undefined);
    if (mode === 'import') navigate('/import', { force: true, replace: true });
    else goBack(leaveTo);
  };

  const save = async () => {
    if (!r.title.trim()) {
      toast('Give the recipe a title before saving.', 'error');
      document.getElementById('recipe-title')?.focus();
      return;
    }
    setSaving(true);
    try {
      if (mode !== 'edit') {
        const dups = await findDuplicatesFor(r);
        if (dups.length) {
          const ok = await confirm({
            title: 'Similar recipe found',
            message: (
              <div className="space-y-2">
                <p>You already have {dups.length === 1 ? 'a recipe that looks' : 'recipes that look'} like this one:</p>
                <ul className="list-disc pl-5 text-ink">
                  {dups.slice(0, 3).map((d) => (
                    <li key={d.recipe.id}>
                      <Link to={`/recipe/${d.recipe.id}`} className="underline underline-offset-2">
                        {d.recipe.title || 'Untitled'}
                      </Link>
                      <span className="text-ink-3"> ({d.reason === 'title' ? 'same title' : 'same ingredients'})</span>
                    </li>
                  ))}
                </ul>
                <p>Nothing will be overwritten. Save this as a separate recipe?</p>
              </div>
            ),
            confirmLabel: 'Save as new recipe',
          });
          if (!ok) return;
        }
      }
      const saved = await saveRecipe(r, draftKey);
      setDirty(false);
      dirtyRef.current = false;
      toast(mode === 'edit' ? 'Changes saved' : 'Recipe saved');
      // Ask the browser to protect the library from automatic eviction once.
      if (!(await getSetting('persistRequested', false))) {
        await setSetting('persistRequested', true);
        void requestPersistentStorage();
      }
      navigate(`/recipe/${saved.id}`, { replace: true, force: true });
    } catch (err) {
      toast(toUserMessage(err, 'The recipe could not be saved. Your changes are kept as a draft; try again.'), 'error');
    } finally {
      setSaving(false);
    }
  };

  const title = mode === 'edit' ? 'Edit recipe' : mode === 'import' ? 'Review import' : 'New recipe';

  return (
    <div className="pb-28 md:pb-24">
      <PageHeader
        title={title}
        leading={
          <IconButton label="Cancel" onClick={() => void cancel()}>
            <X className="size-5" />
          </IconButton>
        }
        actions={
          <span className="hidden md:block">
            <Button variant="primary" size="sm" loading={saving} onClick={() => void save()}>
              Save
            </Button>
          </span>
        }
      />

      <div className="mx-auto max-w-2xl space-y-4">
        {state.restoredDraft && (
          <Notice
            tone="info"
            action={
              <Button
                size="sm"
                variant="ghost"
                onClick={() => {
                  void deleteDraft(draftKey);
                  setState({ ...state, recipe: state.original ? structuredClone(state.original) : emptyRecipe(), restoredDraft: false });
                  setDirty(false);
                }}
              >
                Discard
              </Button>
            }
          >
            Your unsaved changes were restored.
          </Notice>
        )}

        {mode === 'import' && state.warnings.length > 0 && (
          <Notice tone="warn" icon={<AlertTriangle className="size-5" aria-hidden />}>
            <p className="font-medium">Please check before saving:</p>
            <ul className="mt-1 list-disc pl-5">
              {state.warnings.map((w) => (
                <li key={w}>{w}</li>
              ))}
            </ul>
          </Notice>
        )}

        {mode === 'import' && state.sourceText && (
          <div className="card">
            <button
              type="button"
              aria-expanded={showSource}
              className="flex w-full items-center justify-between px-4 py-3 text-left text-[15px] font-medium"
              onClick={() => setShowSource((v) => !v)}
            >
              Original text
              <ChevronDown className={cx('size-5 text-ink-3 transition-transform', showSource && 'rotate-180')} aria-hidden />
            </button>
            {showSource && (
              <pre className="max-h-80 overflow-auto border-t border-line px-4 py-3 font-sans text-[14px] leading-relaxed whitespace-pre-wrap text-ink-2">{state.sourceText}</pre>
            )}
          </div>
        )}

        <Section title="Basics">
          <div className="space-y-4">
            <label className="block">
              <span className="label">Title</span>
              <input
                id="recipe-title"
                className="field h-12 font-serif text-[18px] font-semibold"
                value={r.title}
                placeholder="Recipe title"
                required
                onChange={(e) => update({ title: e.target.value })}
              />
            </label>
            <div className="grid grid-cols-2 gap-3">
              <label className="block">
                <span className="label">Servings</span>
                <input
                  type="number"
                  inputMode="numeric"
                  min={1}
                  max={99}
                  className="field h-11"
                  placeholder="Unknown"
                  value={r.servings ?? ''}
                  onChange={(e) => {
                    const n = Number(e.target.value);
                    update({ servings: e.target.value === '' || !Number.isFinite(n) || n <= 0 ? null : Math.min(99, Math.round(n)) });
                  }}
                />
              </label>
              <label className="block">
                <span className="label">Language</span>
                <select
                  className="field h-11"
                  value={r.language ?? ''}
                  onChange={(e) => update({ language: (e.target.value || null) as RecipeLanguage | null })}
                >
                  <option value="">Unknown</option>
                  <option value="nl">Dutch</option>
                  <option value="en">English</option>
                  <option value="other">Other</option>
                </select>
              </label>
            </div>
            <div className="grid grid-cols-3 gap-3">
              <MinutesField label="Prep" value={r.prepTime} onChange={(prepTime) => update({ prepTime })} />
              <MinutesField label="Cook" value={r.cookTime} onChange={(cookTime) => update({ cookTime })} />
              <MinutesField label="Total" value={r.totalTime} onChange={(totalTime) => update({ totalTime })} />
            </div>
          </div>
        </Section>

        <Section title="Cover image">
          <CoverImageField imageId={r.imageId} onChange={(imageId) => update({ imageId })} />
        </Section>

        <Section title="Ingredients">
          <IngredientGroupsEditor groups={r.ingredientGroups} language={r.language} onChange={(ingredientGroups) => update({ ingredientGroups })} />
        </Section>

        <Section title="Preparation">
          <StepsEditor steps={r.steps} onChange={(steps) => update({ steps })} />
        </Section>

        <Section title="Notes">
          <textarea
            className="field min-h-28 leading-relaxed"
            placeholder="Personal notes, variations, serving tips…"
            aria-label="Notes"
            value={r.notes}
            onChange={(e) => update({ notes: e.target.value })}
          />
        </Section>

        <Section title="Categories">
          <CategoriesField selected={r.categories} onChange={(categories) => update({ categories })} />
        </Section>

        <Section title="Tags">
          <TagsField tags={r.tags} onChange={(tags) => update({ tags })} />
        </Section>
      </div>

      <div className="fixed inset-x-0 bottom-0 z-30 border-t border-line bg-surface/95 px-4 pt-3 pb-[max(env(safe-area-inset-bottom),0.75rem)] backdrop-blur-md md:left-60">
        <div className="mx-auto flex max-w-2xl items-center gap-2">
          <span className="flex-1 text-[13px] text-ink-3" aria-live="polite">
            {saving ? (
              <span className="inline-flex items-center gap-1.5">
                <Loader2 className="size-3.5 animate-spin" aria-hidden /> Saving…
              </span>
            ) : dirty ? (
              'Draft saved on this device'
            ) : (
              ''
            )}
          </span>
          <Button variant="ghost" onClick={() => void cancel()}>
            Cancel
          </Button>
          <Button variant="primary" loading={saving} onClick={() => void save()} className="min-w-28">
            Save recipe
          </Button>
        </div>
      </div>
    </div>
  );
}
