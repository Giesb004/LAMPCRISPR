import { useLiveQuery } from 'dexie-react-hooks';
import { useMemo, useState } from 'react';
import { ArrowDownUp, BookOpen, CloudDownload, Heart, LayoutGrid, List, Plus, Search, X } from 'lucide-react';
import { db } from '../db/db';
import { setSetting } from '../db/repo';
import { useSetting } from '../hooks/useSetting';
import { allIngredients, recipeTotalTime } from '../lib/recipeModel';
import { navigate } from '../lib/router';
import type { Recipe } from '../types';
import { RecipeCard, RecipeRow } from '../components/RecipeVisuals';
import { Button, Chip, EmptyState, IconButton, Notice, PageHeader } from '../components/ui';

type SortKey = 'added' | 'edited' | 'alpha' | 'time';
const SORTS: { value: SortKey; label: string }[] = [
  { value: 'added', label: 'Recently added' },
  { value: 'edited', label: 'Recently edited' },
  { value: 'alpha', label: 'A–Z' },
  { value: 'time', label: 'Quickest first' },
];

function fold(s: string): string {
  return s.toLowerCase().normalize('NFKD').replace(/[\u0300-\u036f]/g, '');
}

function matches(recipe: Recipe, terms: string[]): boolean {
  if (!terms.length) return true;
  const haystack = fold(
    [
      recipe.title,
      ...recipe.categories,
      ...recipe.tags,
      ...allIngredients(recipe).flatMap((i) => [i.name, i.originalText]),
    ].join(' \n '),
  );
  return terms.every((t) => haystack.includes(t));
}

function sortRecipes(list: Recipe[], sort: SortKey): Recipe[] {
  const copy = [...list];
  switch (sort) {
    case 'added':
      return copy.sort((a, b) => b.createdAt - a.createdAt);
    case 'edited':
      return copy.sort((a, b) => b.updatedAt - a.updatedAt);
    case 'alpha':
      return copy.sort((a, b) => a.title.localeCompare(b.title, undefined, { sensitivity: 'base' }));
    case 'time':
      return copy.sort((a, b) => (recipeTotalTime(a) ?? Infinity) - (recipeTotalTime(b) ?? Infinity) || a.title.localeCompare(b.title));
  }
}

const MONTH = 30 * 24 * 60 * 60 * 1000;

function BackupReminder({ recipes }: { recipes: Recipe[] }) {
  const [reminder] = useSetting<'monthly' | 'off'>('backupReminder', 'monthly');
  const [lastBackupAt] = useSetting<number | null>('lastBackupAt', null);
  const [snoozedUntil] = useSetting<number>('backupReminderSnoozedUntil', 0);
  const [now] = useState(() => Date.now());
  if (reminder === 'off' || recipes.length === 0) return null;
  const oldest = Math.min(...recipes.map((r) => r.createdAt));
  const since = lastBackupAt ?? oldest;
  if (now - since < MONTH || now < snoozedUntil) return null;
  return (
    <div className="mb-4">
      <Notice
        tone="warn"
        icon={<CloudDownload className="size-5" aria-hidden />}
        action={
          <div className="flex gap-1">
            <Button size="sm" variant="ghost" onClick={() => void setSetting('backupReminderSnoozedUntil', now + 7 * 24 * 60 * 60 * 1000)}>
              Later
            </Button>
            <Button size="sm" variant="primary" onClick={() => navigate('/settings?section=backup')}>
              Back up
            </Button>
          </div>
        }
      >
        {lastBackupAt ? "It's been over a month since your last backup." : "You haven't made a backup yet."} Your recipes live only on this device.
      </Notice>
    </div>
  );
}

export function RecipesPage() {
  const recipes = useLiveQuery(() => db.recipes.toArray(), []);
  const categories = useLiveQuery(() => db.categories.toArray(), []);
  const [view, setView] = useSetting<'grid' | 'list'>('libraryView', 'grid');
  const [sort, setSort] = useSetting<SortKey>('librarySort', 'added');
  const [query, setQuery] = useState('');
  const [favoritesOnly, setFavoritesOnly] = useState(false);
  const [category, setCategory] = useState<string | null>(null);
  const [tag, setTag] = useState<string | null>(null);

  const allCategories = useMemo(() => {
    const names = new Set<string>((categories ?? []).map((c) => c.name));
    (recipes ?? []).forEach((r) => r.categories.forEach((c) => names.add(c)));
    return [...names].sort((a, b) => a.localeCompare(b));
  }, [categories, recipes]);
  const allTags = useMemo(() => {
    const names = new Set<string>();
    (recipes ?? []).forEach((r) => r.tags.forEach((t) => names.add(t)));
    return [...names].sort((a, b) => a.localeCompare(b));
  }, [recipes]);

  const visible = useMemo(() => {
    const terms = fold(query).split(/\s+/).filter(Boolean);
    const filtered = (recipes ?? []).filter(
      (r) =>
        (!favoritesOnly || r.favorite) &&
        (!category || r.categories.includes(category)) &&
        (!tag || r.tags.includes(tag)) &&
        matches(r, terms),
    );
    return sortRecipes(filtered, sort);
  }, [recipes, query, favoritesOnly, category, tag, sort]);

  if (recipes === undefined) return null;
  const hasFilters = Boolean(query || favoritesOnly || category || tag);

  return (
    <div>
      <PageHeader
        title="Recipes"
        subtitle={recipes.length ? `${recipes.length} recipe${recipes.length === 1 ? '' : 's'}` : undefined}
        actions={
          <IconButton label="New recipe" variant="primary" onClick={() => navigate('/import')}>
            <Plus className="size-5" />
          </IconButton>
        }
      />

      <BackupReminder recipes={recipes} />

      {recipes.length === 0 ? (
        <EmptyState
          icon={<BookOpen className="size-7" />}
          title="Your recipe library is empty"
          action={
            <Button variant="primary" icon={<Plus className="size-5" />} onClick={() => navigate('/import')}>
              Add your first recipe
            </Button>
          }
        >
          Paste a recipe, import it from screenshots, or write one yourself. Everything stays on this device.
        </EmptyState>
      ) : (
        <>
          <div className="space-y-3">
            <div className="relative">
              <Search className="pointer-events-none absolute top-1/2 left-3.5 size-5 -translate-y-1/2 text-ink-3" aria-hidden />
              <input
                type="search"
                className="field h-12 pr-10 pl-11"
                placeholder="Search titles, ingredients, tags…"
                aria-label="Search recipes"
                value={query}
                onChange={(e) => setQuery(e.target.value)}
              />
              {query && (
                <button type="button" aria-label="Clear search" onClick={() => setQuery('')} className="absolute top-1/2 right-2 -translate-y-1/2 rounded-full p-2 text-ink-3 hover:text-ink">
                  <X className="size-4" />
                </button>
              )}
            </div>

            <div className="-mx-4 flex items-center gap-2 overflow-x-auto px-4 pb-1 [scrollbar-width:none]">
              <Chip active={favoritesOnly} onClick={() => setFavoritesOnly((v) => !v)}>
                <Heart className={favoritesOnly ? 'size-4 fill-current' : 'size-4'} aria-hidden /> Favourites
              </Chip>
              {allCategories.map((c) => (
                <Chip key={c} active={category === c} onClick={() => setCategory(category === c ? null : c)}>
                  {c}
                </Chip>
              ))}
              {allTags.map((t) => (
                <Chip key={`tag-${t}`} active={tag === t} onClick={() => setTag(tag === t ? null : t)}>
                  #{t}
                </Chip>
              ))}
            </div>

            <div className="flex items-center justify-between gap-2">
              <label className="relative inline-flex items-center gap-1.5 text-[14px] text-ink-2">
                <ArrowDownUp className="size-4" aria-hidden />
                <span className="sr-only">Sort by</span>
                <select
                  value={sort}
                  onChange={(e) => void setSort(e.target.value as SortKey)}
                  className="cursor-pointer appearance-none bg-transparent py-2 pr-2 font-medium text-ink focus:outline-none"
                >
                  {SORTS.map((s) => (
                    <option key={s.value} value={s.value}>
                      {s.label}
                    </option>
                  ))}
                </select>
              </label>
              <div className="flex items-center gap-1">
                <IconButton label="Grid view" size="sm" variant={view === 'grid' ? 'soft' : 'ghost'} aria-pressed={view === 'grid'} onClick={() => void setView('grid')}>
                  <LayoutGrid className="size-[18px]" />
                </IconButton>
                <IconButton label="List view" size="sm" variant={view === 'list' ? 'soft' : 'ghost'} aria-pressed={view === 'list'} onClick={() => void setView('list')}>
                  <List className="size-[18px]" />
                </IconButton>
              </div>
            </div>
          </div>

          {visible.length === 0 ? (
            <EmptyState icon={<Search className="size-7" />} title="No recipes found" action={hasFilters ? (
              <Button onClick={() => { setQuery(''); setFavoritesOnly(false); setCategory(null); setTag(null); }}>Clear filters</Button>
            ) : undefined}>
              Try another search term or remove a filter.
            </EmptyState>
          ) : view === 'grid' ? (
            <ul className="mt-4 grid grid-cols-2 gap-3 sm:grid-cols-3 lg:grid-cols-4" aria-label="Recipes">
              {visible.map((r) => (
                <li key={r.id} className="flex self-start">
                  <RecipeCard recipe={r} />
                </li>
              ))}
            </ul>
          ) : (
            <ul className="mt-2 -mx-2 divide-y divide-line/60" aria-label="Recipes">
              {visible.map((r) => (
                <li key={r.id}>
                  <RecipeRow recipe={r} />
                </li>
              ))}
            </ul>
          )}
        </>
      )}
    </div>
  );
}
