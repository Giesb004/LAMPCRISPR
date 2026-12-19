import { Clock, Heart, Users } from 'lucide-react';
import type { Recipe } from '../types';
import { formatDuration } from '../lib/duration';
import { recipeTotalTime } from '../lib/recipeModel';
import { useImageUrl } from '../hooks/useImageUrl';
import { Link } from '../lib/router';
import { cx } from './ui';

const TILES = ['bg-tile-1', 'bg-tile-2', 'bg-tile-3', 'bg-tile-4', 'bg-tile-5'];

export function tileClass(seed: string): string {
  let h = 0;
  for (let i = 0; i < seed.length; i++) h = (h * 31 + seed.charCodeAt(i)) >>> 0;
  return TILES[h % TILES.length];
}

export function initials(title: string): string {
  const words = title.trim().split(/\s+/).filter((w) => /\p{L}/u.test(w));
  if (!words.length) return '·';
  return (words[0][0] + (words[1]?.[0] ?? '')).toUpperCase();
}

export function RecipeThumb({ recipe, className }: { recipe: Pick<Recipe, 'id' | 'title' | 'imageId'>; className?: string }) {
  const url = useImageUrl(recipe.imageId);
  if (url) return <img src={url} alt="" className={cx('object-cover', className)} loading="lazy" decoding="async" />;
  return (
    <div aria-hidden className={cx('flex items-center justify-center font-serif font-semibold text-ink-2', tileClass(recipe.id), className)}>
      {initials(recipe.title)}
    </div>
  );
}

function MetaLine({ recipe }: { recipe: Recipe }) {
  const time = recipeTotalTime(recipe);
  return (
    <div className="flex flex-wrap items-center gap-x-3 gap-y-1 text-[13px] text-ink-3">
      {time && (
        <span className="inline-flex items-center gap-1">
          <Clock className="size-3.5" aria-hidden />
          <span className="sr-only">Total time </span>
          {formatDuration(time)}
        </span>
      )}
      {recipe.servings && (
        <span className="inline-flex items-center gap-1">
          <Users className="size-3.5" aria-hidden />
          {recipe.servings} <span className="sr-only">servings</span>
        </span>
      )}
      {[...recipe.categories, ...recipe.tags].slice(0, 2).map((t) => (
        <span key={t} className="rounded-md bg-surface-2 px-1.5 py-0.5 text-[12px] font-medium text-ink-2">
          {t}
        </span>
      ))}
    </div>
  );
}

function FavoriteMark({ recipe, className }: { recipe: Recipe; className?: string }) {
  if (!recipe.favorite) return null;
  return (
    <span className={cx('inline-flex', className)} title="Favourite">
      <Heart className="size-4 fill-current text-danger" aria-hidden />
      <span className="sr-only">Favourite</span>
    </span>
  );
}

export function RecipeCard({ recipe }: { recipe: Recipe }) {
  const url = useImageUrl(recipe.imageId);
  return (
    <Link
      to={`/recipe/${recipe.id}`}
      className="group card flex w-full flex-col overflow-hidden transition-shadow duration-200 hover:shadow-md focus-visible:shadow-md animate-fade-in"
    >
      {url ? (
        <div className="relative aspect-[4/3] overflow-hidden bg-surface-2">
          <img src={url} alt="" loading="lazy" decoding="async" className="size-full object-cover transition-transform duration-300 group-hover:scale-[1.02]" />
          {recipe.favorite && (
            <span className="absolute top-2.5 right-2.5 flex size-8 items-center justify-center rounded-full bg-surface/90 backdrop-blur">
              <FavoriteMark recipe={recipe} />
            </span>
          )}
        </div>
      ) : (
        <div className={cx('h-1.5', tileClass(recipe.id))} aria-hidden />
      )}
      <div className="flex flex-1 flex-col gap-2 p-4">
        <div className="flex items-start gap-2">
          <h3 className={cx('flex-1 font-serif font-semibold leading-snug text-ink', url ? 'text-[17px] line-clamp-2' : 'text-[19px] line-clamp-3')}>
            {recipe.title || 'Untitled recipe'}
          </h3>
          {!url && <FavoriteMark recipe={recipe} className="mt-1" />}
        </div>
        <div className="mt-auto">
          <MetaLine recipe={recipe} />
        </div>
      </div>
    </Link>
  );
}

export function RecipeRow({ recipe }: { recipe: Recipe }) {
  return (
    <Link to={`/recipe/${recipe.id}`} className="flex items-center gap-3 rounded-2xl px-2 py-2 transition-colors hover:bg-surface animate-fade-in">
      <RecipeThumb recipe={recipe} className="size-14 shrink-0 rounded-xl text-[17px]" />
      <div className="min-w-0 flex-1">
        <div className="flex items-center gap-1.5">
          <h3 className="truncate text-[16px] font-medium text-ink">{recipe.title || 'Untitled recipe'}</h3>
          <FavoriteMark recipe={recipe} />
        </div>
        <MetaLine recipe={recipe} />
      </div>
    </Link>
  );
}
