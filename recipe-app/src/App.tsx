import { lazy, Suspense, useEffect, useState, type ReactNode } from 'react';
import { BookOpen, CalendarDays, Plus, Settings as SettingsIcon, ShoppingBasket, RefreshCw, DatabaseZap } from 'lucide-react';
import { useRegisterSW } from 'virtual:pwa-register/react';
import { db } from './db/db';
import { cleanupOrphanImages } from './db/repo';
import { FeedbackProvider, useFeedback } from './components/feedback';
import { Button, cx } from './components/ui';
import { Link, useRoute } from './lib/router';
import { toUserMessage } from './lib/errors';
import { useTheme } from './hooks/useTheme';
import { RecipesPage } from './pages/RecipesPage';
import { RecipeDetailPage } from './pages/RecipeDetailPage';
import { RecipeEditorPage } from './pages/RecipeEditorPage';
import { CookingPage } from './pages/CookingPage';
import { PlannerPage } from './pages/PlannerPage';
import { ShoppingPage } from './pages/ShoppingPage';
import { SettingsPage } from './pages/SettingsPage';

// The import page pulls in OCR code; load it only when needed.
const ImportPage = lazy(() => import('./pages/ImportPage'));

const NAV = [
  { key: 'recipes', to: '/', label: 'Recipes', icon: BookOpen },
  { key: 'planner', to: '/planner', label: 'Planner', icon: CalendarDays },
  { key: 'import', to: '/import', label: 'Import', icon: Plus },
  { key: 'shopping', to: '/shopping', label: 'Shopping', icon: ShoppingBasket },
  { key: 'settings', to: '/settings', label: 'Settings', icon: SettingsIcon },
] as const;

function activeSection(segments: string[]): string {
  const first = segments[0] ?? '';
  if (first === '' || first === 'recipe' || first === 'new') return 'recipes';
  return first;
}

function Navigation({ active, hideOnPhone }: { active: string; hideOnPhone: boolean }) {
  return (
    <>
      {/* Phone: bottom bar */}
      <nav
        aria-label="Main"
        className={cx(
          'fixed inset-x-0 bottom-0 z-30 border-t border-line bg-surface/95 pb-[env(safe-area-inset-bottom)] backdrop-blur-md md:hidden',
          hideOnPhone && 'hidden',
        )}
      >
        <ul className="mx-auto grid max-w-lg grid-cols-5">
          {NAV.map(({ key, to, label, icon: Icon }) => {
            const isActive = active === key;
            const isImport = key === 'import';
            return (
              <li key={key}>
                <Link
                  to={to}
                  aria-current={isActive ? 'page' : undefined}
                  className={cx(
                    'flex h-16 flex-col items-center justify-center gap-1 text-[11px] font-medium transition-colors',
                    isActive ? 'text-accent' : 'text-ink-3 hover:text-ink',
                  )}
                >
                  {isImport ? (
                    <span className={cx('flex size-8 items-center justify-center rounded-full', isActive ? 'bg-accent text-accent-ink' : 'bg-accent-soft text-accent')}>
                      <Icon className="size-5" strokeWidth={2.25} aria-hidden />
                    </span>
                  ) : (
                    <Icon className="size-6" strokeWidth={isActive ? 2.25 : 1.75} aria-hidden />
                  )}
                  <span className={isImport ? 'sr-only' : undefined}>{label}</span>
                </Link>
              </li>
            );
          })}
        </ul>
      </nav>

      {/* Tablet / desktop: sidebar */}
      <nav aria-label="Main" className="fixed inset-y-0 left-0 z-30 hidden w-60 flex-col border-r border-line bg-surface px-3 py-6 md:flex">
        <div className="mb-8 flex items-center gap-2.5 px-3">
          <img src={`${import.meta.env.BASE_URL}favicon.svg`} alt="" className="size-8 rounded-lg" />
          <span className="font-serif text-[19px] font-semibold">Recipe Library</span>
        </div>
        <ul className="space-y-1">
          {NAV.map(({ key, to, label, icon: Icon }) => {
            const isActive = active === key;
            return (
              <li key={key}>
                <Link
                  to={to}
                  aria-current={isActive ? 'page' : undefined}
                  className={cx(
                    'flex h-11 items-center gap-3 rounded-xl px-3 text-[15px] font-medium transition-colors',
                    isActive ? 'bg-accent-soft text-accent' : 'text-ink-2 hover:bg-surface-2 hover:text-ink',
                  )}
                >
                  <Icon className="size-5" aria-hidden />
                  {key === 'import' ? 'Add recipe' : label}
                </Link>
              </li>
            );
          })}
        </ul>
      </nav>
    </>
  );
}

function UpdatePrompt() {
  const { toast } = useFeedback();
  const {
    needRefresh: [needRefresh, setNeedRefresh],
    offlineReady: [offlineReady, setOfflineReady],
    updateServiceWorker,
  } = useRegisterSW({
    onRegisteredSW(_url, registration) {
      // Check for updates hourly while the app stays open.
      if (registration) window.setInterval(() => void registration.update().catch(() => undefined), 60 * 60 * 1000);
    },
  });

  useEffect(() => {
    if (offlineReady) {
      toast('The app is ready to work offline.', 'info');
      setOfflineReady(false);
    }
  }, [offlineReady, setOfflineReady, toast]);

  if (!needRefresh) return null;
  return (
    <div className="fixed inset-x-0 top-0 z-50 flex justify-center px-4 pt-[max(env(safe-area-inset-top),0.75rem)] md:left-60">
      <div role="status" className="flex max-w-md animate-slide-up items-center gap-3 rounded-2xl border border-line bg-surface px-4 py-3 shadow-lg">
        <RefreshCw className="size-5 shrink-0 text-accent" aria-hidden />
        <p className="flex-1 text-[14px]">A new version is available. Your recipes are kept.</p>
        <Button size="sm" variant="ghost" onClick={() => setNeedRefresh(false)}>
          Later
        </Button>
        <Button size="sm" variant="primary" onClick={() => void updateServiceWorker(true)}>
          Update
        </Button>
      </div>
    </div>
  );
}

function Routes() {
  const route = useRoute();
  const [a, b, c] = route.segments;
  let page: ReactNode;
  let chrome = true;
  const editing = (a === 'recipe' && c === 'edit') || a === 'new' || (a === 'import' && b === 'review');

  if (!a) page = <RecipesPage />;
  else if (a === 'recipe' && b && c === 'edit') page = <RecipeEditorPage key={`edit-${b}`} mode="edit" recipeId={b} />;
  else if (a === 'recipe' && b && c === 'cook') {
    page = <CookingPage key={b} recipeId={b} />;
    chrome = false;
  } else if (a === 'recipe' && b) page = <RecipeDetailPage key={b} recipeId={b} />;
  else if (a === 'new') page = <RecipeEditorPage key="new" mode="new" />;
  else if (a === 'import' && b === 'review') page = <RecipeEditorPage key="import" mode="import" />;
  else if (a === 'import') page = <ImportPage />;
  else if (a === 'planner') page = <PlannerPage />;
  else if (a === 'shopping') page = <ShoppingPage />;
  else if (a === 'settings') page = <SettingsPage />;
  else page = <NotFound />;

  if (!chrome) return <main id="main">{page}</main>;
  return (
    <>
      <Navigation active={activeSection(route.segments)} hideOnPhone={editing} />
      <main id="main" className="pb-nav md:pl-60">
        <div className="mx-auto w-full max-w-5xl px-4 md:px-8">
          <Suspense fallback={<div className="py-20 text-center text-ink-3">Loading…</div>}>{page}</Suspense>
        </div>
      </main>
    </>
  );
}

function NotFound() {
  return (
    <div className="py-24 text-center">
      <h1 className="font-serif text-2xl font-semibold">Page not found</h1>
      <p className="mt-2 text-ink-2">This page does not exist.</p>
      <Link to="/" className="mt-6 inline-block font-medium text-accent underline-offset-2 hover:underline">
        Go to your recipes
      </Link>
    </div>
  );
}

export default function App() {
  useTheme();
  const [dbError, setDbError] = useState<string | null>(null);
  const [ready, setReady] = useState(false);

  useEffect(() => {
    db.open()
      .then(() => {
        setReady(true);
        // Housekeeping when the browser is idle.
        const idle = window.requestIdleCallback ?? ((cb: () => void) => window.setTimeout(cb, 2000));
        idle(() => void cleanupOrphanImages().catch(() => undefined));
      })
      .catch((err: unknown) => setDbError(toUserMessage(err, 'Your recipe database could not be opened. Reload the page to try again.')));
  }, []);

  if (dbError) {
    return (
      <div className="mx-auto flex min-h-dvh max-w-md flex-col items-center justify-center px-6 text-center">
        <DatabaseZap className="mb-4 size-10 text-danger" aria-hidden />
        <h1 className="font-serif text-2xl font-semibold">Storage unavailable</h1>
        <p className="mt-3 text-ink-2">{dbError}</p>
        <Button className="mt-6" variant="primary" onClick={() => window.location.reload()}>
          Reload
        </Button>
      </div>
    );
  }
  if (!ready) return null;

  return (
    <FeedbackProvider>
      <a href="#main" className="sr-only focus:not-sr-only focus:fixed focus:top-2 focus:left-2 focus:z-50 focus:rounded-lg focus:bg-surface focus:px-3 focus:py-2">
        Skip to content
      </a>
      <UpdatePrompt />
      <Routes />
    </FeedbackProvider>
  );
}
