/**
 * Minimal hash router. Hash URLs work on GitHub Pages without server
 * rewrites and behave correctly offline under the service worker.
 */
import { useSyncExternalStore, type AnchorHTMLAttributes, type MouseEvent } from 'react';

export interface Route {
  path: string;
  segments: string[];
  query: URLSearchParams;
}

function readHash(): string {
  const hash = window.location.hash.replace(/^#/, '');
  return hash.startsWith('/') ? hash : `/${hash}`;
}

function parse(full: string): Route {
  const [path, search = ''] = full.split('?');
  return { path, segments: path.split('/').filter(Boolean).map(decodeURIComponent), query: new URLSearchParams(search) };
}

let current = readHash();
let snapshot = parse(current);
const listeners = new Set<() => void>();

/** A guard returns true when navigation may continue (e.g. after confirming discard). */
type Guard = () => boolean;
let guard: Guard | null = null;
/** Number of in-app entries pushed onto the history stack in this session. */
let depth = 0;
let skipGuardOnce = false;

export function setNavigationGuard(next: Guard | null): void {
  guard = next;
}

function emit() {
  current = readHash();
  snapshot = parse(current);
  listeners.forEach((l) => l());
}

window.addEventListener('hashchange', () => {
  const next = readHash();
  if (next === current) return;
  const skip = skipGuardOnce;
  skipGuardOnce = false;
  if (!skip && guard && !guard()) {
    // Restore the previous location without triggering another check.
    const previous = current;
    window.history.replaceState(null, '', `#${previous}`);
    return;
  }
  depth = Math.max(0, depth - 1);
  emit();
});

export function navigate(to: string, options: { replace?: boolean; force?: boolean } = {}): void {
  const target = to.startsWith('/') ? to : `/${to}`;
  if (target === current) return;
  if (!options.force && guard && !guard()) return;
  if (options.replace) {
    window.history.replaceState(null, '', `#${target}`);
  } else {
    window.history.pushState(null, '', `#${target}`);
    depth++;
  }
  emit();
  window.scrollTo({ top: 0 });
}

/** Goes back within the app, or to `fallback` when the page was opened directly. */
export function goBack(fallback: string): void {
  if (depth > 0) {
    if (guard && !guard()) return;
    skipGuardOnce = true; // already confirmed
    window.history.back();
  } else {
    navigate(fallback, { replace: true });
  }
}

export function useRoute(): Route {
  return useSyncExternalStore(
    (cb) => {
      listeners.add(cb);
      return () => listeners.delete(cb);
    },
    () => snapshot,
  );
}

export function href(to: string): string {
  return `#${to.startsWith('/') ? to : `/${to}`}`;
}

export function Link({ to, onClick, ...rest }: AnchorHTMLAttributes<HTMLAnchorElement> & { to: string }) {
  return (
    <a
      {...rest}
      href={href(to)}
      onClick={(e: MouseEvent<HTMLAnchorElement>) => {
        onClick?.(e);
        if (e.defaultPrevented || e.metaKey || e.ctrlKey || e.shiftKey || e.button !== 0) return;
        e.preventDefault();
        navigate(to);
      }}
    />
  );
}
