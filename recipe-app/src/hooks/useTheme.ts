import { useEffect, useState } from 'react';
import type { ThemePreference } from '../types';
import { useSetting } from './useSetting';

const STORAGE_KEY = 'recipe-theme';

function initialPreference(): ThemePreference {
  try {
    const v = localStorage.getItem(STORAGE_KEY);
    if (v === 'light' || v === 'dark' || v === 'system') return v;
  } catch {
    // localStorage unavailable
  }
  return 'system';
}

function systemDark(): boolean {
  return window.matchMedia('(prefers-color-scheme: dark)').matches;
}

export function applyTheme(preference: ThemePreference): void {
  const dark = preference === 'dark' || (preference === 'system' && systemDark());
  document.documentElement.classList.toggle('dark', dark);
  const color = dark ? '#131312' : '#f7f5f0';
  document.querySelectorAll('meta[name="theme-color"]').forEach((m) => m.setAttribute('content', color));
}

/** Theme preference persisted in IndexedDB (for backups) and mirrored to localStorage (to avoid a flash on start). */
export function useTheme(): [ThemePreference, (value: ThemePreference) => void] {
  const [initial] = useState<ThemePreference>(initialPreference);
  const [stored, setStored, loaded] = useSetting<ThemePreference>('theme', initial);
  // Optimistic value so the UI reacts before IndexedDB confirms the write.
  const [optimistic, setOptimistic] = useState<ThemePreference | null>(null);
  const preference = optimistic ?? (loaded ? stored : initial);
  if (optimistic !== null && loaded && stored === optimistic) setOptimistic(null);

  useEffect(() => {
    applyTheme(preference);
    try {
      localStorage.setItem(STORAGE_KEY, preference);
    } catch {
      // ignore
    }
    if (preference !== 'system') return;
    const mq = window.matchMedia('(prefers-color-scheme: dark)');
    const onChange = () => applyTheme('system');
    mq.addEventListener('change', onChange);
    return () => mq.removeEventListener('change', onChange);
  }, [preference]);

  const update = (value: ThemePreference) => {
    setOptimistic(value);
    void setStored(value);
  };
  return [preference, update];
}
