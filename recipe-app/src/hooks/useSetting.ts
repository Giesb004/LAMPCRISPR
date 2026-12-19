import { useLiveQuery } from 'dexie-react-hooks';
import { useCallback } from 'react';
import { db } from '../db/db';
import { setSetting } from '../db/repo';

/** Live-updating setting stored in IndexedDB. */
export function useSetting<T>(key: string, fallback: T): [T, (value: T) => Promise<void>, boolean] {
  const row = useLiveQuery(() => db.settings.get(key), [key], null);
  const loaded = row !== null;
  const value = row ? (row.value as T) : fallback;
  const set = useCallback((v: T) => setSetting(key, v), [key]);
  return [value, set, loaded];
}
