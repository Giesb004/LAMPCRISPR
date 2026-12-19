import { useLiveQuery } from 'dexie-react-hooks';
import { useCallback, useEffect, useRef, useState, type ReactNode } from 'react';
import {
  CloudDownload,
  CloudUpload,
  Download,
  HardDrive,
  Info,
  Monitor,
  Moon,
  Pencil,
  ScanText,
  Share,
  ShieldCheck,
  Smartphone,
  Sun,
  Trash2,
  TriangleAlert,
} from 'lucide-react';
import { db } from '../db/db';
import {
  deleteCategory,
  exportBackup,
  inspectBackupFile,
  markBackupDone,
  renameCategory,
  resetAllData,
  restoreMerge,
  restoreReplace,
  type RestoreSummary,
} from '../db/repo';
import { Dialog } from '../components/Dialog';
import { useFeedback } from '../components/feedback';
import { Button, IconButton, Notice, PageHeader, ProgressBar, Segmented, Toggle } from '../components/ui';
import { useInstallPrompt, detectPlatform, useOnline } from '../hooks/usePwa';
import { useSetting } from '../hooks/useSetting';
import { useTheme } from '../hooks/useTheme';
import type { ConflictPolicy, ValidatedBackup } from '../lib/backup';
import { BackupError } from '../lib/backup';
import { toUserMessage } from '../lib/errors';
import { downloadOcrAssets, isOcrAvailableOffline, removeOcrAssets } from '../lib/ocr';
import { useRoute } from '../lib/router';
import { formatBytes, getStorageInfo, requestPersistentStorage, type StorageInfo } from '../lib/storage';
import type { ThemePreference } from '../types';

function Section({ id, title, icon, children }: { id?: string; title: string; icon: ReactNode; children: ReactNode }) {
  return (
    <section id={id} className="card scroll-mt-24 p-4 md:p-5" aria-labelledby={id ? `${id}-title` : undefined}>
      <h2 id={id ? `${id}-title` : undefined} className="mb-4 flex items-center gap-2 text-[17px] font-semibold">
        <span className="text-accent">{icon}</span>
        {title}
      </h2>
      <div className="space-y-4">{children}</div>
    </section>
  );
}

function downloadBlob(blob: Blob, fileName: string) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = fileName;
  document.body.appendChild(a);
  a.click();
  a.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 10_000);
}

function StorageSection() {
  const [info, setInfo] = useState<StorageInfo | null>(null);
  const { toast } = useFeedback();
  const refresh = useCallback(() => void getStorageInfo().then(setInfo), []);
  useEffect(refresh, [refresh]);
  const pct = info?.usage !== null && info?.quota ? (info.usage as number) / info.quota : null;
  return (
    <Section id="storage" title="Storage on this device" icon={<HardDrive className="size-5" />}>
      {info && !info.supported ? (
        <p className="text-[14px] text-ink-2">This browser does not report storage details.</p>
      ) : (
        <>
          <div>
            <div className="mb-1.5 flex justify-between text-[14px]">
              <span className="text-ink-2">Used</span>
              <span className="font-medium tabular-nums">
                {formatBytes(info?.usage ?? null)}
                {info?.quota ? <span className="text-ink-3"> of {formatBytes(info.quota)}</span> : null}
              </span>
            </div>
            {pct !== null && <ProgressBar value={pct} label="Storage used" />}
          </div>
          <div className="flex items-center justify-between gap-3">
            <div>
              <p className="text-[15px]">Persistent storage</p>
              <p className="text-[13px] text-ink-3">
                {info?.persisted === true
                  ? 'Granted: the browser will not clear this data on its own when space runs low.'
                  : info?.persisted === false
                    ? 'Not granted: the browser may clear data when the device runs low on space.'
                    : 'Unknown in this browser.'}
              </p>
            </div>
            {info?.persisted === false && (
              <Button
                size="sm"
                onClick={() =>
                  void requestPersistentStorage().then((ok) => {
                    toast(ok ? 'Persistent storage granted' : 'The browser did not grant persistent storage. Installing the app can help.', ok ? 'success' : 'info');
                    refresh();
                  })
                }
              >
                Request
              </Button>
            )}
            {info?.persisted === true && <ShieldCheck className="size-6 shrink-0 text-accent" aria-label="Granted" />}
          </div>
        </>
      )}
      <Notice tone="info" icon={<Info className="size-5" aria-hidden />}>
        Browser storage is not a permanent backup. Your data is lost if you clear this site's data, uninstall the browser or lose the device. Export a backup regularly and keep it somewhere safe.
      </Notice>
    </Section>
  );
}

function RestoreDialog({ backup, onClose }: { backup: ValidatedBackup | null; onClose: () => void }) {
  const [mode, setMode] = useState<'merge' | 'replace'>('merge');
  const [policy, setPolicy] = useState<ConflictPolicy>('keep-newer');
  const [busy, setBusy] = useState(false);
  const { toast, confirm } = useFeedback();
  const existingCount = useLiveQuery(() => db.recipes.count(), []);

  if (!backup) return null;
  const c = backup.content;

  const run = async () => {
    if (mode === 'replace') {
      const ok = await confirm({
        title: 'Replace all data?',
        message: `All ${existingCount ?? 0} recipes, plans and shopping items on this device will be replaced by the contents of the backup. This cannot be undone.`,
        confirmLabel: 'Replace everything',
        danger: true,
        requireText: 'REPLACE',
      });
      if (!ok) return;
    }
    setBusy(true);
    try {
      const summary: RestoreSummary = mode === 'replace' ? await restoreReplace(backup) : await restoreMerge(backup, policy);
      const parts = [
        `${summary.recipesAdded} added`,
        summary.recipesUpdated ? `${summary.recipesUpdated} updated` : '',
        summary.recipesCopied ? `${summary.recipesCopied} kept as copies` : '',
        summary.recipesSkipped ? `${summary.recipesSkipped} skipped` : '',
      ].filter(Boolean);
      toast(`Backup restored: ${parts.join(', ')}.`);
      onClose();
    } catch (err) {
      toast(toUserMessage(err, 'The backup could not be restored. Nothing was changed.'), 'error');
    } finally {
      setBusy(false);
    }
  };

  return (
    <Dialog
      open
      onClose={onClose}
      title="Restore backup"
      footer={
        <>
          <Button variant="ghost" onClick={onClose} disabled={busy}>
            Cancel
          </Button>
          <Button variant={mode === 'replace' ? 'danger' : 'primary'} loading={busy} onClick={() => void run()}>
            {mode === 'replace' ? 'Replace data' : 'Merge backup'}
          </Button>
        </>
      }
    >
      <div className="space-y-4 text-[15px]">
        <div className="rounded-xl bg-surface-2 px-4 py-3">
          <p className="font-medium">Backup from {new Date(backup.manifest.createdAt).toLocaleString()}</p>
          <p className="text-[14px] text-ink-2">
            {c.recipes.length} recipes · {c.images.length} images · {c.mealPlan.length} planned dinners · {c.shoppingItems.length} shopping items
          </p>
        </div>
        {backup.warnings.length > 0 && (
          <Notice tone="warn">
            <ul className="list-disc pl-4">
              {Array.from(new Set(backup.warnings)).map((w) => (
                <li key={w}>{w}</li>
              ))}
            </ul>
          </Notice>
        )}
        <fieldset className="space-y-2">
          <legend className="label">How should the backup be restored?</legend>
          <label className="flex cursor-pointer gap-3 rounded-xl border border-line p-3 has-[:checked]:border-accent">
            <input type="radio" name="restore-mode" className="mt-1 accent-[var(--c-accent)]" checked={mode === 'merge'} onChange={() => setMode('merge')} />
            <span>
              <span className="block font-medium">Merge with existing data</span>
              <span className="block text-[14px] text-ink-2">Adds what is missing. Nothing on this device is deleted.</span>
            </span>
          </label>
          <label className="flex cursor-pointer gap-3 rounded-xl border border-line p-3 has-[:checked]:border-danger">
            <input type="radio" name="restore-mode" className="mt-1 accent-[var(--c-danger)]" checked={mode === 'replace'} onChange={() => setMode('replace')} />
            <span>
              <span className="block font-medium">Replace all data</span>
              <span className="block text-[14px] text-ink-2">Deletes everything on this device and restores the backup exactly.</span>
            </span>
          </label>
        </fieldset>
        {mode === 'merge' && (
          <label className="block">
            <span className="label">When a recipe exists on both</span>
            <select className="field h-11" value={policy} onChange={(e) => setPolicy(e.target.value as ConflictPolicy)}>
              <option value="keep-newer">Keep the most recently edited version</option>
              <option value="keep-existing">Keep the version on this device</option>
              <option value="keep-both">Keep both (the backup version as a copy)</option>
            </select>
            <span className="mt-1 block text-[13px] text-ink-3">Recipes that are identical are skipped automatically.</span>
          </label>
        )}
      </div>
    </Dialog>
  );
}

function BackupSection() {
  const [lastBackupAt] = useSetting<number | null>('lastBackupAt', null);
  const [reminder, setReminder] = useSetting<'monthly' | 'off'>('backupReminder', 'monthly');
  const [busy, setBusy] = useState<'export' | 'share' | 'import' | null>(null);
  const [pending, setPending] = useState<ValidatedBackup | null>(null);
  const fileRef = useRef<HTMLInputElement>(null);
  const { toast } = useFeedback();
  const canShareFiles = typeof navigator.canShare === 'function' && navigator.canShare({ files: [new File([''], 'test.zip', { type: 'application/zip' })] });

  const doExport = async (share: boolean) => {
    setBusy(share ? 'share' : 'export');
    try {
      const { blob, fileName, recipeCount } = await exportBackup(__APP_VERSION__);
      if (share) {
        const file = new File([blob], fileName, { type: 'application/zip' });
        try {
          await navigator.share({ files: [file], title: 'Recipe Library backup' });
        } catch (err) {
          if (err instanceof DOMException && err.name === 'AbortError') return;
          throw err;
        }
      } else {
        downloadBlob(blob, fileName);
      }
      await markBackupDone();
      toast(`Backup created with ${recipeCount} recipe${recipeCount === 1 ? '' : 's'}.`);
    } catch (err) {
      toast(toUserMessage(err, 'The backup could not be created. Try again.'), 'error');
    } finally {
      setBusy(null);
    }
  };

  const onFile = async (file: File | undefined) => {
    if (fileRef.current) fileRef.current.value = '';
    if (!file) return;
    setBusy('import');
    try {
      setPending(await inspectBackupFile(file));
    } catch (err) {
      toast(err instanceof BackupError ? err.message : toUserMessage(err, 'This file could not be read as a backup.'), 'error');
    } finally {
      setBusy(null);
    }
  };

  return (
    <Section id="backup" title="Backup and restore" icon={<CloudDownload className="size-5" />}>
      <p className="text-[14px] text-ink-2">
        A backup is a single ZIP file with all recipes, images, plans, shopping lists and cooking progress. Save it to cloud storage or your computer.
      </p>
      <p className="text-[14px]">
        Last backup:{' '}
        <strong className="font-medium">{lastBackupAt ? new Date(lastBackupAt).toLocaleString(undefined, { dateStyle: 'long', timeStyle: 'short' }) : 'never'}</strong>
      </p>
      <div className="flex flex-wrap gap-2">
        <Button variant="primary" icon={<Download className="size-5" />} loading={busy === 'export'} disabled={busy !== null} onClick={() => void doExport(false)}>
          Download backup
        </Button>
        {canShareFiles && (
          <Button icon={<Share className="size-5" />} loading={busy === 'share'} disabled={busy !== null} onClick={() => void doExport(true)}>
            Save to Files…
          </Button>
        )}
        <Button icon={<CloudUpload className="size-5" />} loading={busy === 'import'} disabled={busy !== null} onClick={() => fileRef.current?.click()}>
          Restore from file
        </Button>
        <input ref={fileRef} type="file" accept=".zip,application/zip" className="sr-only" tabIndex={-1} onChange={(e) => void onFile(e.target.files?.[0])} />
      </div>
      <Toggle
        label="Monthly backup reminder"
        description="Show a reminder when your last backup is more than a month old."
        checked={reminder === 'monthly'}
        onChange={(v) => void setReminder(v ? 'monthly' : 'off')}
      />
      <RestoreDialog backup={pending} onClose={() => setPending(null)} />
    </Section>
  );
}

function OcrSection() {
  const [ready, setReady] = useState<boolean | null>(null);
  const [progress, setProgress] = useState<number | null>(null);
  const online = useOnline();
  const { toast } = useFeedback();
  const refresh = useCallback(() => void isOcrAvailableOffline(['nld', 'eng']).then(setReady), []);
  useEffect(refresh, [refresh]);

  return (
    <Section id="ocr" title="Offline text recognition" icon={<ScanText className="size-5" />}>
      <p className="text-[14px] text-ink-2">
        Reading screenshots needs a one-time download of about 10 MB (recognition engine plus Dutch and English language data). After that it works without internet.
      </p>
      <p className="text-[14px]">
        Status:{' '}
        <strong className="font-medium">{ready === null ? 'Checking…' : ready ? 'Available offline' : 'Not downloaded yet'}</strong>
      </p>
      {progress !== null && <ProgressBar value={progress} label="Download progress" />}
      <div className="flex flex-wrap gap-2">
        {!ready && (
          <Button
            variant="primary"
            icon={<Download className="size-5" />}
            disabled={!online || progress !== null}
            loading={progress !== null}
            onClick={() => {
              setProgress(0);
              downloadOcrAssets(['nld', 'eng'], (done, total) => setProgress(done / total))
                .then(() => toast('Text recognition is now available offline.'))
                .catch((err: unknown) => toast(toUserMessage(err), 'error'))
                .finally(() => {
                  setProgress(null);
                  refresh();
                });
            }}
          >
            {online ? 'Download for offline use' : 'Connect to download'}
          </Button>
        )}
        {ready && (
          <Button
            variant="ghost"
            icon={<Trash2 className="size-5" />}
            onClick={() => void removeOcrAssets().then(refresh)}
          >
            Remove offline files
          </Button>
        )}
      </div>
    </Section>
  );
}

function CategoriesSection() {
  const categories = useLiveQuery(() => db.categories.orderBy('name').toArray(), []);
  const [renaming, setRenaming] = useState<{ from: string; to: string } | null>(null);
  const { toast, confirm } = useFeedback();
  if (!categories) return null;
  return (
    <Section id="categories" title="Categories" icon={<Pencil className="size-5" />}>
      {categories.length === 0 ? (
        <p className="text-[14px] text-ink-2">No categories yet. Add them while editing a recipe.</p>
      ) : (
        <ul className="-my-1 divide-y divide-line/70">
          {categories.map((c) => (
            <li key={c.name} className="flex items-center gap-2 py-1.5">
              <span className="flex-1 text-[15px]">{c.name}</span>
              <IconButton label={`Rename ${c.name}`} size="sm" onClick={() => setRenaming({ from: c.name, to: c.name })}>
                <Pencil className="size-4" />
              </IconButton>
              <IconButton
                label={`Delete ${c.name}`}
                size="sm"
                onClick={async () => {
                  const ok = await confirm({
                    title: 'Delete category?',
                    message: `“${c.name}” will be removed from all recipes. The recipes themselves are kept.`,
                    confirmLabel: 'Delete',
                    danger: true,
                  });
                  if (ok) await deleteCategory(c.name).catch((err: unknown) => toast(toUserMessage(err), 'error'));
                }}
              >
                <Trash2 className="size-4" />
              </IconButton>
            </li>
          ))}
        </ul>
      )}
      <Dialog
        open={renaming !== null}
        onClose={() => setRenaming(null)}
        title="Rename category"
        footer={
          <>
            <Button variant="ghost" onClick={() => setRenaming(null)}>
              Cancel
            </Button>
            <Button
              variant="primary"
              disabled={!renaming?.to.trim()}
              onClick={() => {
                if (!renaming) return;
                renameCategory(renaming.from, renaming.to)
                  .then(() => setRenaming(null))
                  .catch((err: unknown) => toast(toUserMessage(err), 'error'));
              }}
            >
              Rename
            </Button>
          </>
        }
      >
        <input
          className="field"
          aria-label="Category name"
          value={renaming?.to ?? ''}
          onChange={(e) => setRenaming((r) => (r ? { ...r, to: e.target.value } : r))}
        />
      </Dialog>
    </Section>
  );
}

function InstallSection() {
  const { canPrompt, prompt, installed } = useInstallPrompt();
  const platform = detectPlatform();
  return (
    <Section id="install" title="Install the app" icon={<Smartphone className="size-5" />}>
      {installed ? (
        <p className="text-[14px] text-ink-2">You are using the installed app.</p>
      ) : (
        <>
          {canPrompt && (
            <Button variant="primary" icon={<Download className="size-5" />} onClick={() => void prompt()}>
              Install Recipe Library
            </Button>
          )}
          {platform === 'ios' && (
            <ol className="list-decimal space-y-1 pl-5 text-[14px] text-ink-2">
              <li>Open this page in Safari.</li>
              <li>
                Tap the <strong className="text-ink">Share</strong> button.
              </li>
              <li>
                Choose <strong className="text-ink">Add to Home Screen</strong>, then <strong className="text-ink">Add</strong>.
              </li>
            </ol>
          )}
          {platform === 'android' && !canPrompt && (
            <ol className="list-decimal space-y-1 pl-5 text-[14px] text-ink-2">
              <li>Open this page in Chrome.</li>
              <li>
                Tap the <strong className="text-ink">⋮</strong> menu.
              </li>
              <li>
                Choose <strong className="text-ink">Install app</strong> or <strong className="text-ink">Add to Home screen</strong>.
              </li>
            </ol>
          )}
          {platform === 'desktop' && !canPrompt && (
            <p className="text-[14px] text-ink-2">In Chrome or Edge, use the install icon in the address bar. In Safari on macOS, choose File → Add to Dock.</p>
          )}
          <p className="text-[13px] text-ink-3">Installing gives a full-screen app, works offline and makes it less likely the browser clears your data.</p>
        </>
      )}
    </Section>
  );
}

function ResetSection() {
  const { confirm, toast } = useFeedback();
  return (
    <Section id="reset" title="Reset application data" icon={<TriangleAlert className="size-5" />}>
      <p className="text-[14px] text-ink-2">Permanently deletes all recipes, images, plans, shopping lists and settings on this device. Make a backup first.</p>
      <Button
        variant="danger"
        icon={<Trash2 className="size-5" />}
        onClick={async () => {
          const ok = await confirm({
            title: 'Delete all data?',
            message: 'Everything stored by this app on this device will be deleted. This cannot be undone.',
            confirmLabel: 'Delete everything',
            danger: true,
            requireText: 'DELETE',
          });
          if (!ok) return;
          try {
            await resetAllData();
            await removeOcrAssets().catch(() => undefined);
            try {
              localStorage.clear();
              sessionStorage.clear();
            } catch {
              // ignore
            }
            toast('All data has been deleted.');
            window.location.hash = '#/';
            window.location.reload();
          } catch (err) {
            toast(toUserMessage(err), 'error');
          }
        }}
      >
        Reset all data
      </Button>
    </Section>
  );
}

export function SettingsPage() {
  const [theme, setTheme] = useTheme();
  const route = useRoute();
  const section = route.query.get('section');
  useEffect(() => {
    if (section) document.getElementById(section)?.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }, [section]);

  return (
    <div className="mx-auto max-w-2xl">
      <PageHeader title="Settings" />
      <div className="space-y-4">
        <Section title="Appearance" icon={<Sun className="size-5" />}>
          <Segmented<ThemePreference>
            label="Theme"
            value={theme}
            onChange={setTheme}
            options={[
              { value: 'system', label: 'System', icon: <Monitor className="size-4" aria-hidden /> },
              { value: 'light', label: 'Light', icon: <Sun className="size-4" aria-hidden /> },
              { value: 'dark', label: 'Dark', icon: <Moon className="size-4" aria-hidden /> },
            ]}
          />
        </Section>
        <BackupSection />
        <StorageSection />
        <OcrSection />
        <CategoriesSection />
        <InstallSection />
        <Section title="About" icon={<Info className="size-5" />}>
          <dl className="grid grid-cols-[auto_1fr] gap-x-4 gap-y-1 text-[14px]">
            <dt className="text-ink-3">Version</dt>
            <dd>{__APP_VERSION__}</dd>
            <dt className="text-ink-3">Data</dt>
            <dd>Stored only on this device. No accounts, no tracking, no servers.</dd>
          </dl>
        </Section>
        <ResetSection />
      </div>
    </div>
  );
}
