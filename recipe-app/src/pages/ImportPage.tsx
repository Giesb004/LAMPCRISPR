import { useLiveQuery } from 'dexie-react-hooks';
import { useEffect, useRef, useState } from 'react';
import { AlertTriangle, ArrowDown, ArrowUp, ClipboardPaste, Images, PenLine, ScanText, Sparkles, WifiOff, X } from 'lucide-react';
import { db } from '../db/db';
import { deleteDraft, saveDraft, saveImage } from '../db/repo';
import { useFeedback } from '../components/feedback';
import { Button, IconButton, Notice, PageHeader, ProgressBar, Segmented, cx } from '../components/ui';
import { useOnline } from '../hooks/usePwa';
import { toUserMessage } from '../lib/errors';
import { ACCEPT_ATTRIBUTE, validateImageFile } from '../lib/image';
import { createId } from '../lib/ids';
import { mergeOcrTexts } from '../lib/ocrMerge';
import { downloadOcrAssets, isOcrAvailableOffline, OCR_LANGUAGES, recognizeImages, type OcrLanguage, type OcrProgress } from '../lib/ocr';
import { parseRecipeText } from '../lib/recipeParser';
import { navigate } from '../lib/router';

type Tab = 'paste' | 'screenshots';
const PASTE_KEY = 'recipe-import-paste';
const OCR_TEXT_KEY = 'recipe-import-ocr-text';

function readSession(key: string): string {
  try {
    return sessionStorage.getItem(key) ?? '';
  } catch {
    return '';
  }
}
function writeSession(key: string, value: string) {
  try {
    if (value) sessionStorage.setItem(key, value);
    else sessionStorage.removeItem(key);
  } catch {
    // ignore
  }
}

async function startReview(text: string, coverFile: File | null): Promise<void> {
  const { recipe, warnings } = parseRecipeText(text);
  if (coverFile) recipe.imageId = await saveImage(coverFile);
  await saveDraft({ key: 'import', recipe, sourceText: text, warnings });
  navigate('/import/review');
}

function PendingImport() {
  const draft = useLiveQuery(() => db.drafts.get('import'), []);
  if (!draft) return null;
  return (
    <div className="mb-4">
      <Notice
        tone="info"
        action={
          <div className="flex gap-1">
            <Button size="sm" variant="ghost" onClick={() => void deleteDraft('import')}>
              Discard
            </Button>
            <Button size="sm" variant="primary" onClick={() => navigate('/import/review')}>
              Continue
            </Button>
          </div>
        }
      >
        You have an unsaved import{draft.recipe.title ? `: “${draft.recipe.title}”` : ''}.
      </Notice>
    </div>
  );
}

function PasteImport() {
  const [text, setText] = useState(() => readSession(PASTE_KEY));
  const [busy, setBusy] = useState(false);
  const { toast } = useFeedback();
  useEffect(() => writeSession(PASTE_KEY, text), [text]);

  const pasteFromClipboard = async () => {
    try {
      const clip = await navigator.clipboard.readText();
      if (clip) setText(clip);
    } catch {
      toast('Your browser does not allow reading the clipboard here. Long-press the text field and choose Paste.', 'info');
    }
  };

  return (
    <div className="space-y-3">
      <p className="text-[15px] text-ink-2">
        Paste a full recipe: title, servings, ingredients and steps. Stories, ads and comments are left out. You can check everything before saving.
      </p>
      <textarea
        className="field min-h-[45dvh] font-mono text-[14px] leading-relaxed"
        placeholder={'Pancakes\n4 servings\n\nIngredients\n250 g flour\n500 ml milk\n2 eggs\n\nInstructions\n1. Whisk everything together…'}
        aria-label="Recipe text"
        value={text}
        onChange={(e) => setText(e.target.value)}
      />
      <div className="flex flex-wrap gap-2">
        {typeof navigator.clipboard?.readText === 'function' && (
          <Button icon={<ClipboardPaste className="size-5" />} onClick={() => void pasteFromClipboard()}>
            Paste
          </Button>
        )}
        {text && (
          <Button variant="ghost" onClick={() => setText('')}>
            Clear
          </Button>
        )}
        <div className="flex-1" />
        <Button
          variant="primary"
          size="lg"
          loading={busy}
          disabled={!text.trim()}
          icon={<Sparkles className="size-5" />}
          onClick={() => {
            setBusy(true);
            startReview(text, null)
              .then(() => writeSession(PASTE_KEY, ''))
              .catch((err: unknown) => toast(toUserMessage(err, 'The text could not be read. Your text has been kept; try again.'), 'error'))
              .finally(() => setBusy(false));
          }}
        >
          Read recipe
        </Button>
      </div>
    </div>
  );
}

interface Shot {
  id: string;
  file: File;
  url: string;
}

function ScreenshotImport() {
  const [shots, setShots] = useState<Shot[]>([]);
  const [langs, setLangs] = useState<OcrLanguage[]>(['nld', 'eng']);
  const [progress, setProgress] = useState<OcrProgress | null>(null);
  const [text, setText] = useState(() => readSession(OCR_TEXT_KEY));
  const [info, setInfo] = useState<string | null>(null);
  const [failed, setFailed] = useState<number[]>([]);
  const [coverId, setCoverId] = useState<string | null>(null);
  const [offlineReady, setOfflineReady] = useState<boolean | null>(null);
  const [busy, setBusy] = useState(false);
  const online = useOnline();
  const abortRef = useRef<AbortController | null>(null);
  const fileRef = useRef<HTMLInputElement>(null);
  const shotsRef = useRef<Shot[]>([]);
  const { toast } = useFeedback();
  useEffect(() => {
    shotsRef.current = shots;
  }, [shots]);

  useEffect(() => writeSession(OCR_TEXT_KEY, text), [text]);
  useEffect(() => {
    void isOcrAvailableOffline(langs).then(setOfflineReady);
  }, [langs, progress]);
  // Release image memory when leaving the page.
  useEffect(
    () => () => {
      shotsRef.current.forEach((s) => URL.revokeObjectURL(s.url));
      abortRef.current?.abort();
    },
    [],
  );

  const addFiles = (files: FileList | null) => {
    if (!files) return;
    const accepted: Shot[] = [];
    const problems: string[] = [];
    for (const file of Array.from(files)) {
      const problem = validateImageFile(file);
      if (problem) problems.push(problem);
      else accepted.push({ id: createId(), file, url: URL.createObjectURL(file) });
    }
    if (problems.length) toast(problems.join(' '), 'error');
    setShots((s) => [...s, ...accepted]);
    if (fileRef.current) fileRef.current.value = '';
  };

  const remove = (id: string) => {
    setShots((s) => {
      const shot = s.find((x) => x.id === id);
      if (shot) URL.revokeObjectURL(shot.url);
      return s.filter((x) => x.id !== id);
    });
    if (coverId === id) setCoverId(null);
  };

  const move = (i: number, dir: -1 | 1) =>
    setShots((s) => {
      const n = [...s];
      [n[i], n[i + dir]] = [n[i + dir], n[i]];
      return n;
    });

  const run = async () => {
    const controller = new AbortController();
    abortRef.current = controller;
    setFailed([]);
    setInfo(null);
    setProgress({ index: 0, total: shots.length, overall: 0, status: 'Starting…' });
    try {
      const result = await recognizeImages(shots.map((s) => s.file), langs, setProgress, controller.signal);
      // The engine is loaded now; keep its files for offline use (served from the HTTP cache).
      if (navigator.onLine) void downloadOcrAssets(langs).catch(() => undefined);
      const merged = mergeOcrTexts(result.texts.filter((_, i) => !result.failed.includes(i)));
      setFailed(result.failed);
      if (!merged.text.trim()) {
        toast('No text was found in the screenshots. Make sure the recipe text is clearly visible.', 'error');
      } else {
        setText(merged.text);
        setInfo(merged.removedLines > 0 ? `${merged.removedLines} line${merged.removedLines === 1 ? '' : 's'} repeated between screenshots ${merged.removedLines === 1 ? 'was' : 'were'} removed.` : null);
      }
    } catch (err) {
      if (!(err instanceof DOMException && err.name === 'AbortError')) toast(toUserMessage(err, 'Text recognition failed. Try again, or paste the text instead.'), 'error');
    } finally {
      setProgress(null);
      abortRef.current = null;
    }
  };

  const proceed = async () => {
    setBusy(true);
    try {
      const cover = shots.find((s) => s.id === coverId)?.file ?? null;
      await startReview(text, cover);
      // Screenshots are not kept unless one was chosen as the cover image.
      shots.forEach((s) => URL.revokeObjectURL(s.url));
      setShots([]);
      setText('');
      writeSession(OCR_TEXT_KEY, '');
    } catch (err) {
      toast(toUserMessage(err, 'The recipe could not be prepared. Your text has been kept; try again.'), 'error');
    } finally {
      setBusy(false);
    }
  };

  const running = progress !== null;

  return (
    <div className="space-y-4">
      <p className="text-[15px] text-ink-2">
        Add one or more screenshots of a single recipe, in reading order. Text is recognised on this device; nothing is uploaded.
      </p>

      {!online && offlineReady === false && (
        <Notice tone="warn" icon={<WifiOff className="size-5" aria-hidden />}>
          Text recognition has not been downloaded for offline use yet. Connect to the internet once, or paste the text instead.
        </Notice>
      )}

      <input ref={fileRef} type="file" accept={ACCEPT_ATTRIBUTE} multiple className="sr-only" tabIndex={-1} onChange={(e) => addFiles(e.target.files)} />

      {shots.length > 0 && (
        <ol className="space-y-2">
          {shots.map((shot, i) => (
            <li key={shot.id} className={cx('card flex items-center gap-3 p-2', failed.includes(i) && 'border-danger')}>
              <img src={shot.url} alt={`Screenshot ${i + 1}`} className="h-20 w-14 shrink-0 rounded-lg bg-surface-2 object-cover object-top" />
              <div className="min-w-0 flex-1">
                <p className="text-[15px] font-medium">Screenshot {i + 1}</p>
                <p className="truncate text-[13px] text-ink-3">{shot.file.name}</p>
                {failed.includes(i) && <p className="text-[13px] text-danger">Could not be read</p>}
                <label className="mt-1 inline-flex cursor-pointer items-center gap-1.5 text-[13px] text-ink-2">
                  <input type="checkbox" className="accent-[var(--c-accent)]" checked={coverId === shot.id} onChange={() => setCoverId(coverId === shot.id ? null : shot.id)} disabled={running} />
                  Use as cover image
                </label>
              </div>
              <div className="flex flex-col">
                <IconButton label={`Move screenshot ${i + 1} up`} size="sm" disabled={i === 0 || running} onClick={() => move(i, -1)}>
                  <ArrowUp className="size-4" />
                </IconButton>
                <IconButton label={`Move screenshot ${i + 1} down`} size="sm" disabled={i === shots.length - 1 || running} onClick={() => move(i, 1)}>
                  <ArrowDown className="size-4" />
                </IconButton>
              </div>
              <IconButton label={`Remove screenshot ${i + 1}`} size="sm" disabled={running} onClick={() => remove(shot.id)}>
                <X className="size-4" />
              </IconButton>
            </li>
          ))}
        </ol>
      )}

      <div className="flex flex-wrap items-center gap-2">
        <Button icon={<Images className="size-5" />} onClick={() => fileRef.current?.click()} disabled={running}>
          {shots.length ? 'Add more' : 'Choose screenshots'}
        </Button>
        <fieldset className="flex items-center gap-3 text-[14px]">
          <legend className="sr-only">Recognition languages</legend>
          {OCR_LANGUAGES.map((l) => (
            <label key={l.code} className="inline-flex cursor-pointer items-center gap-1.5">
              <input
                type="checkbox"
                className="size-4 accent-[var(--c-accent)]"
                checked={langs.includes(l.code)}
                disabled={running}
                onChange={() => setLangs((ls) => (ls.includes(l.code) ? ls.filter((x) => x !== l.code) : [...ls, l.code]))}
              />
              {l.label}
            </label>
          ))}
        </fieldset>
      </div>

      {shots.length > 0 && !running && (
        <Button variant="primary" size="lg" className="w-full sm:w-auto" icon={<ScanText className="size-5" />} disabled={!langs.length} onClick={() => void run()}>
          {text ? 'Read text again' : 'Read text'}
        </Button>
      )}

      {running && progress && (
        <div className="card space-y-3 p-4" aria-live="polite">
          <div className="flex items-center justify-between text-[14px]">
            <span>
              {progress.status} {progress.total > 1 && `(screenshot ${Math.min(progress.index + 1, progress.total)} of ${progress.total})`}
            </span>
            <span className="tabular-nums text-ink-3">{Math.round(progress.overall * 100)}%</span>
          </div>
          <ProgressBar value={progress.overall} label="Text recognition progress" />
          <Button size="sm" variant="ghost" onClick={() => abortRef.current?.abort()}>
            Cancel
          </Button>
        </div>
      )}

      {failed.length > 0 && !running && (
        <Notice tone="warn" icon={<AlertTriangle className="size-5" aria-hidden />}>
          {failed.length === 1 ? 'One screenshot' : `${failed.length} screenshots`} could not be read. Try a sharper screenshot, or type the missing part below.
        </Notice>
      )}

      {text && !running && (
        <div className="space-y-3 animate-fade-in">
          <label className="block">
            <span className="label">Recognised text — correct any mistakes</span>
            <textarea className="field min-h-[40dvh] font-mono text-[14px] leading-relaxed" value={text} onChange={(e) => setText(e.target.value)} />
          </label>
          {info && <p className="text-[13px] text-ink-3">{info}</p>}
          <div className="flex justify-end">
            <Button variant="primary" size="lg" loading={busy} icon={<Sparkles className="size-5" />} disabled={!text.trim()} onClick={() => void proceed()}>
              Read recipe
            </Button>
          </div>
        </div>
      )}
    </div>
  );
}

export default function ImportPage() {
  const [tab, setTab] = useState<Tab>('paste');
  return (
    <div className="mx-auto max-w-2xl">
      <PageHeader title="Add recipe" />
      <PendingImport />
      <div className="mb-5 flex flex-wrap items-center justify-between gap-3">
        <Segmented
          label="Import method"
          value={tab}
          onChange={setTab}
          options={[
            { value: 'paste', label: 'Paste text', icon: <ClipboardPaste className="size-4" aria-hidden /> },
            { value: 'screenshots', label: 'Screenshots', icon: <Images className="size-4" aria-hidden /> },
          ]}
        />
        <Button variant="ghost" icon={<PenLine className="size-5" />} onClick={() => navigate('/new')}>
          Write manually
        </Button>
      </div>
      {/* Both stay mounted so switching tabs never discards input. */}
      <div hidden={tab !== 'paste'}>
        <PasteImport />
      </div>
      <div hidden={tab !== 'screenshots'}>
        <ScreenshotImport />
      </div>
    </div>
  );
}
