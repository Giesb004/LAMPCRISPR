/**
 * Client-side OCR with Tesseract.js. The engine and language files are
 * served from this app's own origin and cached for offline use.
 */
import { relaxedSimd, simd } from 'wasm-feature-detect';
import { UserFacingError } from './errors';

export type OcrLanguage = 'nld' | 'eng';
export const OCR_LANGUAGES: { code: OcrLanguage; label: string }[] = [
  { code: 'nld', label: 'Dutch' },
  { code: 'eng', label: 'English' },
];
export const OCR_CACHE = 'ocr-assets';

function abs(path: string): string {
  return new URL(`${import.meta.env.BASE_URL}${path}`, window.location.href).href;
}

const paths = {
  worker: () => abs('ocr/worker.min.js'),
  coreDir: () => abs('ocr/core'),
  langDir: () => abs('ocr/lang'),
};

async function coreFile(): Promise<string> {
  // Mirrors Tesseract.js' own selection for the LSTM-only engine.
  const name = (await relaxedSimd())
    ? 'tesseract-core-relaxedsimd-lstm.wasm.js'
    : (await simd())
      ? 'tesseract-core-simd-lstm.wasm.js'
      : 'tesseract-core-lstm.wasm.js';
  return `${paths.coreDir()}/${name}`;
}

export async function ocrAssetUrls(langs: OcrLanguage[]): Promise<string[]> {
  return [paths.worker(), await coreFile(), ...langs.map((l) => `${paths.langDir()}/${l}.traineddata.gz`)];
}

/** True when all files needed for OCR in these languages are in the offline cache. */
export async function isOcrAvailableOffline(langs: OcrLanguage[]): Promise<boolean> {
  if (!('caches' in window)) return false;
  try {
    const cache = await caches.open(OCR_CACHE);
    const urls = await ocrAssetUrls(langs);
    const hits = await Promise.all(urls.map((u) => cache.match(u)));
    return hits.every(Boolean);
  } catch {
    return false;
  }
}

/** Downloads the OCR engine and language files into the offline cache. */
export async function downloadOcrAssets(langs: OcrLanguage[], onProgress?: (done: number, total: number) => void): Promise<void> {
  if (!('caches' in window)) throw new UserFacingError('This browser cannot store files for offline use.');
  const cache = await caches.open(OCR_CACHE);
  const urls = await ocrAssetUrls(langs);
  let done = 0;
  onProgress?.(done, urls.length);
  for (const url of urls) {
    if (!(await cache.match(url))) {
      let response: Response;
      try {
        response = await fetch(url, { cache: 'no-cache' });
      } catch {
        throw new UserFacingError('The text recognition files could not be downloaded. Connect to the internet and try again.');
      }
      if (!response.ok) throw new UserFacingError('The text recognition files could not be downloaded. Try again later.');
      try {
        await cache.put(url, response);
      } catch (err) {
        if (err instanceof DOMException && err.name === 'QuotaExceededError') {
          throw new UserFacingError('There is not enough storage space to keep text recognition available offline.');
        }
        throw err;
      }
    }
    done++;
    onProgress?.(done, urls.length);
  }
}

export async function removeOcrAssets(): Promise<void> {
  if ('caches' in window) await caches.delete(OCR_CACHE);
}

export interface OcrProgress {
  /** Index of the image being processed. */
  index: number;
  total: number;
  /** 0–1 progress of the whole batch. */
  overall: number;
  status: string;
}

export interface OcrResult {
  texts: string[];
  /** Indices of images that failed; their text is empty. */
  failed: number[];
}

function describeStatus(status: string): string {
  if (status.includes('loading tesseract core')) return 'Loading text recognition engine…';
  if (status.includes('loading language')) return 'Loading language data…';
  if (status.includes('initializ')) return 'Preparing…';
  if (status.includes('recognizing')) return 'Reading text…';
  return 'Working…';
}

/**
 * Runs OCR on the images in order with a single worker, which is always
 * terminated afterwards to release memory.
 */
export async function recognizeImages(
  images: Blob[],
  langs: OcrLanguage[],
  onProgress: (p: OcrProgress) => void,
  signal?: AbortSignal,
): Promise<OcrResult> {
  if (!langs.length) throw new UserFacingError('Choose at least one recognition language.');
  const total = images.length;
  let index = 0;
  const { createWorker, OEM } = await import('tesseract.js');

  let worker: Awaited<ReturnType<typeof createWorker>> | null = null;
  const abort = () => {
    void worker?.terminate();
  };
  signal?.addEventListener('abort', abort);

  try {
    try {
      worker = await createWorker(langs, OEM.LSTM_ONLY, {
        workerPath: paths.worker(),
        corePath: paths.coreDir(),
        langPath: paths.langDir(),
        gzip: true,
        workerBlobURL: false,
        cacheMethod: 'none',
        logger: (m: { status: string; progress: number }) => {
          const p = typeof m.progress === 'number' ? m.progress : 0;
          const recognizing = m.status.includes('recognizing');
          onProgress({
            index,
            total,
            overall: recognizing ? (index + p) / total : index / total,
            status: describeStatus(m.status),
          });
        },
      });
    } catch {
      if (signal?.aborted) throw new DOMException('Cancelled', 'AbortError');
      const offline = typeof navigator !== 'undefined' && !navigator.onLine;
      throw new UserFacingError(
        offline
          ? 'Text recognition is not available offline yet. Connect to the internet once, or download it in Settings → Offline text recognition.'
          : 'The text recognition engine could not be started. Check your connection and try again.',
      );
    }

    const texts: string[] = [];
    const failed: number[] = [];
    for (index = 0; index < total; index++) {
      if (signal?.aborted) throw new DOMException('Cancelled', 'AbortError');
      onProgress({ index, total, overall: index / total, status: 'Reading text…' });
      try {
        const result = await worker.recognize(images[index]);
        texts.push(result.data.text ?? '');
      } catch {
        if (signal?.aborted) throw new DOMException('Cancelled', 'AbortError');
        texts.push('');
        failed.push(index);
      }
    }
    onProgress({ index: total - 1, total, overall: 1, status: 'Done' });
    return { texts, failed };
  } finally {
    signal?.removeEventListener('abort', abort);
    if (worker) await worker.terminate().catch(() => undefined);
  }
}
