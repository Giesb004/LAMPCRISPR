/** Local image processing: validation, resizing, compression and hashing. */
import { UserFacingError } from './errors';

export const ACCEPTED_IMAGE_TYPES = ['image/jpeg', 'image/png', 'image/webp'] as const;
export const ACCEPT_ATTRIBUTE = ACCEPTED_IMAGE_TYPES.join(',');
const MAX_INPUT_BYTES = 40 * 1024 * 1024;
const COVER_MAX_EDGE = 1600;

/** Returns a user-facing error message, or null when the file is acceptable. */
export function validateImageFile(file: File): string | null {
  const type = file.type.toLowerCase();
  const name = file.name.toLowerCase();
  if (/\.(heic|heif)$/.test(name) || type.includes('heic') || type.includes('heif')) {
    return `"${file.name}" is a HEIC photo, which browsers cannot read. Take a screenshot instead, or export the photo as JPEG.`;
  }
  if (!(ACCEPTED_IMAGE_TYPES as readonly string[]).includes(type)) {
    return `"${file.name}" is not a supported image. Use JPEG, PNG or WebP.`;
  }
  if (file.size === 0) return `"${file.name}" is empty.`;
  if (file.size > MAX_INPUT_BYTES) return `"${file.name}" is larger than 40 MB. Use a smaller image.`;
  return null;
}

interface Decoded {
  source: CanvasImageSource;
  width: number;
  height: number;
  close: () => void;
}

async function decode(blob: Blob): Promise<Decoded> {
  if (typeof createImageBitmap === 'function') {
    try {
      const bitmap = await createImageBitmap(blob, { imageOrientation: 'from-image' });
      return { source: bitmap, width: bitmap.width, height: bitmap.height, close: () => bitmap.close() };
    } catch {
      // Fall back to an <img> element below.
    }
  }
  const url = URL.createObjectURL(blob);
  try {
    const img = new Image();
    img.decoding = 'async';
    img.src = url;
    await img.decode();
    return { source: img, width: img.naturalWidth, height: img.naturalHeight, close: () => undefined };
  } catch {
    throw new UserFacingError('This image could not be read. It may be damaged or in an unsupported format.');
  } finally {
    URL.revokeObjectURL(url);
  }
}

function canvasToBlob(canvas: HTMLCanvasElement, type: string, quality: number): Promise<Blob | null> {
  return new Promise((resolve) => canvas.toBlob(resolve, type, quality));
}

export interface ProcessedImage {
  blob: Blob;
  mimeType: string;
  width: number;
  height: number;
}

/** Resizes very large images and re-encodes them compactly (WebP, falling back to JPEG). */
export async function processCoverImage(file: Blob): Promise<ProcessedImage> {
  const decoded = await decode(file);
  try {
    const scale = Math.min(1, COVER_MAX_EDGE / Math.max(decoded.width, decoded.height));
    const width = Math.max(1, Math.round(decoded.width * scale));
    const height = Math.max(1, Math.round(decoded.height * scale));
    const canvas = document.createElement('canvas');
    canvas.width = width;
    canvas.height = height;
    const ctx = canvas.getContext('2d');
    if (!ctx) throw new UserFacingError('Your browser could not process this image.');
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(decoded.source, 0, 0, width, height);

    let blob = await canvasToBlob(canvas, 'image/webp', 0.82);
    // Some browsers (older Safari) silently return PNG for WebP requests.
    if (!blob || blob.type !== 'image/webp') blob = await canvasToBlob(canvas, 'image/jpeg', 0.85);
    if (!blob) throw new UserFacingError('Your browser could not compress this image.');
    canvas.width = 0;
    canvas.height = 0;
    return { blob, mimeType: blob.type, width, height };
  } finally {
    decoded.close();
  }
}

export async function hashBytes(bytes: ArrayBuffer | Uint8Array): Promise<string> {
  const digest = await crypto.subtle.digest('SHA-256', bytes as ArrayBuffer);
  return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, '0')).join('');
}
