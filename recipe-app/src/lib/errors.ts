/** Maps technical errors to clear, actionable messages for users. */
export class UserFacingError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'UserFacingError';
  }
}

function errorName(err: unknown): string {
  if (err && typeof err === 'object') {
    const e = err as { name?: unknown; inner?: unknown };
    if (e.name === 'QuotaExceededError') return 'QuotaExceededError';
    if (e.inner && typeof e.inner === 'object' && (e.inner as { name?: unknown }).name === 'QuotaExceededError') {
      return 'QuotaExceededError';
    }
    if (typeof e.name === 'string') return e.name;
  }
  return '';
}

export function isQuotaError(err: unknown): boolean {
  return errorName(err) === 'QuotaExceededError';
}

export function toUserMessage(err: unknown, fallback = 'Something went wrong. Your input has been kept, please try again.'): string {
  if (err instanceof UserFacingError) return err.message;
  const name = errorName(err);
  if (name === 'QuotaExceededError') {
    return 'Your device is out of storage space for this app. Free up space (for example by removing large cover images or unused recipes), export a backup, and try again. Nothing was deleted.';
  }
  if (name === 'DatabaseClosedError' || name === 'OpenFailedError' || name === 'InvalidStateError') {
    return 'The recipe database could not be opened. Close other tabs with this app, then reload. In private browsing mode, storage may be unavailable.';
  }
  if (name === 'VersionError') {
    return 'This page is older than the data stored on this device. Reload the page to update the app.';
  }
  if (name === 'AbortError') return 'The operation was cancelled.';
  if (name === 'NotAllowedError') return 'Permission was denied by the browser.';
  return fallback;
}
