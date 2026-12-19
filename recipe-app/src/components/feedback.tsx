import { createContext, useCallback, useContext, useMemo, useRef, useState, type ReactNode } from 'react';
import { CheckCircle2, AlertCircle, Info } from 'lucide-react';
import { Dialog } from './Dialog';
import { Button, cx } from './ui';

type ToastTone = 'success' | 'error' | 'info';
interface Toast {
  id: number;
  message: string;
  tone: ToastTone;
  action?: { label: string; onClick: () => void };
}

interface ConfirmOptions {
  title: string;
  message: ReactNode;
  confirmLabel?: string;
  cancelLabel?: string;
  danger?: boolean;
  /** Text the user must type to enable the confirm button. */
  requireText?: string;
}

interface FeedbackApi {
  toast: (message: string, tone?: ToastTone, action?: Toast['action']) => void;
  confirm: (options: ConfirmOptions) => Promise<boolean>;
}

const FeedbackContext = createContext<FeedbackApi | null>(null);

export function useFeedback(): FeedbackApi {
  const ctx = useContext(FeedbackContext);
  if (!ctx) throw new Error('useFeedback must be used inside FeedbackProvider');
  return ctx;
}

export function FeedbackProvider({ children }: { children: ReactNode }) {
  const [toasts, setToasts] = useState<Toast[]>([]);
  const [confirmState, setConfirmState] = useState<ConfirmOptions | null>(null);
  const [typed, setTyped] = useState('');
  const resolver = useRef<((value: boolean) => void) | null>(null);
  const nextId = useRef(1);

  const toast = useCallback<FeedbackApi['toast']>((message, tone = 'success', action) => {
    const id = nextId.current++;
    setToasts((t) => [...t.slice(-2), { id, message, tone, action }]);
    window.setTimeout(() => setToasts((t) => t.filter((x) => x.id !== id)), tone === 'error' ? 7000 : 4000);
  }, []);

  const confirm = useCallback<FeedbackApi['confirm']>((options) => {
    setTyped('');
    setConfirmState(options);
    return new Promise<boolean>((resolve) => {
      resolver.current = resolve;
    });
  }, []);

  const close = (value: boolean) => {
    resolver.current?.(value);
    resolver.current = null;
    setConfirmState(null);
  };

  const api = useMemo(() => ({ toast, confirm }), [toast, confirm]);
  const blocked = Boolean(confirmState?.requireText && typed.trim() !== confirmState.requireText);

  return (
    <FeedbackContext.Provider value={api}>
      {children}
      <Dialog
        open={confirmState !== null}
        onClose={() => close(false)}
        title={confirmState?.title ?? ''}
        footer={
          <>
            <Button variant="ghost" onClick={() => close(false)}>
              {confirmState?.cancelLabel ?? 'Cancel'}
            </Button>
            <Button variant={confirmState?.danger ? 'danger' : 'primary'} disabled={blocked} onClick={() => close(true)}>
              {confirmState?.confirmLabel ?? 'Confirm'}
            </Button>
          </>
        }
      >
        <div className="text-[15px] leading-relaxed text-ink-2">{confirmState?.message}</div>
        {confirmState?.requireText && (
          <label className="mt-4 block">
            <span className="label">
              Type <strong className="text-ink">{confirmState.requireText}</strong> to confirm
            </span>
            <input className="field" value={typed} onChange={(e) => setTyped(e.target.value)} autoComplete="off" autoCapitalize="characters" />
          </label>
        )}
      </Dialog>
      <div aria-live="polite" className="pointer-events-none fixed inset-x-0 bottom-[calc(5.5rem+env(safe-area-inset-bottom))] z-50 flex flex-col items-center gap-2 px-4 md:bottom-6">
        {toasts.map((t) => (
          <div
            key={t.id}
            role={t.tone === 'error' ? 'alert' : 'status'}
            className={cx(
              'pointer-events-auto flex max-w-md animate-slide-up items-center gap-3 rounded-2xl px-4 py-3 text-[14px] shadow-lg',
              'bg-ink text-canvas',
            )}
          >
            {t.tone === 'success' && <CheckCircle2 className="size-5 shrink-0 text-accent-soft" aria-hidden />}
            {t.tone === 'error' && <AlertCircle className="size-5 shrink-0 text-danger-soft" aria-hidden />}
            {t.tone === 'info' && <Info className="size-5 shrink-0" aria-hidden />}
            <span className="flex-1">{t.message}</span>
            {t.action && (
              <button
                type="button"
                className="font-semibold underline-offset-2 hover:underline"
                onClick={() => {
                  t.action?.onClick();
                  setToasts((all) => all.filter((x) => x.id !== t.id));
                }}
              >
                {t.action.label}
              </button>
            )}
          </div>
        ))}
      </div>
    </FeedbackContext.Provider>
  );
}
