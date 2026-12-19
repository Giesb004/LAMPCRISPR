import { useEffect, useRef, type ReactNode } from 'react';
import { X } from 'lucide-react';
import { IconButton, cx } from './ui';

/**
 * Accessible modal based on the native <dialog> element (focus trapping,
 * Escape to close). Renders as a bottom sheet on phones.
 */
export function Dialog({
  open,
  onClose,
  title,
  children,
  footer,
  size = 'md',
}: {
  open: boolean;
  onClose: () => void;
  title: string;
  children: ReactNode;
  footer?: ReactNode;
  size?: 'md' | 'lg';
}) {
  const ref = useRef<HTMLDialogElement>(null);

  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    if (open && !el.open) el.showModal();
    if (!open && el.open) el.close();
  }, [open]);

  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    const onCancel = (e: Event) => {
      e.preventDefault();
      onClose();
    };
    el.addEventListener('cancel', onCancel);
    return () => el.removeEventListener('cancel', onCancel);
  }, [onClose]);

  return (
    <dialog
      ref={ref}
      aria-label={title}
      onClick={(e) => {
        if (e.target === ref.current) onClose();
      }}
      className={cx(
        'm-0 mt-auto max-h-[92dvh] w-full max-w-none overflow-hidden rounded-t-3xl border border-line bg-surface p-0 text-ink shadow-2xl open:flex open:animate-slide-up open:flex-col',
        'md:m-auto md:rounded-3xl',
        size === 'md' ? 'md:max-w-lg' : 'md:max-w-2xl',
      )}
    >
      {open && (
        <>
          <div className="flex items-center gap-2 px-5 pt-4 pb-2">
            <h2 className="flex-1 font-serif text-[20px] font-semibold">{title}</h2>
            <IconButton label="Close" onClick={onClose} size="sm">
              <X className="size-5" />
            </IconButton>
          </div>
          <div className="min-h-0 flex-1 overflow-y-auto px-5 pb-4">{children}</div>
          {footer && (
            <div className="flex flex-wrap justify-end gap-2 border-t border-line px-5 pt-3 pb-[max(env(safe-area-inset-bottom),0.75rem)]">{footer}</div>
          )}
        </>
      )}
    </dialog>
  );
}
