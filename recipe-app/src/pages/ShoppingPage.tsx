import { useLiveQuery } from 'dexie-react-hooks';
import { useState } from 'react';
import { Check, ClipboardCopy, ListRestart, MoreHorizontal, Pencil, Plus, Share2, ShoppingBasket, Trash2, UserPen, X } from 'lucide-react';
import { db } from '../db/db';
import {
  addManualShoppingItem,
  clearCheckedShoppingItems,
  clearShoppingList,
  removeShoppingGroup,
  removeShoppingItem,
  uncheckAllShoppingItems,
  updateShoppingItem,
} from '../db/repo';
import { Dialog } from '../components/Dialog';
import { useFeedback } from '../components/feedback';
import { Button, EmptyState, IconButton, PageHeader, cx } from '../components/ui';
import { toUserMessage } from '../lib/errors';
import { Link } from '../lib/router';
import { formatShoppingListText } from '../lib/shoppingList';
import type { ShoppingGroup, ShoppingItem } from '../types';

function ItemRow({ item }: { item: ShoppingItem }) {
  const [editing, setEditing] = useState(false);
  const [text, setText] = useState(item.text);
  const { toast } = useFeedback();
  const fail = (err: unknown) => toast(toUserMessage(err), 'error');

  if (editing) {
    return (
      <li className="py-1.5">
        <form
          className="flex items-center gap-2"
          onSubmit={(e) => {
            e.preventDefault();
            if (!text.trim()) return;
            updateShoppingItem(item.id, { text: text.trim() })
              .then(() => setEditing(false))
              .catch(fail);
          }}
        >
          <input className="field h-10 flex-1" value={text} autoFocus aria-label="Item text" onChange={(e) => setText(e.target.value)} />
          <IconButton label="Save item" size="sm" variant="primary" type="submit">
            <Check className="size-4" />
          </IconButton>
          <IconButton
            label="Cancel editing"
            size="sm"
            onClick={() => {
              setText(item.text);
              setEditing(false);
            }}
          >
            <X className="size-4" />
          </IconButton>
        </form>
      </li>
    );
  }

  return (
    <li className="group flex items-center gap-1">
      <label className="flex min-h-12 flex-1 cursor-pointer items-center gap-3 py-1.5">
        <input
          type="checkbox"
          className="peer sr-only"
          checked={item.checked}
          onChange={() => void updateShoppingItem(item.id, { checked: !item.checked }).catch(fail)}
        />
        <span
          aria-hidden
          className={cx(
            'flex size-6 shrink-0 items-center justify-center rounded-md border-2 transition-colors peer-focus-visible:outline-2 peer-focus-visible:outline-offset-2 peer-focus-visible:outline-accent',
            item.checked ? 'border-accent bg-accent text-accent-ink' : 'border-line',
          )}
        >
          {item.checked && <Check className="size-4" strokeWidth={3} />}
        </span>
        <span className={cx('text-[16px] leading-snug', item.checked && 'text-ink-3 line-through decoration-ink-3/60')}>{item.text}</span>
      </label>
      <IconButton label={`Edit ${item.text}`} size="sm" className="opacity-70 group-hover:opacity-100" onClick={() => setEditing(true)}>
        <Pencil className="size-4" />
      </IconButton>
      <IconButton label={`Remove ${item.text}`} size="sm" className="opacity-70 group-hover:opacity-100" onClick={() => void removeShoppingItem(item.id).catch(fail)}>
        <X className="size-4" />
      </IconButton>
    </li>
  );
}

function GroupCard({ group, items }: { group: ShoppingGroup; items: ShoppingItem[] }) {
  const { toast, confirm } = useFeedback();
  const done = items.filter((i) => i.checked).length;
  return (
    <section className={cx('card px-4 pt-3 pb-2', group.manual && 'border-dashed')} aria-label={group.title}>
      <div className="flex items-start gap-2">
        <div className="min-w-0 flex-1">
          <h2 className="flex items-center gap-2 text-[16px] font-semibold">
            {group.manual && <UserPen className="size-4 text-accent" aria-hidden />}
            {group.recipeId && !group.manual ? (
              <Link to={`/recipe/${group.recipeId}`} className="truncate hover:underline">
                {group.title}
              </Link>
            ) : (
              <span className="truncate">{group.title}</span>
            )}
          </h2>
          <p className="text-[13px] text-ink-3">
            {group.manual ? 'Added by you' : group.subtitle ?? 'From recipe'} · {done}/{items.length}
          </p>
        </div>
        <IconButton
          label={`Remove ${group.title} from the list`}
          size="sm"
          onClick={async () => {
            const ok = await confirm({
              title: 'Remove group?',
              message: `All ${items.length} items of “${group.title}” will be removed from the shopping list.`,
              confirmLabel: 'Remove',
              danger: true,
            });
            if (ok) await removeShoppingGroup(group.id).catch((err: unknown) => toast(toUserMessage(err), 'error'));
          }}
        >
          <Trash2 className="size-4" />
        </IconButton>
      </div>
      <ul className="mt-1 divide-y divide-line/60">
        {items.map((item) => (
          <ItemRow key={item.id} item={item} />
        ))}
      </ul>
    </section>
  );
}

export function ShoppingPage() {
  const groups = useLiveQuery(() => db.shoppingGroups.toArray(), []);
  const items = useLiveQuery(() => db.shoppingItems.toArray(), []);
  const [newItem, setNewItem] = useState('');
  const [menuOpen, setMenuOpen] = useState(false);
  const { toast, confirm } = useFeedback();

  if (!groups || !items) return null;
  const sortedGroups = [...groups].sort((a, b) => a.order - b.order || a.createdAt - b.createdAt);
  const checkedCount = items.filter((i) => i.checked).length;
  const text = formatShoppingListText(sortedGroups, items, false);
  const canShare = typeof navigator.share === 'function';

  const copy = async () => {
    setMenuOpen(false);
    try {
      await navigator.clipboard.writeText(text);
      toast('Shopping list copied');
    } catch {
      toast('Copying is not allowed in this browser. Use Share instead.', 'error');
    }
  };

  const share = async () => {
    setMenuOpen(false);
    try {
      await navigator.share({ title: 'Shopping list', text });
    } catch (err) {
      if (!(err instanceof DOMException && err.name === 'AbortError')) toast('The list could not be shared.', 'error');
    }
  };

  const add = () => {
    const value = newItem.trim();
    if (!value) return;
    addManualShoppingItem(value)
      .then(() => setNewItem(''))
      .catch((err: unknown) => toast(toUserMessage(err), 'error'));
  };

  return (
    <div>
      <PageHeader
        title="Shopping list"
        subtitle={items.length ? `${items.length - checkedCount} to buy · ${checkedCount} done` : undefined}
        actions={
          items.length > 0 && (
            <>
              {canShare && (
                <IconButton label="Share list" onClick={() => void share()}>
                  <Share2 className="size-5" />
                </IconButton>
              )}
              <IconButton label="List actions" onClick={() => setMenuOpen(true)}>
                <MoreHorizontal className="size-5" />
              </IconButton>
            </>
          )
        }
      />

      <form
        className="mb-5 flex gap-2"
        onSubmit={(e) => {
          e.preventDefault();
          add();
        }}
      >
        <input className="field h-12" placeholder="Add an item, e.g. coffee" aria-label="New shopping item" value={newItem} onChange={(e) => setNewItem(e.target.value)} />
        <Button type="submit" variant="primary" size="lg" icon={<Plus className="size-5" />} disabled={!newItem.trim()}>
          Add
        </Button>
      </form>

      {items.length === 0 ? (
        <EmptyState icon={<ShoppingBasket className="size-7" />} title="Your shopping list is empty">
          Add items above, use “Shopping list” on a recipe, or generate a list from the week planner.
        </EmptyState>
      ) : (
        <div className="space-y-3">
          {sortedGroups.map((g) => {
            const groupItems = items.filter((i) => i.groupId === g.id).sort((a, b) => a.order - b.order);
            if (!groupItems.length) return null;
            return <GroupCard key={g.id} group={g} items={groupItems} />;
          })}
        </div>
      )}

      <Dialog open={menuOpen} onClose={() => setMenuOpen(false)} title="Shopping list">
        <div className="-mx-2 flex flex-col pb-2">
          <button type="button" className="flex h-12 items-center gap-3 rounded-xl px-3 text-left text-[16px] hover:bg-surface-2" onClick={() => void copy()}>
            <ClipboardCopy className="size-5 text-ink-3" aria-hidden /> Copy as text
          </button>
          {canShare && (
            <button type="button" className="flex h-12 items-center gap-3 rounded-xl px-3 text-left text-[16px] hover:bg-surface-2" onClick={() => void share()}>
              <Share2 className="size-5 text-ink-3" aria-hidden /> Share
            </button>
          )}
          <button
            type="button"
            disabled={checkedCount === 0}
            className="flex h-12 items-center gap-3 rounded-xl px-3 text-left text-[16px] hover:bg-surface-2 disabled:opacity-40"
            onClick={() => {
              setMenuOpen(false);
              clearCheckedShoppingItems()
                .then((n) => toast(`${n} completed item${n === 1 ? '' : 's'} cleared`))
                .catch((err: unknown) => toast(toUserMessage(err), 'error'));
            }}
          >
            <Check className="size-5 text-ink-3" aria-hidden /> Clear completed items
          </button>
          <button
            type="button"
            disabled={checkedCount === 0}
            className="flex h-12 items-center gap-3 rounded-xl px-3 text-left text-[16px] hover:bg-surface-2 disabled:opacity-40"
            onClick={() => {
              setMenuOpen(false);
              uncheckAllShoppingItems().catch((err: unknown) => toast(toUserMessage(err), 'error'));
            }}
          >
            <ListRestart className="size-5 text-ink-3" aria-hidden /> Uncheck all
          </button>
          <button
            type="button"
            className="flex h-12 items-center gap-3 rounded-xl px-3 text-left text-[16px] text-danger hover:bg-danger-soft"
            onClick={async () => {
              setMenuOpen(false);
              const ok = await confirm({ title: 'Clear shopping list?', message: 'All items will be removed. Your recipes are not affected.', confirmLabel: 'Clear list', danger: true });
              if (ok) await clearShoppingList().catch((err: unknown) => toast(toUserMessage(err), 'error'));
            }}
          >
            <Trash2 className="size-5" aria-hidden /> Clear entire list
          </button>
        </div>
      </Dialog>
    </div>
  );
}
