/**
 * sessionChannel.ts — Cross-window coordination for one CoolSolve session
 * (`BroadcastChannel('coolsolve-<sessionId>')`) and pop-up window management
 * (docs/plans/dashboards.md §9.4).
 *
 * Only GUI pages (editor windows and popped-out DashboardWindow pages) join
 * this channel; sandboxed dashboard iframes have opaque origins and cannot.
 */

import { getTabSessionId } from '../api/session';
import type { DashboardInfo } from '../api/types';

export interface HostStatusPayload {
  state: 'solved' | 'failed' | 'solving' | 'stale' | 'unsolved';
  message: string;
  canTryHarder: boolean;
  actions: {
    solve: boolean;
    'update-guesses': boolean;
    stop: boolean;
    'reset-inputs': boolean;
  };
  editor: 'open' | 'closed';
}

export type SessionChannelMessage =
  | { type: 'who-owns'; from: string }
  /** `takeover`: claimed because the owner has gone, not by a new or focused window. */
  | { type: 'owner'; from: string; takeover?: boolean }
  | { type: 'owner-gone'; from: string }
  | { type: 'action'; id: string; from: string; dashboard: string; action: string }
  | { type: 'set-input'; id: string; from: string; dashboard: string; values: Record<string, number | string> }
  | { type: 'ack'; id: string; from: string }
  | { type: 'status'; from: string; status: HostStatusPayload }
  | { type: 'solved'; from: string }
  | { type: 'code-changed'; from: string }
  | { type: 'model-changed'; from: string }
  | { type: 'popup-opened'; from: string; dashboard: string }
  | { type: 'popup-closed'; from: string; dashboard: string }
  | { type: 'show-in-main'; from: string; dashboard: string };

const OPENER_KEY = 'coolsolve_dashboard_opener';
const OPENER_MAX_AGE_MS = 60_000;

/** Unique identifier for this browser window instance. */
export const WINDOW_ID: string = (() => {
  const bytes = crypto.getRandomValues(new Uint8Array(8));
  return Array.from(bytes, (b) => b.toString(16).padStart(2, '0')).join('');
})();

/** Active pop-up Window references opened by this window (name -> Window). */
const popupWindows = new Map<string, Window>();

let activeChannel: BroadcastChannel | null = null;
let activeChannelSession = '';

/** Open or reuse the BroadcastChannel for `sessionId`. */
export function getSessionChannel(sessionId: string): BroadcastChannel | null {
  if (!sessionId || typeof BroadcastChannel === 'undefined') return null;
  if (activeChannel && activeChannelSession === sessionId) return activeChannel;
  if (activeChannel) {
    try { activeChannel.close(); } catch { /* ignore */ }
  }
  activeChannel = new BroadcastChannel(`coolsolve-${sessionId}`);
  activeChannelSession = sessionId;
  return activeChannel;
}

/** Broadcast a message on the current session's channel (if open). */
export function broadcastSessionMessage(sessionId: string, msg: SessionChannelMessage): void {
  const ch = getSessionChannel(sessionId);
  if (!ch) return;
  try {
    ch.postMessage(msg);
  } catch {
    // Channel closed or unavailable
  }
}

/** Parse `window-size` ("1100x750") or compute a sensible pop-up size from the stage. */
export function computePopupDimensions(info: DashboardInfo): { width: number; height: number } {
  const m = info.windowSize?.match(/^(\d+)\s*[xX×]\s*(\d+)$/);
  if (m) {
    return {
      width: Math.max(420, Math.min(1800, parseInt(m[1], 10))),
      height: Math.max(360, Math.min(1200, parseInt(m[2], 10))),
    };
  }
  if (info.stageWidth > 0 && info.stageHeight > 0) {
    return {
      width: Math.max(640, Math.min(1440, info.stageWidth + 140)),
      height: Math.max(480, Math.min(960, info.stageHeight + 180)),
    };
  }
  return { width: 1100, height: 750 };
}

/**
 * Open (or focus) a dashboard in a pop-up window of its own.
 * Must be called from a click / user gesture so browsers do not block it.
 * Returns the Window reference, or null if blocked.
 */
export function openDashboardPopup(info: DashboardInfo, sessionId: string): Window | null {
  const existing = popupWindows.get(info.name);
  if (existing && !existing.closed) {
    existing.focus();
    return existing;
  }

  try {
    localStorage.setItem(
      OPENER_KEY,
      JSON.stringify({
        name: info.name,
        sessionId,
        tabSessionId: getTabSessionId(),
        time: Date.now(),
      }),
    );
  } catch {
    // Storage blocked: pop-up uses cookie session
  }

  const { width, height } = computePopupDimensions(info);
  const winName = `coolsolve-${sessionId || 'default'}-${info.name}`;
  const url = `/?dashboard=${encodeURIComponent(info.name)}`;
  const win = window.open(url, winName, `popup,width=${width},height=${height}`);
  if (win) {
    popupWindows.set(info.name, win);
    win.focus();
  }
  return win;
}

/** Bring an existing popped-out dashboard window to the front (returns false if closed). */
export function focusDashboardPopup(name: string): boolean {
  const win = popupWindows.get(name);
  if (win && !win.closed) {
    win.focus();
    return true;
  }
  popupWindows.delete(name);
  return false;
}

/** Close a popped-out dashboard window if open. */
export function closeDashboardPopup(name: string): void {
  const win = popupWindows.get(name);
  if (win && !win.closed) {
    try { win.close(); } catch { /* ignore */ }
  }
  popupWindows.delete(name);
}

/** Read and consume the session handoff note left by `openDashboardPopup()`. */
export function takeDashboardOpener(name: string): { sessionId: string; tabSessionId: string | null } | null {
  try {
    const raw = localStorage.getItem(OPENER_KEY);
    if (!raw) return null;
    const note = JSON.parse(raw);
    if (note && note.name === name && Date.now() - note.time < OPENER_MAX_AGE_MS) {
      localStorage.removeItem(OPENER_KEY);
      return {
        sessionId: typeof note.sessionId === 'string' ? note.sessionId : '',
        tabSessionId: typeof note.tabSessionId === 'string' ? note.tabSessionId : null,
      };
    }
  } catch {
    // Ignore storage errors
  }
  return null;
}

/** Generate a short unique message id for `action` / `set-input` acknowledgements. */
export function nextMessageId(): string {
  return `${WINDOW_ID}-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 6)}`;
}
