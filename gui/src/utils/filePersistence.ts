/**
 * filePersistence.ts — Browser File System Access API helpers for CoolSolve's .zip model bundles.
 *
 * Provides strictly typed wrappers around `showSaveFilePicker`, `showOpenFilePicker`,
 * permission checks, and `FileSystemWritableFileStream` writes, with feature-detection
 * helpers so callers can gracefully fall back to Blob downloads / `<input type="file">`.
 */

/** Permission mode accepted by File System Access handle permission checks. */
export type FileSystemPermissionMode = 'read' | 'readwrite';

/** Permission state returned by `queryPermission` / `requestPermission`. */
export type FileSystemPermissionState = 'granted' | 'denied' | 'prompt';

/** MIME-to-extensions filter entry for native file pickers. */
export interface FilePickerAcceptType {
  description?: string;
  accept: Record<string, string[]>;
}

/** Options subset accepted by `window.showSaveFilePicker`. */
export interface SaveFilePickerOptions {
  excludeAcceptAllOption?: boolean;
  id?: string;
  suggestedName?: string;
  types?: FilePickerAcceptType[];
}

/** Options subset accepted by `window.showOpenFilePicker`. */
export interface OpenFilePickerOptions {
  excludeAcceptAllOption?: boolean;
  id?: string;
  multiple?: boolean;
  types?: FilePickerAcceptType[];
}

/**
 * `FileSystemFileHandle` extended with the optional permission APIs exposed by Chromium
 * (not yet included in TypeScript's default `lib.dom.d.ts`).
 */
export interface WritableFileHandle extends FileSystemFileHandle {
  queryPermission?: (descriptor?: { mode?: FileSystemPermissionMode }) => Promise<FileSystemPermissionState>;
  requestPermission?: (descriptor?: { mode?: FileSystemPermissionMode }) => Promise<FileSystemPermissionState>;
}

interface FileSystemPickerWindow extends Window {
  showSaveFilePicker?: (options?: SaveFilePickerOptions) => Promise<WritableFileHandle>;
  showOpenFilePicker?: (options?: OpenFilePickerOptions) => Promise<WritableFileHandle[]>;
}

const COOLSOLVE_BUNDLE_TYPES: FilePickerAcceptType[] = [
  {
    description: 'CoolSolve Model Bundle (.zip)',
    accept: { 'application/zip': ['.zip'] },
  },
];

function getPickerWindow(): FileSystemPickerWindow {
  return window as FileSystemPickerWindow;
}

/** True when the browser exposes `window.showSaveFilePicker` (Chromium in a secure context). */
export function isSaveFilePickerSupported(): boolean {
  return typeof window !== 'undefined' && typeof getPickerWindow().showSaveFilePicker === 'function';
}

/** True when the browser exposes `window.showOpenFilePicker` (Chromium in a secure context). */
export function isOpenFilePickerSupported(): boolean {
  return typeof window !== 'undefined' && typeof getPickerWindow().showOpenFilePicker === 'function';
}

/** True when an error indicates the user dismissed a native file picker dialog. */
export function isAbortError(err: unknown): boolean {
  return err instanceof DOMException && err.name === 'AbortError';
}

/** True when a picker was blocked by browser security policy (e.g., cross-origin iframe). */
export function isSecurityError(err: unknown): boolean {
  return err instanceof DOMException && err.name === 'SecurityError';
}

/** Remove a trailing `.zip` extension (case-insensitive) and trim whitespace. */
export function stripZipExtension(filename: string): string {
  return filename.replace(/\.zip$/i, '').trim();
}

/** Build the default `.zip` filename for a given model name. */
export function buildBundleFilename(modelName: string): string {
  const stem = stripZipExtension(modelName) || 'model';
  return `${stem}.zip`;
}

/**
 * Open the native OS "Save As" dialog for a CoolSolve `.zip` bundle.
 * Returns `null` if the user cancels the dialog.
 */
export async function pickSaveFile(suggestedName: string): Promise<WritableFileHandle | null> {
  const picker = getPickerWindow().showSaveFilePicker;
  if (typeof picker !== 'function') {
    throw new Error('File System Access API is not supported in this browser');
  }
  try {
    return await picker({
      id: 'coolsolve-bundle',
      suggestedName,
      types: COOLSOLVE_BUNDLE_TYPES,
    });
  } catch (err: unknown) {
    if (isAbortError(err)) return null;
    throw err;
  }
}

/**
 * Open the native OS "Open File" dialog for a CoolSolve `.zip` bundle.
 * Returns `{ file, handle }` or `null` if the user cancels.
 */
export async function pickOpenFile(): Promise<{ file: File; handle: WritableFileHandle } | null> {
  const picker = getPickerWindow().showOpenFilePicker;
  if (typeof picker !== 'function') {
    throw new Error('File System Access API is not supported in this browser');
  }
  try {
    const handles = await picker({
      id: 'coolsolve-bundle',
      multiple: false,
      types: COOLSOLVE_BUNDLE_TYPES,
    });
    const handle = handles[0];
    if (!handle) return null;
    const file = await handle.getFile();
    return { file, handle };
  } catch (err: unknown) {
    if (isAbortError(err)) return null;
    throw err;
  }
}

/**
 * Verify (and if necessary request) readwrite permission on an existing file handle.
 * Must be called while transient user activation is still active (e.g., before async API calls).
 */
export async function ensureWritePermission(handle: WritableFileHandle): Promise<boolean> {
  const descriptor = { mode: 'readwrite' as const };
  if (typeof handle.queryPermission === 'function') {
    const current = await handle.queryPermission(descriptor);
    if (current === 'granted') return true;
    if (typeof handle.requestPermission === 'function') {
      const requested = await handle.requestPermission(descriptor);
      return requested === 'granted';
    }
    return false;
  }
  return true;
}

/** Write `blob` directly to `handle`, overwriting the target file on disk. */
export async function writeBlobToHandle(handle: WritableFileHandle, blob: Blob): Promise<void> {
  const writable = await handle.createWritable();
  try {
    await writable.write(blob);
    await writable.close();
  } catch (err) {
    await writable.abort().catch(() => {});
    throw err;
  }
}
