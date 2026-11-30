/**
 * useFilePersistence.ts — Desktop-style Save, Save As, and Open workflow for CoolSolve.
 *
 * Uses the browser File System Access API (`showSaveFilePicker`, `showOpenFilePicker`,
 * `createWritable`) to support persistent target files with silent subsequent overwrites,
 * with a clean Blob download / `<input type="file">` fallback for browsers that don't
 * support it (e.g., Firefox or non-secure HTTP contexts).
 */

import { useState, useCallback, useEffect, useRef } from 'react';
import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { downloadBlob } from '../utils/download';
import { flushDiagramsPut } from '../utils/diagrams';
import { toErrMsg } from '../utils/errors';
import { showSessionModel } from '../utils/sessionModel';
import {
  buildBundleFilename,
  ensureWritePermission,
  isOpenFilePickerSupported,
  isSaveFilePickerSupported,
  isSecurityError,
  pickOpenFile,
  pickSaveFile,
  stripZipExtension,
  writeBlobToHandle,
  type WritableFileHandle,
} from '../utils/filePersistence';

/** Transient save lifecycle status used for button/badge feedback. */
export type SaveStatus = 'idle' | 'saving' | 'saved';

const SAVED_BADGE_DURATION_MS = 2200;

/** Actions and status exposed by {@link useFilePersistence}. */
export interface FilePersistenceState {
  handleSave: () => Promise<void>;
  handleSaveAs: () => Promise<void>;
  handleOpen: () => Promise<void>;
  saveStatus: SaveStatus;
  /** True right after a save succeeded while the model remains unmodified. */
  recentlySaved: boolean;
  /** Active target filename on disk (e.g. `cycle.zip`) when backed by a file handle. */
  activeFileName: string | null;
  /** True when the browser supports native Save/Save As file pickers. */
  supportsFilePicker: boolean;
}

/**
 * Manages desktop-style Save, Save As, and Open actions for CoolSolve's `.zip` bundles,
 * persisting the active `FileSystemFileHandle` in `useModelStore` and syncing dirty state.
 */
export function useFilePersistence(): FilePersistenceState {
  const fileHandle = useModelStore((s) => s.fileHandle);
  const dirty = useModelStore((s) => s.dirty);
  const setFileHandle = useModelStore((s) => s.setFileHandle);
  const setDirty = useModelStore((s) => s.setDirty);
  const setModelName = useModelStore((s) => s.setModelName);
  const setCanGoBack = useModelStore((s) => s.setCanGoBack);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);

  const [saveStatus, setSaveStatus] = useState<SaveStatus>('idle');
  const savingRef = useRef(false);
  const savedTimerRef = useRef<ReturnType<typeof setTimeout> | undefined>(undefined);

  useEffect(() => {
    return () => {
      if (savedTimerRef.current !== undefined) clearTimeout(savedTimerRef.current);
    };
  }, []);

  const flashSavedIndicator = useCallback(() => {
    setSaveStatus('saved');
    if (savedTimerRef.current !== undefined) clearTimeout(savedTimerRef.current);
    savedTimerRef.current = setTimeout(() => {
      setSaveStatus('idle');
      savedTimerRef.current = undefined;
    }, SAVED_BADGE_DURATION_MS);
  }, []);

  /** Sync editor state to the backend session and fetch the resulting ZIP bundle Blob. */
  const syncAndFetchBundle = useCallback(async (targetStem: string): Promise<{ blob: Blob; fileList: string[] }> => {
    const state = useModelStore.getState();

    await api.putEescode(state.eescode);
    if (state.initials) await api.putInitials(state.initials);
    await flushDiagramsPut();

    const effectiveStem = targetStem || state.modelName || 'model';
    if (effectiveStem !== state.modelName) {
      setModelName(effectiveStem);
      await api.setModelName(effectiveStem);
    }

    const fileList: string[] = [`${effectiveStem}.eescode`];
    if (state.initials) fileList.push(`${effectiveStem}.initials`);
    if (state.sol) fileList.push(`${effectiveStem}.sol`);
    if (state.conf) fileList.push('coolsolve.conf');
    try {
      const debugRes = await api.getDebugFiles();
      if (debugRes.files.length > 0) fileList.push('debug_output/');
    } catch {
      // No debug files present
    }

    const blob = await api.getBundleBlob();
    return { blob, fileList };
  }, [setModelName]);

  /** Upload a chosen `.zip` File to the backend and optionally attach its FileSystemFileHandle. */
  const uploadZipFile = useCallback(async (file: File, handle: WritableFileHandle | null) => {
    const formData = new FormData();
    formData.append('file', file);
    try {
      await flushDiagramsPut();
      const res = await api.uploadFiles(formData);
      if (res.success) {
        // showSessionModel() calls loadFile(), which resets fileHandle and dirty=false
        await showSessionModel();
        if (handle) setFileHandle(handle);
        setCanGoBack(true);
        addConsoleLine(`>>> Opened: ${file.name} (${res.files.join(', ')})`);
        if (res.mainFile && res.files.filter((f) => f.endsWith('.eescode')).length > 1) {
          addConsoleLine(`>>> Model: ${res.mainFile} (the other .eescode files can be included with $INCLUDE)`);
        }
      }
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR: ${toErrMsg(err)}`);
    }
  }, [addConsoleLine, setCanGoBack, setFileHandle]);

  /** Fallback `<input type="file">` picker for browsers without `showOpenFilePicker`. */
  const openWithFallbackInput = useCallback(() => {
    const input = document.createElement('input');
    input.type = 'file';
    input.accept = '.zip';
    input.onchange = async (e) => {
      const files = (e.target as HTMLInputElement).files;
      if (!files || files.length === 0) return;
      await uploadZipFile(files[0], null);
    };
    input.click();
  }, [uploadZipFile]);

  /**
   * Mark the model saved as its content is read for the bundle, so that an edit made while the
   * save runs marks it unsaved again. Returns the previous mark, restored if the save fails.
   */
  const beginSave = useCallback((): boolean => {
    const wasDirty = useModelStore.getState().dirty;
    setDirty(false);
    setSaveStatus('saving');
    return wasDirty;
  }, [setDirty]);

  /**
   * Core save routine.
   * - `forcePicker = false` ("Save"): overwrites active `fileHandle` silently if present;
   *   otherwise opens the native Save picker (or falls back to Blob download).
   * - `forcePicker = true` ("Save As"): always opens the native Save picker (or prompts for
   *   a new name in fallback browsers) and updates the stored `fileHandle`.
   */
  const performSave = useCallback(async (forcePicker: boolean) => {
    if (savingRef.current) return;

    const { eescode, modelName, fileHandle: currentHandle } = useModelStore.getState();
    if (!eescode.trim()) {
      addConsoleLine('>>> Nothing to save');
      return;
    }

    savingRef.current = true;
    let wasDirty = false;
    try {
      let fallBackToDownload = !isSaveFilePickerSupported();

      if (!fallBackToDownload) {
        let targetHandle: WritableFileHandle | null = forcePicker ? null : currentHandle;
        let stemForBundle = modelName;

        // Acquire/verify handle BEFORE any async backend calls so transient user activation stays fresh
        if (!targetHandle) {
          const suggested = buildBundleFilename(modelName || currentHandle?.name || 'model');
          try {
            targetHandle = await pickSaveFile(suggested);
          } catch (pickerErr: unknown) {
            if (isSecurityError(pickerErr)) {
              // Blocked in an embedded/restricted frame: fall through to Blob download below
              fallBackToDownload = true;
            } else {
              throw pickerErr;
            }
          }

          if (!fallBackToDownload) {
            if (!targetHandle) {
              // User cancelled the Save / Save As dialog
              return;
            }
            const chosenStem = stripZipExtension(targetHandle.name);
            if (chosenStem) stemForBundle = chosenStem;
          }
        } else {
          // Handles obtained via showOpenFilePicker start read-only; request write access
          // before async network calls so transient user activation is still valid.
          const granted = await ensureWritePermission(targetHandle);
          if (!granted) {
            addConsoleLine(`>>> [Warning] Write permission denied for ${targetHandle.name}. Use "Save As" to choose another location.`);
            return;
          }
        }

        if (!fallBackToDownload && targetHandle) {
          wasDirty = beginSave();
          const { blob, fileList } = await syncAndFetchBundle(stemForBundle);
          await writeBlobToHandle(targetHandle, blob);

          if (targetHandle !== currentHandle) {
            setFileHandle(targetHandle);
          }
          flashSavedIndicator();
          addConsoleLine(
            `${forcePicker || !currentHandle ? '>>> Saved as' : '>>> Saved'}: ${targetHandle.name} (${fileList.join(', ')})`
          );
          return;
        }
      }

      // Graceful browser fallback (e.g., Firefox or insecure non-localhost HTTP)
      let name = modelName;
      if (!name || forcePicker) {
        const input = window.prompt(
          forcePicker ? 'Save model bundle as:' : 'Enter model name:',
          name || 'model'
        );
        if (!input) return; // cancelled
        name = stripZipExtension(input) || 'model';
      }

      wasDirty = beginSave();
      const { blob, fileList } = await syncAndFetchBundle(name);
      const filename = buildBundleFilename(name);
      downloadBlob(blob, filename);

      flashSavedIndicator();
      addConsoleLine(`>>> Downloaded: ${filename} (${fileList.join(', ')})`);
    } catch (err: unknown) {
      setSaveStatus('idle');
      if (wasDirty) setDirty(true);
      addConsoleLine(`>>> ERROR saving file: ${toErrMsg(err)}`);
    } finally {
      savingRef.current = false;
    }
  }, [addConsoleLine, beginSave, flashSavedIndicator, setDirty, setFileHandle, syncAndFetchBundle]);

  const handleSave = useCallback(() => performSave(false), [performSave]);
  const handleSaveAs = useCallback(() => performSave(true), [performSave]);

  const handleOpen = useCallback(async () => {
    if (isOpenFilePickerSupported()) {
      try {
        const picked = await pickOpenFile();
        if (!picked) return; // User cancelled
        await uploadZipFile(picked.file, picked.handle);
        return;
      } catch (err: unknown) {
        if (!isSecurityError(err)) {
          addConsoleLine(`>>> ERROR opening file: ${toErrMsg(err)}`);
          return;
        }
        // Fall back to standard file input if the picker is blocked by security policy
      }
    }
    openWithFallbackInput();
  }, [addConsoleLine, openWithFallbackInput, uploadZipFile]);

  return {
    handleSave,
    handleSaveAs,
    handleOpen,
    saveStatus,
    recentlySaved: saveStatus === 'saved' && !dirty,
    activeFileName: fileHandle?.name ?? null,
    supportsFilePicker: isSaveFilePickerSupported(),
  };
}
