import { create } from 'zustand';
import type { SolveResponse, ParseError, SolvedVariable, VariableInfo, SavedParametricStudy, UserUnitOverride, LookupTableInfo, IntegralTableData, IncludeInfo, DiagramDefinition, DiagramsDocument, DashboardInfo, SavedPlotSpec, InputRewriteChange } from '../api/types';
import type { WritableFileHandle } from '../utils/filePersistence';

/** The diagram definitions of a model that has none (utils/diagrams.ts). */
const noDiagrams = (): DiagramsDocument => ({ format: 'coolsolve-diagrams', version: 1, diagrams: [] });

interface ModelState {
  // File state
  filePath: string;
  modelName: string;
  /** Persistent browser File System Access handle for silent Save overwrites, or null. */
  fileHandle: WritableFileHandle | null;
  /** Library ID ("CSL-0012") when the model was opened from the model library, else ''. */
  libraryId: string;
  eescode: string;
  initials: string;
  sol: string;
  conf: string;
  dirty: boolean;
  canGoBack: boolean;

  // Parse state
  parseErrors: ParseError[];
  equationCount: number;
  variableCount: number;
  isSquare: boolean;
  parsedVariables: VariableInfo[];  // Variable info from last parse (units, imposed, etc.)
  includes: IncludeInfo[];          // The `$INCLUDE`s of the model, from the last parse

  // Solve state
  solving: boolean;
  /** True when the last solve failed (and nothing has changed since), so the
   *  toolbar can morph the "Solve" button into "Try Harder".  Cleared by any
   *  edit to eescode / initials / conf, and by a successful (or restarted) solve. */
  tryHarderAvailable: boolean;
  /** True while a Deep Search ("Try Harder") run is in flight, so the toolbar
   *  can label the spinner accordingly. */
  deepSearchRunning: boolean;
  lastResult: SolveResponse | null;
  /** The code of the last result: a dashboard shows its results as stale when the editor differs. */
  resultCode: string;
  /** The last dashboard action that failed: the dashboard hides the Console that reports it. */
  actionError: string;
  /** Value each input had before a dashboard first changed it, per dashboard (for Reset inputs). */
  inputOriginals: Record<string, Record<string, number | string>>;
  solvedVariables: SolvedVariable[];

  // Parametric studies (saved results)
  parametricStudies: SavedParametricStudy[];

  // Integral (INTEGRAL/$IntegralTable) trajectory
  integralTable: IntegralTableData | null;  // columnar table (live solve)
  integralCSV: string;                       // raw CSV text (round-trip via ZIP)

  // Lookup tables
  lookupTables: LookupTableInfo[];
  lookupTableCSVs: Record<string, string>;  // name → raw CSV content

  // User unit overrides (GUI-specified units)
  userUnitOverrides: UserUnitOverride[];

  // Property diagrams (`diagrams.json`, docs/coolplot_integration.md §3.4)
  diagrams: DiagramsDocument;
  /** Index of the diagram definition currently edited in the right-panel Diagrams tab. */
  activeDiagramIndex: number;
  /** Edits of `diagrams` made in the GUI since the model was loaded; 0: as read from the session. Each
   *  change above 0 writes the document to the session (utils/diagrams.ts, `watchDiagramEdits`). */
  diagramsEdits: number;
  /** Saved parametric and integral plots (`plots.json`). */
  savedPlots: SavedPlotSpec[];

  // Dashboards (`dashboards/*.html`) and server session ID (for `/d/{sid}/...` and BroadcastChannel)
  sessionId: string;
  dashboards: DashboardInfo[];
  dashboardsRevision: number;
  solveRevision: number;

  // Console log
  consoleLines: string[];

  // Actions
  setEescode: (code: string) => void;
  setInitials: (initials: string) => void;
  setConf: (conf: string) => void;
  setFilePath: (path: string) => void;
  setModelName: (name: string) => void;
  setFileHandle: (handle: WritableFileHandle | null) => void;
  setDirty: (dirty: boolean) => void;
  setParseResult: (errors: ParseError[], eqCount: number, varCount: number, isSquare: boolean) => void;
  setParsedVariables: (vars: VariableInfo[]) => void;
  setIncludes: (includes: IncludeInfo[]) => void;
  setSolving: (solving: boolean) => void;
  setTryHarderAvailable: (available: boolean) => void;
  setDeepSearchRunning: (running: boolean) => void;
  /** `code` is the code that was solved; left out when the result of a loaded model is read. */
  setSolveResult: (result: SolveResponse, code?: string) => void;
  setActionError: (message: string) => void;
  /** Keep the old literals of the inputs a dashboard changes, the first time each is changed. */
  recordInputOriginals: (dashboard: string, changed: InputRewriteChange[]) => void;
  clearInputOriginals: (dashboard: string) => void;
  /** Make the dashboards read their data again. */
  bumpSolveRevision: () => void;
  setSolvedVariables: (vars: SolvedVariable[]) => void;
  setSol: (sol: string) => void;
  setCanGoBack: (canGoBack: boolean) => void;
  addConsoleLine: (line: string) => void;
  clearConsole: () => void;
  /** `changedSinceSolve`: the results of the session are not those of `eescode`. */
  loadFile: (path: string, eescode: string, initials: string, sol: string, conf: string, modelName?: string, libraryId?: string, changedSinceSolve?: boolean) => void;
  clearModel: () => void;
  addParametricStudy: (study: SavedParametricStudy) => void;
  removeParametricStudy: (id: string) => void;
  setParametricStudies: (studies: SavedParametricStudy[]) => void;
  setIntegralTable: (table: IntegralTableData | null) => void;
  setIntegralCSV: (csv: string) => void;
  setUserUnitOverrides: (overrides: UserUnitOverride[]) => void;
  setUserUnit: (variableName: string, units: string) => void;
  setLookupTables: (tables: LookupTableInfo[]) => void;
  setLookupTableCSV: (name: string, csv: string) => void;
  removeLookupTable: (name: string) => void;
  /** The document as read from the session (not written back). */
  setDiagrams: (doc: DiagramsDocument) => void;
  /** Select which diagram definition is edited in the Diagrams tab. */
  setActiveDiagramIndex: (index: number) => void;
  /** Edit the currently active diagram (created if the document has none), written to the session. */
  setDiagramDefinition: (def: DiagramDefinition) => void;
  /** Update the diagram definition at a specific index, written to the session. */
  setDiagramDefinitionAt: (index: number, def: DiagramDefinition) => void;
  /** Save a named copy of a diagram definition to `diagrams.json` (adds or updates by name). */
  saveDiagramAs: (def: DiagramDefinition) => void;
  /** Rename the diagram definition at `index`. */
  renameDiagramAt: (index: number, newName: string) => void;
  /** Delete the diagram definition at `index`. */
  deleteDiagramAt: (index: number) => void;
  /** Saved plots (`plots.json`). */
  setSavedPlots: (plots: SavedPlotSpec[]) => void;
  upsertSavedPlot: (plot: SavedPlotSpec) => void;
  removeSavedPlot: (id: string) => void;
  setSessionId: (id: string) => void;
  setDashboards: (dashboards: DashboardInfo[]) => void;
  bumpDashboardsRevision: () => void;
}

export const useModelStore = create<ModelState>((set) => ({
  filePath: '',
  modelName: '',
  fileHandle: null,
  libraryId: '',
  eescode: '',
  initials: '',
  sol: '',
  conf: '',
  dirty: false,
  canGoBack: false,

  parseErrors: [],
  equationCount: 0,
  variableCount: 0,
  isSquare: true,
  parsedVariables: [],
  includes: [],

  solving: false,
  tryHarderAvailable: false,
  deepSearchRunning: false,
  lastResult: null,
  resultCode: '',
  actionError: '',
  inputOriginals: {},
  solvedVariables: [],

  parametricStudies: [],
  userUnitOverrides: [],
  lookupTables: [],
  lookupTableCSVs: {},
  integralTable: null,
  integralCSV: '',
  diagrams: noDiagrams(),
  activeDiagramIndex: 0,
  diagramsEdits: 0,
  savedPlots: [],
  sessionId: '',
  dashboards: [],
  dashboardsRevision: 0,
  solveRevision: 0,

  consoleLines: [],

  setEescode: (code) =>
    set((state) => (code === state.eescode ? state : { eescode: code, dirty: true, tryHarderAvailable: false })),
  setInitials: (initials) =>
    set((state) => (initials === state.initials ? state : { initials, dirty: true, tryHarderAvailable: false })),
  setConf: (conf) =>
    set((state) => (conf === state.conf ? state : { conf, dirty: true, tryHarderAvailable: false })),
  setFilePath: (path) => set({ filePath: path }),
  setModelName: (name) => set({ modelName: name }),
  setFileHandle: (handle) => set({ fileHandle: handle }),
  setDirty: (dirty) => set({ dirty }),
  setParseResult: (errors, eqCount, varCount, isSquare) =>
    set({ parseErrors: errors, equationCount: eqCount, variableCount: varCount, isSquare }),
  setParsedVariables: (vars) => set({ parsedVariables: vars }),
  setIncludes: (includes) => set({ includes }),
  setSolving: (solving) => set({ solving }),
  setTryHarderAvailable: (available) => set({ tryHarderAvailable: available }),
  setDeepSearchRunning: (running) => set({ deepSearchRunning: running }),
  setSolveResult: (result, code) =>
    set((s) => ({ lastResult: result, resultCode: code ?? s.resultCode, solveRevision: s.solveRevision + 1 })),
  setActionError: (actionError) => set({ actionError }),
  recordInputOriginals: (dashboard, changed) =>
    set((s) => {
      const originals = { ...s.inputOriginals[dashboard] };
      for (const c of changed) {
        // `old` is the literal of the code: a quoted string or a number
        if (!(c.name in originals)) {
          originals[c.name] = c.old.startsWith("'") ? c.old.slice(1, -1) : Number(c.old);
        }
      }
      return { inputOriginals: { ...s.inputOriginals, [dashboard]: originals } };
    }),
  clearInputOriginals: (dashboard) =>
    set((s) => ({ inputOriginals: { ...s.inputOriginals, [dashboard]: {} } })),
  bumpSolveRevision: () => set((s) => ({ solveRevision: s.solveRevision + 1 })),
  setSolvedVariables: (vars) => set({ solvedVariables: vars }),
  setSol: (sol) => set({ sol }),
  setCanGoBack: (canGoBack) => set({ canGoBack }),
  addConsoleLine: (line) =>
    set((state) => ({ consoleLines: [...state.consoleLines, line] })),
  clearConsole: () => set({ consoleLines: [] }),
  loadFile: (path, eescode, initials, sol, conf, modelName, libraryId, changedSinceSolve) =>
    set((s) => ({ filePath: path, fileHandle: null, eescode, initials, sol, conf, dirty: false, lastResult: null, resultCode: changedSinceSolve ? '' : eescode, actionError: '', inputOriginals: {}, solvedVariables: [], consoleLines: [], modelName: modelName ?? '', libraryId: libraryId ?? '', parametricStudies: [], parsedVariables: [], includes: [], lookupTables: [], lookupTableCSVs: {}, integralTable: null, integralCSV: '', diagrams: noDiagrams(), activeDiagramIndex: 0, diagramsEdits: 0, savedPlots: [], dashboards: [], dashboardsRevision: s.dashboardsRevision + 1, solveRevision: s.solveRevision + 1, tryHarderAvailable: false, deepSearchRunning: false })),
  clearModel: () =>
    set((s) => ({ filePath: '', modelName: '', fileHandle: null, libraryId: '', eescode: '', initials: '', sol: '', conf: '', dirty: false, lastResult: null, resultCode: '', actionError: '', inputOriginals: {}, solvedVariables: [], consoleLines: [], parseErrors: [], equationCount: 0, variableCount: 0, isSquare: true, parametricStudies: [], parsedVariables: [], includes: [], userUnitOverrides: [], lookupTables: [], lookupTableCSVs: {}, integralTable: null, integralCSV: '', diagrams: noDiagrams(), activeDiagramIndex: 0, diagramsEdits: 0, savedPlots: [], dashboards: [], dashboardsRevision: s.dashboardsRevision + 1, solveRevision: s.solveRevision + 1, tryHarderAvailable: false, deepSearchRunning: false })),
  addParametricStudy: (study) =>
    set((state) => ({ parametricStudies: [...state.parametricStudies, study], solveRevision: state.solveRevision + 1 })),
  removeParametricStudy: (id) =>
    set((state) => ({ parametricStudies: state.parametricStudies.filter((s) => s.id !== id) })),
  setParametricStudies: (studies) => set({ parametricStudies: studies }),
  setIntegralTable: (table) => set({ integralTable: table }),
  setIntegralCSV: (csv) => set({ integralCSV: csv }),
  setUserUnitOverrides: (overrides) => set({ userUnitOverrides: overrides }),
  setUserUnit: (variableName, units) =>
    set((state) => {
      const existing = state.userUnitOverrides.filter((o) => o.variableName !== variableName);
      if (units) existing.push({ variableName, units });
      return { userUnitOverrides: existing };
    }),
  setLookupTables: (tables) => set({ lookupTables: tables }),
  setLookupTableCSV: (name, csv) =>
    set((state) => ({
      lookupTableCSVs: { ...state.lookupTableCSVs, [name]: csv },
      lookupTables: state.lookupTables.some((t) => t.name === name)
        ? state.lookupTables
        : [...state.lookupTables, { name, columns: [], rows: 0 }],
      dirty: true,
    })),
  removeLookupTable: (name) =>
    set((state) => {
      const { [name]: _removed, ...rest } = state.lookupTableCSVs;
      return { lookupTableCSVs: rest, lookupTables: state.lookupTables.filter((t) => t.name !== name), dirty: true };
    }),
  setDiagrams: (doc) => set({ diagrams: doc, activeDiagramIndex: 0, diagramsEdits: 0 }),
  setActiveDiagramIndex: (index) =>
    set((state) => ({
      activeDiagramIndex: Math.max(0, Math.min(index, Math.max(0, state.diagrams.diagrams.length - 1))),
    })),
  setDiagramDefinition: (def) =>
    set((state) => {
      const list = [...state.diagrams.diagrams];
      if (list.length === 0) {
        list.push(def);
      } else {
        const idx = Math.max(0, Math.min(state.activeDiagramIndex, list.length - 1));
        list[idx] = def;
      }
      return {
        diagrams: { ...state.diagrams, diagrams: list },
        diagramsEdits: state.diagramsEdits + 1,
        dirty: true,
      };
    }),
  setDiagramDefinitionAt: (index, def) =>
    set((state) => {
      if (index < 0 || index >= state.diagrams.diagrams.length) return state;
      const list = [...state.diagrams.diagrams];
      list[index] = def;
      return {
        diagrams: { ...state.diagrams, diagrams: list },
        diagramsEdits: state.diagramsEdits + 1,
        dirty: true,
      };
    }),
  saveDiagramAs: (def) =>
    set((state) => {
      const list = [...state.diagrams.diagrams];
      const existingIdx = list.findIndex((d) => d.name.toLowerCase() === def.name.toLowerCase());
      let nextActive = state.activeDiagramIndex;
      if (existingIdx >= 0) {
        list[existingIdx] = def;
        nextActive = existingIdx;
      } else {
        list.push(def);
        nextActive = list.length - 1;
      }
      return {
        diagrams: { ...state.diagrams, diagrams: list },
        activeDiagramIndex: nextActive,
        diagramsEdits: state.diagramsEdits + 1,
        dirty: true,
      };
    }),
  renameDiagramAt: (index, newName) =>
    set((state) => {
      if (index < 0 || index >= state.diagrams.diagrams.length) return state;
      const list = [...state.diagrams.diagrams];
      list[index] = { ...list[index], name: newName };
      return {
        diagrams: { ...state.diagrams, diagrams: list },
        diagramsEdits: state.diagramsEdits + 1,
        dirty: true,
      };
    }),
  deleteDiagramAt: (index) =>
    set((state) => {
      if (index < 0 || index >= state.diagrams.diagrams.length) return state;
      const list = state.diagrams.diagrams.filter((_, i) => i !== index);
      return {
        diagrams: { ...state.diagrams, diagrams: list },
        activeDiagramIndex: Math.max(0, Math.min(state.activeDiagramIndex, Math.max(0, list.length - 1))),
        diagramsEdits: state.diagramsEdits + 1,
        dirty: true,
      };
    }),
  setSavedPlots: (savedPlots) => set({ savedPlots }),
  upsertSavedPlot: (plot) =>
    set((state) => {
      const idx = state.savedPlots.findIndex((p) => p.id.toLowerCase() === plot.id.toLowerCase());
      const next = [...state.savedPlots];
      if (idx >= 0) next[idx] = plot;
      else next.push(plot);
      return { savedPlots: next, dirty: true };
    }),
  removeSavedPlot: (id) =>
    set((state) => ({
      savedPlots: state.savedPlots.filter((p) => p.id !== id),
      dirty: true,
    })),
  setSessionId: (sessionId) => set({ sessionId }),
  setDashboards: (dashboards) => set({ dashboards }),
  bumpDashboardsRevision: () => set((s) => ({ dashboardsRevision: s.dashboardsRevision + 1 })),
}));