import { create } from 'zustand';
import type { SolveResponse, ParseError, SolvedVariable, VariableInfo, SavedParametricStudy, UserUnitOverride, LookupTableInfo, IntegralTableData, IncludeInfo, DiagramDefinition, DiagramsDocument, DashboardInfo } from '../api/types';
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

  // Property diagrams (`diagrams.json`, docs/coolplot_integration.md §3.4); the Diagrams tab edits the first
  diagrams: DiagramsDocument;
  /** Edits of `diagrams` made in the GUI since the model was loaded; 0: as read from the session. Each
   *  change above 0 writes the document to the session (utils/diagrams.ts, `watchDiagramEdits`). */
  diagramsEdits: number;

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
  setSolveResult: (result: SolveResponse) => void;
  setSolvedVariables: (vars: SolvedVariable[]) => void;
  setSol: (sol: string) => void;
  setCanGoBack: (canGoBack: boolean) => void;
  addConsoleLine: (line: string) => void;
  clearConsole: () => void;
  loadFile: (path: string, eescode: string, initials: string, sol: string, conf: string, modelName?: string, libraryId?: string) => void;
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
  /** An edit of the first diagram (created if the document has none), written to the session. */
  setDiagramDefinition: (def: DiagramDefinition) => void;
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
  solvedVariables: [],

  parametricStudies: [],
  userUnitOverrides: [],
  lookupTables: [],
  lookupTableCSVs: {},
  integralTable: null,
  integralCSV: '',
  diagrams: noDiagrams(),
  diagramsEdits: 0,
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
  setSolveResult: (result) => set((s) => ({ lastResult: result, solveRevision: s.solveRevision + 1 })),
  setSolvedVariables: (vars) => set({ solvedVariables: vars }),
  setSol: (sol) => set({ sol }),
  setCanGoBack: (canGoBack) => set({ canGoBack }),
  addConsoleLine: (line) =>
    set((state) => ({ consoleLines: [...state.consoleLines, line] })),
  clearConsole: () => set({ consoleLines: [] }),
  loadFile: (path, eescode, initials, sol, conf, modelName, libraryId) =>
    set((s) => ({ filePath: path, fileHandle: null, eescode, initials, sol, conf, dirty: false, lastResult: null, solvedVariables: [], consoleLines: [], modelName: modelName ?? '', libraryId: libraryId ?? '', parametricStudies: [], parsedVariables: [], includes: [], lookupTables: [], lookupTableCSVs: {}, integralTable: null, integralCSV: '', diagrams: noDiagrams(), diagramsEdits: 0, dashboards: [], dashboardsRevision: s.dashboardsRevision + 1, solveRevision: s.solveRevision + 1, tryHarderAvailable: false, deepSearchRunning: false })),
  clearModel: () =>
    set((s) => ({ filePath: '', modelName: '', fileHandle: null, libraryId: '', eescode: '', initials: '', sol: '', conf: '', dirty: false, lastResult: null, solvedVariables: [], consoleLines: [], parseErrors: [], equationCount: 0, variableCount: 0, isSquare: true, parametricStudies: [], parsedVariables: [], includes: [], userUnitOverrides: [], lookupTables: [], lookupTableCSVs: {}, integralTable: null, integralCSV: '', diagrams: noDiagrams(), diagramsEdits: 0, dashboards: [], dashboardsRevision: s.dashboardsRevision + 1, solveRevision: s.solveRevision + 1, tryHarderAvailable: false, deepSearchRunning: false })),
  addParametricStudy: (study) =>
    set((state) => ({ parametricStudies: [...state.parametricStudies, study] })),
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
  setDiagrams: (doc) => set({ diagrams: doc, diagramsEdits: 0 }),
  setDiagramDefinition: (def) =>
    set((state) => ({
      diagrams: { ...state.diagrams, diagrams: [def, ...state.diagrams.diagrams.slice(1)] },
      diagramsEdits: state.diagramsEdits + 1,
      dirty: true,
    })),
  setSessionId: (sessionId) => set({ sessionId }),
  setDashboards: (dashboards) => set({ dashboards }),
  bumpDashboardsRevision: () => set((s) => ({ dashboardsRevision: s.dashboardsRevision + 1 })),
}));