/**
 * Data and message contracts for the CoolSolve dashboard runtime (v1).
 * Matches schema `coolsolve-dashboard-data/1` built by `src/dashboard.cpp`.
 */

export interface VariableRecord {
  value: number | string;
  units?: string;
  input?: boolean;
  line?: number;
  description?: string;
  type?: 'number' | 'string';
  options?: string[];
}

export interface IntegralData {
  var: string;
  units?: Record<string, string>;
  columns: Record<string, number[]>;
}

export interface ParametricData {
  sweep: string[];
  runs: Record<string, number>[];
}

export interface DiagramAxisMapping {
  key: string;
  units?: string;
  scale?: number;
  offset?: number;
}

export interface DiagramStateRecord {
  cycle?: string | number;
  number: number;
  label?: string;
  vars: Record<string, string>;
}

export interface DiagramPlotData {
  kind: 'diagram';
  title?: string;
  fluid?: string;
  diagram?: string;
  svg: string;
  svgDark?: string;
  axes?: {
    x?: DiagramAxisMapping;
    y?: DiagramAxisMapping;
  };
  states?: DiagramStateRecord[];
}

export interface SavedPlotData {
  kind: 'integral' | 'parametric';
  title?: string;
  x?: string;
  y?: string[];
  z?: string;
  plotType?: 'line' | 'contour' | 'heatmap';
  xUnit?: string;
  yUnit?: string;
  logX?: boolean;
  logY?: boolean;
}

export type PlotEntry = DiagramPlotData | SavedPlotData;

export interface DashboardModelMeta {
  name?: string;
  title?: string;
  libraryId?: string;
}

export interface DashboardStatus {
  state: 'solved' | 'failed' | 'solving' | 'stale' | 'unsolved' | string;
  message?: string;
  /** Snapshot only: the code it was taken from no longer matches its values. */
  warning?: string;
  solvedAt?: string;
  coolsolve?: string;
  canTryHarder?: boolean;
  actions?: Record<string, boolean>;
  editor?: 'open' | 'closed';
}

export interface DashboardData {
  schema: string;
  model?: DashboardModelMeta;
  status?: DashboardStatus;
  variables?: Record<string, VariableRecord>;
  integral?: IntegralData;
  parametric?: ParametricData;
  plots?: Record<string, PlotEntry>;
}

export interface HostStatus extends DashboardStatus {
  hosted: boolean;
}

export interface FrameContext {
  get: (name: string) => number;
  getString: (name: string) => string;
  format: (v: number, decimals?: number | string | null) => string;
  readonly t: number;
  readonly playing: boolean;
  readonly data: DashboardData | null;
}

export interface PlayerController {
  play: () => void;
  pause: () => void;
  seek: (t: number) => void;
  onChange: (fn: (ev: { t: number; playing: boolean; source: 'integral' | 'parametric' }) => void) => () => void;
  readonly t: number;
  readonly t0: number;
  readonly t1: number;
  readonly playing: boolean;
}

export type DashboardActionName = 'solve' | 'update-guesses' | 'stop' | 'reset-inputs';

export interface CoolSolveAPI {
  onFrame: (fn: (ctx: FrameContext) => void) => void;
  onData: (fn: (data: DashboardData) => void) => void;
  onStatus: (fn: (status: HostStatus) => void) => void;
  value: (name: string) => number;
  format: (v: number, decimals?: number | string | null) => string;
  setInput: (name: string, value: number | string) => void;
  setInputs: (values: Record<string, number | string>) => void;
  action: (name: DashboardActionName | string) => void;
  readonly hosted: boolean;
  readonly player: PlayerController;
}

export interface RuntimeEnv {
  getData: () => DashboardData | null;
  isHosted: () => boolean;
  getHostStatus: () => Partial<DashboardStatus>;
  currentStatus: () => HostStatus;
  known: (name: string) => boolean;
  getVar: (name: string) => VariableRecord | undefined;
  getColumn: (name: string) => number[] | undefined;
  getIntegralVar: () => string | null;
  getParametricRun: () => Record<string, number> | null;
  getPlayerSource: () => 'integral' | 'parametric';
  value: (name: string) => number;
  stringValue: (name: string) => string;
  unitsOf: (name: string) => string;
  format: (v: number, decimals?: number | string | null) => string;
  addProblem: (msg: string) => void;
  addUpdater: (fn: () => void) => void;
  addStatusListener: (fn: () => void) => void;
  addDataListener: (fn: () => void) => void;
  render: () => void;
  post: (msg: Record<string, unknown>) => void;
  api: CoolSolveAPI;
}
