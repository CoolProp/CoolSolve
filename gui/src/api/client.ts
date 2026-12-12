// REST API client for CoolSolve backend

import type {
  HealthResponse,
  ParseResponse,
  SolveResponse,
  VariablesResponse,
  FileOpenResponse,
  LibraryMenuResponse,
  LibraryOpenResponse,
  IncludeOpenResponse,
  UploadResponse,
  SSEEvent,
  InferredVariablesResponse,
  CoolPropFluidsResponse,
  DiagramExportRequest,
  DiagramOptionsResponse,
  DiagramPointRequest,
  DiagramPointResponse,
  DiagramSceneRequest,
  DiagramStatesResponse,
  DiagramSceneResponse,
  DiagramsDocument,
  ParametricStudyResult,
  SweepVariable,
  LatexReportResponse,
  LatexCompileRequest,
  LookupTablesResponse,
  IntegralTableData,
  UsageStatsResponse,
  DashboardsListResponse,
  DashboardCheckReport,
  DashboardPutResponse,
  DashboardPlotRequest,
  InputRewriteResponse,
  SavedPlotSpec,
  SavedPlotsDocument,
} from './types';
import { sessionHeaders, withSession } from './session';

const API_BASE = '/api/v1';

/** fetch() on the API with this tab's session (see session.ts). */
function apiFetch(path: string, init: RequestInit = {}): Promise<Response> {
  return fetch(`${API_BASE}${path}`, {
    ...init,
    headers: { ...sessionHeaders(), ...(init.headers as Record<string, string> | undefined) },
  });
}

/**
 * The error of a failed response: the server's message (`{"error": ...}`), else the HTTP status
 * (`HTTP 502 Bad Gateway` from a proxy, which has no JSON body).
 */
async function responseError(res: Response): Promise<Error> {
  const body = await res.json().catch(() => null);
  if (body && typeof body.error === 'string' && body.error) return new Error(body.error);
  return new Error(`HTTP ${res.status}${res.statusText ? ` ${res.statusText}` : ''}`);
}

async function request<T>(path: string, options?: RequestInit): Promise<T> {
  const res = await apiFetch(path, {
    headers: { 'Content-Type': 'application/json' },
    ...options,
  });
  if (!res.ok) throw await responseError(res);
  return res.json();
}

async function requestOptional<T>(path: string): Promise<T | null> {
  const res = await apiFetch(path, {
    headers: { 'Content-Type': 'application/json' },
  });
  if (res.status === 204 || res.status === 404) return null;
  if (!res.ok) return null;
  return res.json();
}

export const api = {
  /** Fetch the current model bundle (ZIP) as a Blob (preserves per-tab session headers). */
  getBundleBlob: async (): Promise<Blob> => {
    const res = await apiFetch('/files/bundle');
    if (!res.ok) throw await responseError(res);
    return res.blob();
  },

  // Health
  health: () => request<HealthResponse>('/health'),

  /** Marks this tab's session as in use: the server drops sessions idle for 24 h. */
  keepAlive: async (): Promise<void> => {
    await apiFetch('/keepalive', { method: 'POST' });
  },

  // Warmup
  warmup: () => request<{ warmupMs: number }>('/warmup', { method: 'POST' }),

  // Initial file (set by CLI when launched with a file argument)
  getInitialFile: () => requestOptional<{ path: string }>('/initial-file'),

  // Files
  getEescode: () =>
    request<{ content: string; filePath: string; modelName: string; libraryId: string }>('/files/eescode'),
  putEescode: (content: string) =>
    request<{ success: boolean }>('/files/eescode', {
      method: 'PUT',
      body: JSON.stringify({ content }),
    }),

  getInitials: () => request<{ content: string }>('/files/initials'),
  putInitials: (content: string) =>
    request<{ success: boolean }>('/files/initials', {
      method: 'PUT',
      body: JSON.stringify({ content }),
    }),

  getSol: () => request<{ content: string }>('/files/sol'),
  getConf: () => request<{ content: string }>('/files/conf'),
  putConf: (content: string) =>
    request<{ success: boolean }>('/files/conf', {
      method: 'PUT',
      body: JSON.stringify({ content }),
    }),

  openFile: (path: string) =>
    request<FileOpenResponse>('/files/open', {
      method: 'POST',
      body: JSON.stringify({ path }),
    }),

  // New model (clear session)
  newModel: () =>
    request<{ success: boolean; hadContent: boolean }>('/new', { method: 'POST' }),

  // Back (restore previous model)
  goBack: () =>
    request<{ success: boolean; modelName: string }>('/back', { method: 'POST' }),

  // Model name
  getModelName: () =>
    request<{ modelName: string }>('/model-name'),
  setModelName: (modelName: string) =>
    request<{ success: boolean }>('/model-name', {
      method: 'PUT',
      body: JSON.stringify({ modelName }),
    }),

  // Parse
  parse: (source: string) =>
    request<ParseResponse>('/parse', {
      method: 'POST',
      body: JSON.stringify({ source }),
    }),

  // Solve (async — returns immediately, results come via SSE)
  // `deepSearch: true` triggers a "Try Harder" run: the deep-search pipeline
  // is used and tearing, symbolic reduction and equation scaling are forced on.
  solve: (options?: { eescode?: string; initials?: string; debug?: boolean; deepSearch?: boolean }) =>
    request<{ status: string }>('/solve', {
      method: 'POST',
      body: JSON.stringify(options || {}),
    }),

  // Subscribe to solve progress via SSE
  subscribeSolveProgress: (onEvent: (event: SSEEvent) => void): EventSource => {
    const es = new EventSource(withSession(`${API_BASE}/solve/stream`));
    es.onmessage = (msg) => {
      try {
        const data = JSON.parse(msg.data) as SSEEvent;
        onEvent(data);
      } catch {
        // Ignore unparseable events
      }
    };
    es.onerror = () => {
      es.close();
    };
    return es;
  },

  getSolveResult: () => request<SolveResponse>('/solve/result'),

  cancelSolve: () =>
    request<{ success: boolean; message: string }>('/solve/cancel', { method: 'POST' }),

  // Variables
  getVariables: () => request<VariablesResponse>('/variables'),

  // Update guesses
  updateGuesses: () =>
    request<{ success: boolean }>('/update-guesses', { method: 'POST' }),

  // Model library (the CoolSolve Library embedded in the server)
  getLibraryMenu: () => request<LibraryMenuResponse>('/library/menu'),
  /**
   * Open a file the model of session `from` (null: the cookie session) includes (`$INCLUDE name`)
   * in a new session, for a new window.
   */
  openInclude: (name: string, from: string | null) =>
    request<IncludeOpenResponse>('/includes/open', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', ...(from ? { 'X-CoolSolve-Session': from } : {}) },
      body: JSON.stringify({ name }),
    }),
  openLibraryModel: (id: string, file?: string) =>
    request<LibraryOpenResponse>('/library/open', {
      method: 'POST',
      body: JSON.stringify({ id, file: file ?? '' }),
    }),

  // Debug output
  getDebugFiles: () => request<{ files: { name: string; size: number }[] }>('/debug/files'),
  getDebugFile: (name: string) => request<{ name: string; content: string }>(`/debug/file?name=${encodeURIComponent(name)}`),

  // Upload ZIP file
  uploadFiles: async (formData: FormData): Promise<UploadResponse> => {
    const res = await apiFetch('/files/upload', { method: 'POST', body: formData });
    if (!res.ok) throw await responseError(res);
    return res.json();
  },

  // Inferred variables (thermodynamic property inference)
  getInferredVariables: () =>
    request<InferredVariablesResponse>('/variables/inferred'),

  // CoolProp fluids
  getCoolPropFluids: () =>
    request<CoolPropFluidsResponse>('/coolprop/fluids'),

  // Property diagrams (CoolPlot): docs/coolplot_integration.md §3.1
  /** Diagram types, unit systems, regions, themes and label modes the server draws. */
  getDiagramOptions: () => request<DiagramOptionsResponse>('/diagram/options'),

  /** The SVG of a chart of the session's model; `signal` cancels a request that a newer one replaces. */
  getDiagramScene: (body: DiagramSceneRequest, signal?: AbortSignal) =>
    request<DiagramSceneResponse>('/diagram/scene', {
      method: 'POST',
      body: JSON.stringify(body),
      signal,
    }),

  /**
   * The chart as a file: coolplot-core's SVG, or its PDF with the fonts of the server. Returns the file and the
   * name the server gives it (`<model>_<diagram>.svg`).
   */
  exportDiagram: async (body: DiagramExportRequest): Promise<{ blob: Blob; filename: string }> => {
    const res = await apiFetch('/diagram/export', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(body),
    });
    if (!res.ok) throw await responseError(res);
    const name = (res.headers.get('Content-Disposition') ?? '').match(/filename="([^"]+)"/)?.[1];
    return { blob: await res.blob(), filename: name ?? `diagram.${body.format}` };
  },

  /** The states of the last solve, grouped per fluid by the property calls their variables share. */
  getDiagramStates: () => request<DiagramStatesResponse>('/diagram/states'),

  /** The full state at a point of a chart (hover); `signal` cancels a request that a newer one replaces. */
  getDiagramPointState: (body: DiagramPointRequest, signal?: AbortSignal) =>
    request<DiagramPointResponse>('/diagram/state', {
      method: 'POST',
      body: JSON.stringify(body),
      signal,
    }),

  /** The diagram definitions of the session (`diagrams.json`). */
  getDiagramDefinitions: () => request<DiagramsDocument>('/diagram/definitions'),

  /** Store the diagram definitions in the session (saved in the ZIP bundle as `diagrams.json`). */
  putDiagramDefinitions: async (doc: DiagramsDocument): Promise<void> => {
    const res = await apiFetch('/diagram/definitions', {
      method: 'PUT',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(doc),
    });
    if (!res.ok) throw await responseError(res);
  },

  // Parametric study (async — returns immediately, results come via SSE)
  runParametricStudy: (
    sweepVariables: SweepVariable[],
    options?: { timeout?: number; updateGuesses?: boolean },
  ) =>
    request<{ status: string; totalPoints: number }>('/parametric', {
      method: 'POST',
      body: JSON.stringify({
        sweepVariables,
        timeout: options?.timeout ?? 0,
        updateGuesses: options?.updateGuesses ?? false,
      }),
    }),

  // Get last parametric study result
  getParametricResult: () =>
    request<ParametricStudyResult>('/parametric/result'),

  // Integral (INTEGRAL/$IntegralTable) — columnar JSON of the last trajectory
  getIntegralResult: () =>
    requestOptional<{ integralTable?: IntegralTableData; integralCsvName?: string }>('/integral/result'),

  // Integral trajectory as raw CSV text (survives ZIP bundle round-trip;
  // the GUI tab parses this on bundle load when no live JSON is present)
  getIntegralCSV: async (): Promise<string | null> => {
    const res = await apiFetch('/integral/csv');
    if (res.status === 204 || res.status === 404) return null;
    if (!res.ok) return null;
    return res.text();
  },

  // LaTeX report
  getLatexReport: () =>
    request<LatexReportResponse>('/latex/report'),

  // Compile LaTeX report to PDF (returns binary PDF blob)
  compileLatexReport: async (body: LatexCompileRequest): Promise<Blob> => {
    const res = await apiFetch('/latex/compile', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(body),
    });
    if (!res.ok) {
      let errMsg = `HTTP ${res.status}`;
      try {
        const errBody = await res.json();
        if (errBody.error) errMsg = errBody.error;
        if (errBody.log) console.warn('LaTeX log:', errBody.log);
      } catch {
        errMsg += ` ${res.statusText}`;
      }
      throw new Error(errMsg);
    }
    return res.blob();
  },

  // Lookup Tables
  getTables: () => request<LookupTablesResponse>('/tables'),

  getTableCSV: async (name: string): Promise<string> => {
    const res = await apiFetch(`/tables/${encodeURIComponent(name)}`);
    if (!res.ok) throw await responseError(res);
    return res.text();
  },

  putTable: async (name: string, csvContent: string): Promise<{ success: boolean; name: string; created: boolean }> => {
    const res = await apiFetch(`/tables/${encodeURIComponent(name)}`, {
      method: 'PUT',
      headers: { 'Content-Type': 'text/csv' },
      body: csvContent,
    });
    if (!res.ok) throw await responseError(res);
    return res.json();
  },

  deleteTable: (name: string) =>
    request<{ success: boolean; name: string }>(
      `/tables/${encodeURIComponent(name)}`,
      { method: 'DELETE' }
    ),

  // Usage log statistics (hidden dashboard at /stats)
  getUsageStats: () => request<UsageStatsResponse>('/stats/log'),

  // Dashboards (docs/dashboards.md)
  getDashboards: () => request<DashboardsListResponse>('/dashboards'),

  getDashboardHtml: async (name: string, reload = false): Promise<string> => {
    const q = reload ? '?reload=1' : '';
    const res = await apiFetch(`/dashboards/${encodeURIComponent(name)}${q}`);
    if (!res.ok) throw await responseError(res);
    return res.text();
  },

  putDashboard: async (name: string, html: string): Promise<DashboardPutResponse> => {
    const res = await apiFetch(`/dashboards/${encodeURIComponent(name)}`, {
      method: 'PUT',
      headers: { 'Content-Type': 'text/html; charset=utf-8' },
      body: html,
    });
    if (!res.ok) throw await responseError(res);
    return res.json();
  },

  deleteDashboard: (name: string) =>
    request<{ success: boolean; name: string }>(
      `/dashboards/${encodeURIComponent(name)}`,
      { method: 'DELETE' },
    ),

  putDashboardAsset: async (file: string, content: Blob | ArrayBuffer): Promise<{ success: boolean; file: string; bytes: number }> => {
    const res = await apiFetch(`/dashboards/assets/${encodeURIComponent(file)}`, {
      method: 'PUT',
      headers: { 'Content-Type': 'application/octet-stream' },
      body: content,
    });
    if (!res.ok) throw await responseError(res);
    return res.json();
  },

  deleteDashboardAsset: (file: string) =>
    request<{ success: boolean; file: string }>(
      `/dashboards/assets/${encodeURIComponent(file)}`,
      { method: 'DELETE' },
    ),

  checkDashboard: (html: string) =>
    request<DashboardCheckReport>('/dashboards/check', {
      method: 'POST',
      body: JSON.stringify({ html }),
    }),

  getDashboardPrompt: (opts: {
    request?: string;
    dashboardName?: string;
    includeCode?: boolean;
    includeValues?: boolean;
  }) =>
    request<{ prompt: string }>('/dashboards/prompt', {
      method: 'POST',
      body: JSON.stringify(opts),
    }),

  getDashboardData: (plots: DashboardPlotRequest[] = [], theme: 'light' | 'dark' = 'light') =>
    request<Record<string, unknown>>('/dashboard-data', {
      method: 'POST',
      body: JSON.stringify({ plots, theme }),
    }),

  downloadDashboardStandalone: async (name: string): Promise<Blob> => {
    const res = await apiFetch(`/dashboards/${encodeURIComponent(name)}/standalone`);
    if (!res.ok) throw await responseError(res);
    return res.blob();
  },

  rewriteInputs: (
    values: Record<string, number | string>,
    eescode?: string,
    applyToSession?: boolean,
  ) =>
    request<InputRewriteResponse>('/inputs', {
      method: 'POST',
      body: JSON.stringify({
        values,
        ...(eescode !== undefined ? { eescode } : {}),
        ...(applyToSession !== undefined ? { applyToSession } : {}),
      }),
    }),

  // Saved plots (`plots.json`, docs/plans/dashboards.md §4.1)
  getSavedPlots: () => request<SavedPlotsDocument>('/plots'),

  putSavedPlots: (doc: SavedPlotsDocument) =>
    request<{ success: boolean }>('/plots', {
      method: 'PUT',
      body: JSON.stringify(doc),
    }),

  putSavedPlot: (id: string, spec: SavedPlotSpec) =>
    request<{ success: boolean; id: string }>(`/plots/${encodeURIComponent(id)}`, {
      method: 'PUT',
      body: JSON.stringify(spec),
    }),

  deleteSavedPlot: (id: string) =>
    request<{ success: boolean; id: string }>(`/plots/${encodeURIComponent(id)}`, {
      method: 'DELETE',
    }),
};
