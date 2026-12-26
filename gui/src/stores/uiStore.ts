import { create } from 'zustand';

type RightTab = 'variables' | 'arrays' | 'config' | 'debug' | 'diagrams';
/** Built-in bottom tabs plus dynamic `diagram:<name>` and `plot:<ref>` tabs. */
export type BottomTab = 'console' | 'sensitivity' | 'diagrams' | 'lookuptables' | 'integral' | (string & {});

interface UIState {
  theme: 'light' | 'dark';
  rightTab: RightTab;
  bottomTab: BottomTab;
  bottomPanelOpen: boolean;
  bottomPanelMaximized: boolean;
  splitPosition: number; // percentage for left pane
  /** The dashboard shown in the overlay pane over the editor, or '' (closed). */
  openDashboard: string;
  /** Dashboards currently open in a pop-up window (name -> true). */
  poppedOutDashboards: Record<string, boolean>;

  setTheme: (theme: 'light' | 'dark') => void;
  toggleTheme: () => void;
  setRightTab: (tab: RightTab) => void;
  setBottomTab: (tab: BottomTab) => void;
  setBottomPanelOpen: (open: boolean) => void;
  toggleBottomPanel: () => void;
  toggleBottomPanelMaximized: () => void;
  setSplitPosition: (pos: number) => void;
  setOpenDashboard: (name: string) => void;
  setDashboardPoppedOut: (name: string, popped: boolean) => void;
}

export const useUIStore = create<UIState>((set) => ({
  theme: (localStorage.getItem('coolsolve-theme') as 'light' | 'dark') || 'light',
  rightTab: 'variables',
  bottomTab: 'console',
  bottomPanelOpen: true,
  bottomPanelMaximized: false,
  splitPosition: 50,
  openDashboard: '',
  poppedOutDashboards: {},

  setTheme: (theme) => {
    localStorage.setItem('coolsolve-theme', theme);
    set({ theme });
  },
  toggleTheme: () =>
    set((s) => {
      const next = s.theme === 'light' ? 'dark' : 'light';
      localStorage.setItem('coolsolve-theme', next);
      return { theme: next };
    }),
  setRightTab: (tab) => set({ rightTab: tab }),
  setBottomTab: (tab) => set({ bottomTab: tab, bottomPanelOpen: true }),
  setBottomPanelOpen: (open) => set((s) => ({ bottomPanelOpen: open, bottomPanelMaximized: open ? s.bottomPanelMaximized : false })),
  toggleBottomPanel: () => set((s) => ({ bottomPanelOpen: !s.bottomPanelOpen, bottomPanelMaximized: false })),
  toggleBottomPanelMaximized: () => set((s) => ({ bottomPanelMaximized: !s.bottomPanelMaximized, bottomPanelOpen: true })),
  setSplitPosition: (pos) => set({ splitPosition: pos }),
  setOpenDashboard: (name) => set({ openDashboard: name }),
  setDashboardPoppedOut: (name, popped) =>
    set((s) => {
      const next = { ...s.poppedOutDashboards };
      if (popped) next[name] = true;
      else delete next[name];
      return { poppedOutDashboards: next };
    }),
}));
