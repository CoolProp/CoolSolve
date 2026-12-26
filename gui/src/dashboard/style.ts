/** Default CSS injected at `<head>` start so author `<style>` overrides cleanly. */

const DEFAULT_CSS = `
:root{color-scheme:light;--cs-bg:#f8fafc;--cs-card:#ffffff;--cs-fg:#0f172a;--cs-muted:#64748b;--cs-line:#e2e8f0;--cs-accent:#2563eb;--cs-warn:#dc2626;--cs-ok:#16a34a;--cs-s0:#2563eb;--cs-s1:#dc2626;--cs-s2:#16a34a;--cs-cycle:#ea580c}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){color-scheme:dark;--cs-bg:#0b1220;--cs-card:#111a2e;--cs-fg:#e2e8f0;--cs-muted:#94a3b8;--cs-line:#24314d;--cs-accent:#60a5fa;--cs-warn:#f87171;--cs-ok:#4ade80;--cs-s0:#60a5fa;--cs-s1:#f87171;--cs-s2:#4ade80;--cs-cycle:#fb923c}}
:root[data-theme=dark]{color-scheme:dark;--cs-bg:#0b1220;--cs-card:#111a2e;--cs-fg:#e2e8f0;--cs-muted:#94a3b8;--cs-line:#24314d;--cs-accent:#60a5fa;--cs-warn:#f87171;--cs-ok:#4ade80;--cs-s0:#60a5fa;--cs-s1:#f87171;--cs-s2:#4ade80;--cs-cycle:#fb923c}
body{margin:0;font:14px/1.45 system-ui,sans-serif;background:var(--cs-bg);color:var(--cs-fg)}
.cs-header{display:flex;flex-wrap:wrap;align-items:baseline;gap:.4em 1em;padding:16px 20px 0}
.cs-header h1{font-size:1.4em;margin:0}.cs-header p{margin:0;color:var(--cs-muted)}
.cs-page{display:grid;grid-template-columns:repeat(12,minmax(0,1fr));gap:14px;padding:14px 20px 20px}
.cs-page>*{grid-column:span 12;min-width:0}
.cs-page>.cs-half{grid-column:span 6}.cs-page>.cs-third{grid-column:span 4}.cs-page>.cs-two-thirds{grid-column:span 8}
@media (max-width:860px){.cs-page{padding:12px}.cs-page>*{grid-column:span 12 !important}}
.cs-card{display:block;box-sizing:border-box;background:var(--cs-card);border:1px solid var(--cs-line);border-radius:10px;padding:14px 16px}
.cs-card>h2{font-size:1.05em;margin:0 0 10px}
.cs-kpis+.cs-list,.cs-list+.cs-kpis{margin-top:14px}
.cs-kpis{display:flex;flex-wrap:wrap;gap:14px 32px}
.cs-kpis cs-value{display:grid;grid-template-columns:auto 1fr;column-gap:.3em;align-items:baseline}
.cs-kpis .cs-label{grid-column:1/-1;font-size:.9em}.cs-kpis .cs-num{font-size:1.7em;font-weight:650;line-height:1.2}
.cs-list{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:4px 24px}
.cs-list cs-value{display:flex;border-bottom:1px solid var(--cs-line);padding:3px 0}.cs-list .cs-label{flex:1}
.cs-inputs{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,300px),1fr));gap:8px 32px}
.cs-buttons{display:flex;flex-wrap:wrap;gap:8px;margin-top:12px}
.cs-buttons>button{font:inherit;padding:.35em .8em;border-radius:6px;border:1px solid var(--cs-line);background:var(--cs-card);color:var(--cs-fg)}
cs-table{display:block;overflow-x:auto}
.cs-table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
.cs-table th,.cs-table td{padding:4px 10px;border-bottom:1px solid var(--cs-line);text-align:right;white-space:nowrap}
.cs-table th:first-child{text-align:left;font-weight:500;white-space:normal;min-width:9em}.cs-table thead th{color:var(--cs-muted);font-weight:600}
.cs-table .cs-badge{display:inline-block;min-width:1.6em;padding:0 .3em;border-radius:1em;background:var(--cs-fg);color:var(--cs-bg);text-align:center;font-size:.85em;box-sizing:border-box}
cs-unit,cs-pipe{display:none}
cs-schematic{display:block;overflow-x:auto;text-align:center}
cs-schematic svg{width:100%;height:auto;font:13px system-ui,sans-serif;font-variant-numeric:tabular-nums}
cs-schematic text{fill:var(--cs-fg)}cs-schematic .cs-key{fill:var(--cs-muted)}
.cs-body{fill:var(--cs-card);stroke:var(--cs-fg);stroke-width:2;stroke-linejoin:round}
.cs-ink{fill:none;stroke:var(--cs-fg);stroke-width:1.6;stroke-linejoin:round}.cs-solid{fill:var(--cs-fg);stroke:none}
cs-schematic .cs-joint{fill:var(--cs-fg)}.cs-terminal{stroke:var(--cs-line)}.cs-terminal+.cs-name{font-weight:500}
.cs-liquid{fill:var(--cs-s0);opacity:.35}
.cs-line{fill:none;stroke:var(--cs-muted);stroke-width:4;stroke-linejoin:round;transition:stroke .3s}.cs-energy{stroke-width:2.5;stroke-dasharray:7 5}.cs-arrow{fill:var(--cs-muted)}
.cs-name{font-weight:600}.cs-sym{font-size:20px;font-weight:600}
.cs-chip>rect:first-child:not(.cs-badge){fill:var(--cs-card);stroke:var(--cs-line)}
rect.cs-badge{fill:var(--cs-fg)}cs-schematic .cs-badge-text{fill:var(--cs-bg);font-weight:600;font-size:12px}
cs-stage{display:block;position:relative;overflow:hidden;width:100%}
.cs-stage-inner{position:absolute;left:0;top:0;transform-origin:0 0}
.cs-stage-inner>svg{position:absolute;left:0;top:0}
.cs-placed{position:absolute;white-space:nowrap}
cs-value{display:inline-flex;align-items:baseline;gap:.3em;font-variant-numeric:tabular-nums}
cs-value .cs-label{color:var(--cs-muted)}
cs-value .cs-unit,cs-input .cs-unit{color:var(--cs-muted);font-size:.85em}
cs-value.cs-warn .cs-num{color:var(--cs-warn);font-weight:600}
cs-input{display:block}
cs-input label{display:grid;grid-template-columns:fit-content(45%) minmax(0,1fr) 5.8em 2.5em;gap:.5em;align-items:center}
cs-input label.cs-input-number{grid-template-columns:minmax(5em,auto) 6em 2.5em}
cs-input label.cs-input-select{grid-template-columns:minmax(5em,auto) minmax(0,1fr)}
cs-input input[type=range]{min-width:0;width:100%}
cs-input input[type=number],cs-input select{box-sizing:border-box;width:100%;font:inherit;padding:.2em .4em;border:1px solid var(--cs-line);border-radius:4px;background:var(--cs-card);color:var(--cs-fg)}
cs-input input:disabled,cs-input select:disabled{opacity:.6;cursor:not-allowed}
.cs-radio-group{display:flex;flex-wrap:wrap;align-items:center;gap:.4em .8em}
.cs-radios{display:flex;flex-wrap:wrap;gap:.5em}
.cs-radio-opt{display:inline-flex !important;grid-template-columns:none !important;align-items:center;gap:.3em;cursor:pointer}
cs-button button,cs-player button,cs-player select{font:inherit;padding:.35em .8em;border-radius:6px;border:1px solid var(--cs-line);background:var(--cs-card);color:var(--cs-fg);cursor:pointer}
cs-button button:not(:disabled){background:var(--cs-accent);border-color:var(--cs-accent);color:#fff}
cs-button button:disabled{opacity:.55;cursor:not-allowed}
.cs-action{cursor:pointer}.cs-action.cs-disabled{cursor:not-allowed}
button.cs-action.cs-disabled{opacity:.55}
svg .cs-action:not(.cs-disabled):hover{filter:brightness(1.12) drop-shadow(0 0 4px var(--cs-accent))}
svg .cs-action:focus-visible{outline:2px solid var(--cs-accent);outline-offset:2px}
.cs-pill{display:inline-block;padding:.05em .55em;border-radius:999px;font-size:.8em;font-weight:600;text-transform:uppercase;letter-spacing:.04em;background:var(--cs-line)}
.cs-pill.cs-solved{background:color-mix(in srgb,var(--cs-ok) 20%,transparent);color:var(--cs-ok)}
.cs-pill.cs-failed{background:color-mix(in srgb,var(--cs-warn) 20%,transparent);color:var(--cs-warn)}
.cs-pill.cs-solving{background:color-mix(in srgb,var(--cs-accent) 20%,transparent);color:var(--cs-accent)}
.cs-pill.cs-stale{background:color-mix(in srgb,var(--cs-cycle) 20%,transparent);color:var(--cs-cycle)}
.cs-muted{color:var(--cs-muted)}
cs-plot{display:block}
.cs-plotly-host{width:100%}
.cs-plot-svg{width:100%;height:auto;display:block;font:11px system-ui,sans-serif}
.cs-plot-title{font-weight:600;fill:var(--cs-fg);font-size:12px}
.cs-tick{fill:var(--cs-muted)}.cs-axis{fill:var(--cs-fg)}
.cs-grid{stroke:var(--cs-line);stroke-width:1}.cs-frame{fill:none;stroke:var(--cs-muted);stroke-width:1}
.cs-series{fill:none;stroke:var(--cs-s0);stroke-width:2;stroke-linejoin:round}
.cs-series.cs-s1{stroke:var(--cs-s1)}.cs-series.cs-s2{stroke:var(--cs-s2)}
.cs-plot-band{fill:var(--cs-cycle);opacity:.12}.cs-plot-bandlabel{fill:var(--cs-cycle);font-size:10px}
.cs-diagram{width:100%;max-width:900px;height:auto;display:block;margin:0 auto;border-radius:6px}
.cs-diagram-title{font-weight:600;font-size:12px;margin:0 0 4px}
.cs-diagram-state{fill:transparent;cursor:help}.cs-diagram-state:hover{fill:var(--cs-accent);fill-opacity:.25}
.cs-diagram-cursor{fill:var(--cs-accent);stroke:var(--cs-card);stroke-width:2}
.cs-diagram-param-path{fill:none;stroke:var(--cs-cycle);stroke-width:2.5}
.cs-diagram-param-pt{fill:var(--cs-cycle);stroke:var(--cs-card);stroke-width:1.5}
.cs-cursor circle{fill:var(--cs-accent);stroke:var(--cs-card);stroke-width:2}
.cs-cursor-line{stroke:var(--cs-accent);stroke-width:1;stroke-dasharray:3 3}
cs-player{display:flex;align-items:center;gap:.5em;flex-wrap:wrap}
cs-player input[type=range]{flex:1;min-width:10em}
.cs-player-time{font-variant-numeric:tabular-nums;min-width:9em}
.cs-flow{stroke-dasharray:7 9;animation:cs-flow 1s linear infinite}
@keyframes cs-flow{to{stroke-dashoffset:-16}}
@media (prefers-reduced-motion:reduce){.cs-flow{animation:none}}
.cs-problems{position:fixed;right:12px;bottom:12px;max-width:min(32em,90vw);background:#fef2f2;color:#7f1d1d;border:1px solid #fca5a5;border-radius:8px;padding:.4em .8em;font:13px system-ui,sans-serif;z-index:10}
.cs-problems summary{cursor:pointer;font-weight:600}
.cs-layout .cs-placed{outline:1px dashed var(--cs-accent);cursor:move}
.cs-layout cs-stage{outline:2px solid var(--cs-accent)}
.cs-layout-tip{display:none;position:fixed;left:12px;bottom:12px;background:var(--cs-fg);color:var(--cs-bg);padding:.3em .7em;border-radius:6px;font:12px ui-monospace,monospace;z-index:10}
`;

export function injectDefaultStyle(): void {
  const style = document.createElement('style');
  style.textContent = DEFAULT_CSS;
  document.head.prepend(style);
}
