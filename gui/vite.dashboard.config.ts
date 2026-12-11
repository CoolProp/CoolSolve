import { defineConfig, type Plugin } from 'vite'
import { copyFileSync, mkdirSync } from 'node:fs'
import { resolve } from 'node:path'

/**
 * Copies the cartesian Plotly bundle next to `coolsolve-dashboard.js` so the
 * GUI server can serve `/d/{session}/plotly.js` and the C++ standalone exporter
 * can inline it only when a dashboard uses non-diagram plots.
 */
function copyPlotlyBundle(): Plugin {
  return {
    name: 'copy-dashboard-plotly',
    closeBundle() {
      const src = resolve(__dirname, 'node_modules/plotly.js-cartesian-dist-min/plotly-cartesian.min.js')
      const outDir = resolve(__dirname, 'dist/dashboard')
      mkdirSync(outDir, { recursive: true })
      copyFileSync(src, resolve(outDir, 'plotly.js'))
    },
  }
}

export default defineConfig({
  publicDir: false,
  plugins: [copyPlotlyBundle()],
  build: {
    outDir: 'dist/dashboard',
    emptyOutDir: false,
    lib: {
      entry: resolve(__dirname, 'src/dashboard/runtime.ts'),
      name: 'CoolSolveDashboardRuntime',
      formats: ['iife'],
      fileName: () => 'coolsolve-dashboard.js',
    },
    rollupOptions: {
      output: {
        inlineDynamicImports: true,
      },
    },
  },
})
