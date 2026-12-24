import { useState, useMemo, useCallback, useRef } from 'react';
import { useModelStore } from '../stores/modelStore';
import { api } from '../api/client';
import { RotateCcw, Info, X } from 'lucide-react';
import Tooltip from './Tooltip';
import ConfigSelect from './ConfigSelect';

interface ConfigField {
  key: string;
  label: string;
  /** A list (of solvers) takes the full width of the panel. */
  type: 'number' | 'boolean' | 'string' | 'list';
  /** The default of SolverOptions: tests/test_config.cpp reads it here (key and defaultVal on one line). */
  defaultVal: string;
  description: string;
  /** When set, the field is a dropdown of these values. */
  options?: string[];
}

interface ConfigGroup {
  title: string;
  fields: ConfigField[];
}

// The keys of coolsolve.conf that a user or an expert needs. Those that tune one method (the Developer keys of
// src/option_keys.cpp) are documented in examples/coolsolve.conf only: the editor leaves them as they are in the file.
const USER_GROUPS: ConfigGroup[] = [
  {
    title: 'Solver',
    fields: [
      { key: 'tolerance', label: 'Tolerance', type: 'number', defaultVal: '1e-9',
        description:
          'Largest residual (left side − right side) of a solved equation. It is relative to the size of the terms in a '
          + 'block of equations whose terms are all below 1. An iteration that stalls above it is accepted only at the '
          + 'measured rounding noise of the equations.' },
      { key: 'maxIterations', label: 'Max iterations', type: 'number', defaultVal: '100',
        description: 'Newton iterations on one block of equations.' },
      { key: 'timeoutSeconds', label: 'Timeout (s)', type: 'number', defaultVal: '0',
        description:
          'Time allowed for a whole solve, or for one point of a parametric study. 0: no limit, except that Try Harder '
          + 'spends at most 60 s on the blocks that Solve does not solve.' },
      { key: 'threads', label: 'Threads', type: 'number', defaultVal: '4',
        description:
          'Attempts that Try Harder makes at the same time; its solution does not depend on it. 0: one for each processor.' },
    ],
  },
  {
    title: 'CoolProp',
    fields: [
      { key: 'coolpropBackend', label: 'Backend', type: 'string', defaultVal: 'HEOS',
        options: ['HEOS', 'BICUBIC&HEOS', 'TTSE&HEOS'],
        description:
          'HEOS: the equations of state. BICUBIC&HEOS, TTSE&HEOS: interpolation in tables, built at the first use (some '
          + 'seconds), then much faster and a little less accurate. The size of the tables can be set in coolsolve.conf: '
          + 'BICUBIC&HEOS?{"grid":{"Nx":400,"Ny":400}}.' },
      { key: 'coolpropUseAbstractState', label: 'Low-level interface', type: 'boolean', defaultVal: 'true',
        description: 'Call CoolProp through its low-level interface (AbstractState), 2 to 5 times faster than PropsSI (false).' },
      { key: 'coolpropEnableAnalyticalDerivatives', label: 'Analytical derivatives', type: 'boolean', defaultVal: 'true',
        description: 'Exact derivatives of the properties, from the low-level interface. false: finite differences, slower.' },
      { key: 'coolpropEnableSuperancillaries', label: 'Superancillaries', type: 'boolean', defaultVal: 'true',
        description: 'Fast and accurate saturation curves of the pure fluids.' },
      { key: 'coolpropChebyshevDensitySolver', label: 'Chebyshev density solver', type: 'boolean', defaultVal: 'true',
        description: 'Density of the mixtures from T and P by the solver of CoolProp 8.1. false: that of CoolProp 8.0, to compare results.' },
      { key: 'coolpropIncompChebyshevCaloric', label: 'Incompressibles: new fits', type: 'boolean', defaultVal: 'true',
        description: 'Density, cp, h and s of the incompressible fluids by the fits of CoolProp 8.1. false: those of CoolProp 8.0, to compare results.' },
    ],
  },
  {
    title: 'Dynamic models (INTEGRAL)',
    fields: [
      { key: 'integralMethod', label: 'Method', type: 'string', defaultVal: 'RK4',
        options: ['EulerExplicit', 'EulerImplicit', 'RK4', 'RK45', 'BDF'],
        description:
          'RK4 and the Euler methods: fixed step. RK45: step adapted to the error. BDF: the same, implicit, for a stiff '
          + 'model; use RK4 instead where a flow is switched on and off by a state.' },
      { key: 'integralFixedStep', label: 'Fixed step', type: 'number', defaultVal: '0',
        description: 'Step of the fixed-step methods when INTEGRAL() gives none. 0: the interval divided by Max steps.' },
      { key: 'integralMaxSteps', label: 'Max steps', type: 'number', defaultVal: '1000',
        description: 'Steps of a fixed-step method that has no step. For RK45 and BDF, a quarter of the steps they may try before the run fails.' },
      { key: 'integralRelTol', label: 'Relative tolerance', type: 'number', defaultVal: '1e-6',
        description: 'RK45 and BDF: error allowed in a step, relative to each state.' },
      { key: 'integralAbsTol', label: 'Absolute tolerance', type: 'number', defaultVal: '1e-9',
        description: 'RK45 and BDF: error allowed in a step for a state near 0.' },
      { key: 'integralMinStep', label: 'Min step', type: 'number', defaultVal: '0',
        description: 'RK45 and BDF. 0: the resolution of the integration variable.' },
      { key: 'integralMaxStep', label: 'Max step', type: 'number', defaultVal: '0',
        description: 'RK45 and BDF. 0: the whole interval.' },
      { key: 'integralRichardson', label: 'Richardson extrapolation', type: 'boolean', defaultVal: 'false',
        description: 'Fixed-step methods: each step is also made in two halves, which raises the order by one for three times the work.' },
      { key: 'integralOutputInterval', label: 'Output interval', type: 'number', defaultVal: '0',
        description: 'Spacing of the rows of the integral table when $IntegralTable gives none. 0: one row for each step.' },
    ],
  },
  {
    title: 'LaTeX report',
    fields: [
      { key: 'enableLatexReport', label: 'Write the report', type: 'boolean', defaultVal: 'true',
        description: 'Write a LaTeX report (.tex) after a successful solve.' },
      { key: 'latexCompiler', label: 'Compiler', type: 'string', defaultVal: 'pdflatex',
        options: ['pdflatex', 'xelatex', 'lualatex'],
        description: 'The program that makes the PDF.' },
    ],
  },
];

const EXPERT_GROUP: ConfigGroup = {
  title: 'Expert',
  fields: [
    { key: 'solverPipeline', label: 'Methods of Solve', type: 'list', defaultVal: 'Newton',
      description:
        'The methods tried on a block, in this order, each from the best point found so far: Newton, TrustRegion, '
        + 'LevenbergMarquardt, PseudoTransient, Homotopy, BisectionND (small blocks), Partitioned, Kinsol.' },
    { key: 'deepSearchPipeline', label: 'Methods of Try Harder', type: 'list', defaultVal: 'PseudoTransient, TrustRegion, Homotopy, BisectionND, Partitioned, Kinsol, LevenbergMarquardt',
      description:
        'The methods that Try Harder tries from the guess values on a block that Solve does not solve, besides the '
        + 'simplified block and the new starts.' },
    { key: 'multiStartMode', label: 'New starts', type: 'string', defaultVal: 'deepsearch',
      options: ['always', 'deepsearch', 'never'],
      description:
        'When a block that fails is tried again from other starting values: in Try Harder only (deepsearch), in Solve '
        + 'too (always) or never.' },
    { key: 'enableTearing', label: 'Tearing', type: 'boolean', defaultVal: 'false',
      description:
        'Solve a block of 3 equations or more by iterating on a few of its variables, from which the others follow, '
        + 'before the methods above. Try Harder does it on a block that fails.' },
    { key: 'enableSymbolicReduction', label: 'Symbolic reduction', type: 'boolean', defaultVal: 'false',
      description:
        'Take out of a block the variables that the model gives, such as an output of a CALL. Few blocks have any. Try '
        + 'Harder does it on a block that fails.' },
    { key: 'enableEquationScaling', label: 'Equation scaling', type: 'boolean', defaultVal: 'false',
      description:
        'Scale the equations of a Newton step. For a block with terms of very different sizes (an energy balance of 1E9 '
        + 'beside mole fractions of 1E-20). Try Harder does it on a block that fails.' },
    { key: 'enableScaling', label: 'Variable scaling', type: 'boolean', defaultVal: 'true',
      description: 'Scale the variables by their magnitude (Pa beside m³/kg).' },
  ],
};

const GROUPS = [...USER_GROUPS, EXPERT_GROUP];
const SHOWN_KEYS = new Set(GROUPS.flatMap((group) => group.fields.map((field) => field.key)));

/** The key that a line of coolsolve.conf sets, by its current name (a comment gives no key of the editor). */
function keyOf(line: string): string {
  const key = line.split('=')[0].trim();
  return key === 'multiStartNumCores' ? 'threads' : key;
}

/** The keys set in coolsolve.conf, with their values (a space at the end stays: one is being typed in a list). */
function parseConf(text: string): Map<string, string> {
  const map = new Map<string, string>();
  for (const line of text.split('\n')) {
    const eq = line.indexOf('=');
    if (eq < 0 || line.trim().startsWith('#')) continue;
    map.set(keyOf(line), line.substring(eq + 1).trimStart());
  }
  return map;
}

/** coolsolve.conf with `key = value`, or without the key when the value is empty; the other lines stay as they are. */
function withValue(text: string, key: string, value: string): string {
  const lines = (text.trimEnd() || '# CoolSolve configuration').split('\n');
  const at = lines.findIndex((line) => keyOf(line) === key);
  const kept = lines.filter((line) => keyOf(line) !== key);
  if (value !== '') kept.splice(at < 0 ? kept.length : at, 0, `${key} = ${value}`);
  return kept.join('\n') + '\n';
}

export default function ConfigEditor() {
  const conf = useModelStore((s) => s.conf);
  const setConf = useModelStore((s) => s.setConf);
  const [collapsed, setCollapsed] = useState<Set<string>>(new Set([EXPERT_GROUP.title]));

  const confMap = useMemo(() => parseConf(conf), [conf]);
  const notShown = [...confMap].filter(([key]) => !SHOWN_KEYS.has(key));

  const toggleGroup = useCallback((title: string) => {
    setCollapsed((prev) => {
      const next = new Set(prev);
      if (next.has(title)) next.delete(title);
      else next.add(title);
      return next;
    });
  }, []);

  const save = useCallback(
    (text: string) => {
      setConf(text);
      api.putConf(text).catch(() => {});
    },
    [setConf]
  );

  // The file before the typing in a field: each keystroke starts from it, so that a field that is emptied and typed again
  // keeps the place of its line, under its comment.
  const typing = useRef({ key: '', before: '', after: '' });
  const setValue = (key: string, value: string) => {
    const { key: typed, before, after } = typing.current;
    const from = typed === key && after === conf ? before : conf;
    typing.current = { key, before: from, after: withValue(from, key, value) };
    save(typing.current.after);
  };

  const renderInput = (field: ConfigField) => {
    const current = confMap.get(field.key) ?? '';
    const options = field.type === 'boolean' ? ['true', 'false'] : field.options;
    const onChange = (value: string) => setValue(field.key, value);
    if (!options) {
      return (
        <input
          type="text"
          className="config-input"
          value={current}
          placeholder={field.defaultVal}
          onChange={(e) => onChange(e.target.value)}
        />
      );
    }
    return (
      <ConfigSelect
        value={current.trim()}
        onChange={onChange}
        options={[
          { value: '', label: '— default —' },
          ...options.map((o) => ({ value: o, label: o })),
          // a value of coolsolve.conf that is not in the list (a tabular grid) stays shown
          ...(current && !options.includes(current.trim()) ? [{ value: current.trim(), label: current }] : []),
        ]}
      />
    );
  };

  return (
    <div className="config-editor">
      <div className="config-header">
        <span className="config-title">coolsolve.conf</span>
        <button className="toolbar-btn" onClick={() => save('')} title="Reset all to defaults">
          <RotateCcw size={14} /> Reset
        </button>
      </div>
      {GROUPS.map((group) => {
        const changed = group.fields.filter((field) => confMap.has(field.key)).length;
        return (
          <div key={group.title} className="config-group">
            <div className="config-group-header" onClick={() => toggleGroup(group.title)}>
              {collapsed.has(group.title) ? '▸' : '▾'} {group.title}
              {changed > 0 && <span className="config-field-default"> ({changed} set)</span>}
            </div>
            {!collapsed.has(group.title) && (
              <div className="config-group-body">
                {group.fields.map((field) => (
                  <div key={field.key} className={`config-field${field.type === 'list' ? ' config-field-wide' : ''}`}>
                    <label>
                      <span className="config-field-label">
                        {field.label}
                        <Tooltip content={field.description}>
                          <Info size={12} className="config-info-icon" />
                        </Tooltip>
                      </span>
                      <span className="config-field-default">default: {field.defaultVal}</span>
                    </label>
                    {renderInput(field)}
                  </div>
                ))}
              </div>
            )}
          </div>
        );
      })}
      {notShown.length > 0 && (
        <div className="config-group-body config-field-default">
          Other lines of the file, not edited here:
          {notShown.map(([key, value]) => (
            <div key={key} className="config-field">
              <span>{key} = {value}</span>
              <button className="toolbar-btn" onClick={() => setValue(key, '')} title={`Remove ${key} from the file`}>
                <X size={12} />
              </button>
            </div>
          ))}
        </div>
      )}
    </div>
  );
}
