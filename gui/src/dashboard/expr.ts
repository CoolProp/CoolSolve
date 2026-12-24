/**
 * Safe expression compiler for dashboard bindings (no `eval`, CSP-safe).
 *
 * Supports numbers, case-insensitive variable names (including array elements
 * like `h[3]` or `A[1,2]`), `+ - * / ^`, comparisons `< <= > >= == !=`,
 * boolean `&& || !`, parentheses, `pi`, and built-in math functions with
 * trigonometric functions in degrees (matching CoolSolve).
 */

type EvalLookup = (name: string) => number;
type CompiledFn = (lookup: EvalLookup) => number;

export interface CompiledExpression {
  fn: CompiledFn;
  names: string[];
}

const FUNCS: Record<string, (...args: number[]) => number> = {
  abs: Math.abs,
  sqrt: Math.sqrt,
  exp: Math.exp,
  ln: Math.log,
  log10: Math.log10,
  min: Math.min,
  max: Math.max,
  floor: Math.floor,
  round: Math.round,
  sin: (d) => Math.sin((d * Math.PI) / 180),
  cos: (d) => Math.cos((d * Math.PI) / 180),
  tan: (d) => Math.tan((d * Math.PI) / 180),
  clamp: (x, a, b) => Math.min(Math.max(x, a), b),
};

const TOKEN_RE =
  /\s*((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z_][A-Za-z0-9_$#]*(?:\[\s*-?\d+(?:\s*,\s*-?\d+)*\s*\])?|&&|\|\||[<>!=]=|[-+*/^(),<>!])/g;

/** Split a list of expressions or names at its top-level commas only: `min(y, 10), T[1,2]`. */
export function splitList(src: string): string[] {
  const parts = [''];
  let depth = 0;
  for (const c of src) {
    if (c === '(' || c === '[') depth++;
    else if (c === ')' || c === ']') depth--;
    if (c === ',' && depth === 0) parts.push('');
    else parts[parts.length - 1] += c;
  }
  return parts.map((s) => s.trim());
}

/** Compile an expression string into an evaluator and list of referenced variable names. */
export function compileExpression(src: string): CompiledExpression {
  const toks = src.match(TOKEN_RE) ?? [];
  if (toks.join('').replace(/\s/g, '') !== src.replace(/\s/g, '')) {
    throw new Error(`cannot read "${src}"`);
  }
  let i = 0;
  const names = new Set<string>();
  const peek = () => (toks[i] ?? '').trim();
  const next = () => (toks[i++] ?? '').trim();
  const expect = (t: string) => {
    if (next() !== t) throw new Error(`"${t}" expected in "${src}"`);
  };

  const bin = (
    sub: () => CompiledFn,
    ops: Record<string, (a: number, b: number) => number>,
  ): (() => CompiledFn) => {
    return () => {
      let a = sub();
      while (ops[peek()]) {
        const opFn = ops[next()];
        const l = a;
        const r = sub();
        a = (c) => opFn(l(c), r(c));
      }
      return a;
    };
  };

  let orExpr: () => CompiledFn;

  const atom = (): CompiledFn => {
    const t = next();
    if (t === '(') {
      const e = orExpr();
      expect(')');
      return e;
    }
    if (/^[\d.]/.test(t)) {
      const v = parseFloat(t);
      return () => v;
    }
    if (/^[A-Za-z_]/.test(t)) {
      if (peek() === '(') {
        const f = FUNCS[t.toLowerCase()];
        if (!f) throw new Error(`unknown function ${t}() in "${src}"`);
        next();
        const args: CompiledFn[] = [];
        if (peek() !== ')') {
          args.push(orExpr());
          while (peek() === ',') {
            next();
            args.push(orExpr());
          }
        }
        expect(')');
        return (c) => f(...args.map((a) => a(c)));
      }
      if (t.toLowerCase() === 'pi') return () => Math.PI;
      const cleanName = t.replace(/\s+/g, '');
      names.add(cleanName);
      return (c) => c(cleanName);
    }
    throw new Error(`unexpected "${t}" in "${src}"`);
  };

  const unary = (): CompiledFn => {
    if (peek() === '-') {
      next();
      const e = unary();
      return (c) => -e(c);
    }
    if (peek() === '+') {
      next();
      return unary();
    }
    if (peek() === '!') {
      next();
      const e = unary();
      return (c) => (e(c) ? 0 : 1);
    }
    const a = atom();
    if (peek() === '^') {
      next();
      const b = unary();
      return (c) => Math.pow(a(c), b(c));
    }
    return a;
  };

  const mul = bin(unary, { '*': (a, b) => a * b, '/': (a, b) => a / b });
  const add = bin(mul, { '+': (a, b) => a + b, '-': (a, b) => a - b });
  const cmp = bin(add, {
    '<': (a, b) => +(a < b),
    '>': (a, b) => +(a > b),
    '<=': (a, b) => +(a <= b),
    '>=': (a, b) => +(a >= b),
    '==': (a, b) => +(a === b),
    '!=': (a, b) => +(a !== b),
  });
  const and = bin(cmp, { '&&': (a, b) => +(Boolean(a) && Boolean(b)) });
  orExpr = bin(and, { '||': (a, b) => +(Boolean(a) || Boolean(b)) });

  const fn = orExpr();
  if (i < toks.length) throw new Error(`unexpected "${peek()}" in "${src}"`);
  return { fn, names: [...names] };
}
