// Benchmark the browser workbench's algorithms (site/workbench/core.js) on synthetic phantoms:
// accuracy against the injected offsets and run time, old settings vs current defaults.
//   node tools/bench_workbench.mjs
import * as C from '../site/workbench/core.js';
const n = C.N, rnd = C.rng(99), rows = {};
const add = (k, e, t) => { (rows[k] ??= { e: [], t: [] }).e.push(e); rows[k].t.push(t); };
const time = f => { const t = performance.now(), v = f(); return [v, performance.now() - t]; };
const variants = {
  'phase corr., 20x DFT upsampling (old)': { upsample: 20, refine: false },
  'phase corr. + Gauss-Newton on raw pixels': { refineHighpass: 0 },
  'phase corr. + Gauss-Newton, 6 px high-pass (current)': {},
};
for (let s = 1; s <= 10; s++) for (const zLeak of [0, 0.03]) {
  const sh = [(rnd() - 0.5) * 30, (rnd() - 0.5) * 30], es = [(rnd() - 0.5) * 12, (rnd() - 0.5) * 12];
  const P = C.phantom(s, { shift: sh, edsShift: es, zLeak }), ch = P.channels;
  const [B, tb] = time(() => C.bsdSeparate(ch.BSD_A, ch.BSD_B, ch.BSD_C, ch.BSD_D));
  add('BSD height (bsdSeparate)', 1 - C.pearson(B.height, C.planeLevel(P.truth.height), C.interiorMask(0, 0)), tb);
  const afm = C.planeLevel(ch.AFM_height);
  for (const [k, o] of Object.entries(variants)) {
    const [a, ta] = time(() => C.phaseCorrelate(B.height, afm, n, o));
    add('AFM  ' + k, Math.hypot(a.dx - sh[0], a.dy - sh[1]), ta);
    const [e, te] = time(() => C.phaseCorrelate(B.comp, ch.EDS_Cu, n, o));
    add('EDS  ' + k, Math.hypot(e.dx - es[0], e.dy - es[1]), te);
  }
}
const mean = a => a.reduce((x, y) => x + y, 0) / a.length;
console.log('20 phantoms (10 seeds x with/without composition leak), 256 px grid');
for (const [k, v] of Object.entries(rows))
  console.log(k.padEnd(62), k.startsWith('BSD') ? `1 - r vs true height ${mean(v.e).toExponential(2)}` : `error mean ${mean(v.e).toFixed(3)} px, max ${Math.max(...v.e).toFixed(3)} px`, `  ${mean(v.t).toFixed(0)} ms`);
