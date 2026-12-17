// Inference for the CoMIR-style encoders trained by train_comir.py (plain JS, no libraries).
// Usage: rb = comirEncode(W.bsd, bsdImage); ra = comirEncode(W.afm, afmImage);
//        C.nccRegister([rb], ra, { blur: 0, highpass: 0 })  -> offset of the AFM
import * as C from '../../site/workbench/core.js';
const N = C.N;
export function comirEncode(Wt, img) {
  const lo = C.blur(img, 16); let x = img.map((v, i) => v - lo[i]); const st = C.stats(x); x = x.map(v => (v - st.mean) / (st.std || 1));
  let chans = [Float32Array.from(x)];
  const layers = [['l.0', 1], ['l.1', 2], ['l.2', 4], ['l.3', 0]];
  for (let li = 0; li < 4; li++) {
    const [nm, dil] = layers[li], w = Wt[nm + '.weight'], b = Wt[nm + '.bias'], cout = w.length, cin = w[0].length, k = w[0][0].length;
    const out = [];
    for (let o = 0; o < cout; o++) {
      const a = new Float32Array(N * N).fill(b[o]);
      for (let ci = 0; ci < cin; ci++) { const src = chans[ci];
        for (let ky = 0; ky < k; ky++) for (let kx = 0; kx < k; kx++) { const wv = w[o][ci][ky][kx]; if (!wv) continue;
          const oy = (ky - (k >> 1)) * (dil || 1), ox = (kx - (k >> 1)) * (dil || 1);
          for (let y = Math.max(0, -oy); y < Math.min(N, N - oy); y++) { const r0 = y * N, s0 = (y + oy) * N + ox;
            for (let xx = Math.max(0, -ox); xx < Math.min(N, N - ox); xx++) a[r0 + xx] += wv * src[s0 + xx]; } } }
      if (li < 3) for (let i = 0; i < N * N; i++) if (a[i] < 0) a[i] = 0;
      out.push(a);
    }
    chans = out;
  }
  return chans[0];
}
