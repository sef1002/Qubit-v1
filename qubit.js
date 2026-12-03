/* Single-qubit physics for the qubit lab. No DOM, so it can be tested in node:
     node test/qubit.test.js
   Units: time in microseconds, angular rates in rad/µs (a frequency of 1 MHz is 2π rad/µs).
   State: Bloch vector r = (x, y, z). z = +1 is |0>, z = -1 is |1>; P1 = (1 - z)/2. */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.Qubit = factory();
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  const TWO_PI = 2 * Math.PI;

  /* ---------- Bloch equations: dr/dt = M r + b ----------
     drive along x with Rabi rate Om, detuning De, relaxation T1, dephasing T2 (T2 <= 2 T1) */
  function affine(Om, De, T1, T2) {
    const g1 = isFinite(T1) ? 1 / T1 : 0, g2 = isFinite(T2) ? 1 / T2 : 0;
    return new Float64Array([-g2, -De, 0, 0,
                              De, -g2, -Om, 0,
                              0, Om, -g1, g1,
                              0, 0, 0, 0]);
  }
  function matmul4(a, b) {
    const c = new Float64Array(16);
    for (let i = 0; i < 4; i++) for (let k = 0; k < 4; k++) {
      const v = a[i * 4 + k]; if (v === 0) continue;
      for (let j = 0; j < 4; j++) c[i * 4 + j] += v * b[k * 4 + j];
    }
    return c;
  }
  /* exact propagator exp(A t) for the affine system, by scaling and squaring */
  function expm4(A, t) {
    let nrm = 0;
    for (let i = 0; i < 4; i++) { let s = 0; for (let j = 0; j < 4; j++) s += Math.abs(A[i * 4 + j]); nrm = Math.max(nrm, s); }
    nrm *= Math.abs(t);
    const sq = Math.max(0, Math.ceil(Math.log2(Math.max(nrm, 1e-300))) + 1), sc = t / Math.pow(2, sq);
    const X = A.map(v => v * sc);
    let E = new Float64Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]), term = E;
    for (let k = 1; k <= 14; k++) { term = matmul4(term, X).map(v => v / k); E = E.map((v, i) => v + term[i]); }
    for (let i = 0; i < sq; i++) E = matmul4(E, E);
    return E;
  }
  const propagator = (Om, De, T1, T2, t) => expm4(affine(Om, De, T1, T2), t);
  function apply(P, r) {
    return [P[0] * r[0] + P[1] * r[1] + P[2] * r[2] + P[3],
            P[4] * r[0] + P[5] * r[1] + P[6] * r[2] + P[7],
            P[8] * r[0] + P[9] * r[1] + P[10] * r[2] + P[11]];
  }
  /* RK4, the "numerical solver" the figure animates; the exact propagator is the check */
  function rk4(Om, De, T1, T2, r0, tEnd, n) {
    const A = affine(Om, De, T1, T2), h = tEnd / n;
    const f = r => [A[0] * r[0] + A[1] * r[1] + A[2] * r[2] + A[3], A[4] * r[0] + A[5] * r[1] + A[6] * r[2] + A[7], A[8] * r[0] + A[9] * r[1] + A[10] * r[2] + A[11]];
    const t = new Float64Array(n + 1), x = new Float64Array(n + 1), y = new Float64Array(n + 1), z = new Float64Array(n + 1);
    let r = r0.slice(); x[0] = r[0]; y[0] = r[1]; z[0] = r[2];
    for (let i = 1; i <= n; i++) {
      const k1 = f(r), k2 = f(r.map((v, j) => v + h / 2 * k1[j])), k3 = f(r.map((v, j) => v + h / 2 * k2[j])), k4 = f(r.map((v, j) => v + h * k3[j]));
      r = r.map((v, j) => v + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]));
      t[i] = i * h; x[i] = r[0]; y[i] = r[1]; z[i] = r[2];
    }
    return { t, x, y, z };
  }
  /* undamped Rabi formula, the textbook result */
  function rabiP1(Om, De, t) {
    const W2 = Om * Om + De * De; if (W2 === 0) return 0;
    return (Om * Om / W2) * Math.pow(Math.sin(0.5 * Math.sqrt(W2) * t), 2);
  }

  /* ---------- Ramsey and echo sequences with real (finite-length) pulses ----------
     par: { OmP (pulse Rabi rate), T1, T2, delta (detuning), sigma (quasi-static detuning spread) } */
  function gaussNodes(sigma) {
    if (!(sigma > 0)) return [{ xi: 0, w: 1 }];
    const out = []; let s = 0;
    for (let xi = -4.4; xi <= 4.4001; xi += 0.4) { const w = Math.exp(-xi * xi / 2); out.push({ xi, w }); s += w; }
    out.forEach(o => o.w /= s);
    return out;
  }
  function free(r, d, T1, T2, tau) {
    const e2 = isFinite(T2) ? Math.exp(-tau / T2) : 1, e1 = isFinite(T1) ? Math.exp(-tau / T1) : 1, c = Math.cos(d * tau), s = Math.sin(d * tau);
    return [e2 * (r[0] * c - r[1] * s), e2 * (r[0] * s + r[1] * c), 1 + (r[2] - 1) * e1];
  }
  function sequenceP1(par, taus, kind) {
    const out = new Float64Array(taus.length), nodes = gaussNodes(par.sigma);
    nodes.forEach(nd => {
      const d = par.delta + nd.xi * (par.sigma || 0);
      const P2 = propagator(par.OmP, d, par.T1, par.T2, (Math.PI / 2) / par.OmP);
      const Pp = propagator(par.OmP, d, par.T1, par.T2, Math.PI / par.OmP);
      for (let i = 0; i < taus.length; i++) {
        let r = apply(P2, [0, 0, 1]);
        if (kind === 'echo') { r = free(r, d, par.T1, par.T2, taus[i] / 2); r = apply(Pp, r); r = free(r, d, par.T1, par.T2, taus[i] / 2); }
        else r = free(r, d, par.T1, par.T2, taus[i]);
        r = apply(P2, r);
        out[i] += nd.w * (1 - r[2]) / 2;
      }
    });
    return out;
  }
  /* the textbook formulas (instant pulses) */
  function idealP1(par, taus, kind) {
    return Float64Array.from(taus, tau => kind === 'echo'
      ? 0.5 * (1 - Math.exp(-tau / par.T2))
      : 0.5 * (1 + Math.exp(-tau / par.T2 - 0.5 * Math.pow((par.sigma || 0) * tau, 2)) * Math.cos(par.delta * tau)));
  }

  /* ---------- fitting: P(t) = c + e^{-t/T} (A cos wt + B sin wt)   [Ramsey]
                          P(t) = c + a e^{-t/T}                      [echo]
     variable projection: for a given (T, w) the rest is linear least squares ---------- */
  function solve(Mx, v) {                       // Gaussian elimination, partial pivoting
    const n = v.length, A = Mx.map((r, i) => r.concat([v[i]]));
    for (let i = 0; i < n; i++) {
      let p = i; for (let k = i + 1; k < n; k++) if (Math.abs(A[k][i]) > Math.abs(A[p][i])) p = k;
      [A[i], A[p]] = [A[p], A[i]];
      if (Math.abs(A[i][i]) < 1e-300) A[i][i] = 1e-300;
      for (let k = i + 1; k < n; k++) { const f = A[k][i] / A[i][i]; for (let j = i; j <= n; j++) A[k][j] -= f * A[i][j]; }
    }
    const x = new Array(n).fill(0);
    for (let i = n - 1; i >= 0; i--) { let s = A[i][n]; for (let j = i + 1; j < n; j++) s -= A[i][j] * x[j]; x[i] = s / A[i][i]; }
    return x;
  }
  function inverse(Mx) {
    const n = Mx.length, cols = [];
    for (let j = 0; j < n; j++) cols.push(solve(Mx, Array.from({ length: n }, (_, i) => (i === j ? 1 : 0))));
    return Mx.map((_, i) => cols.map(c => c[i]));
  }
  function basis(taus, T, w, osc) {
    const n = taus.length, cols = [new Float64Array(n).fill(1), new Float64Array(n)];
    for (let i = 0; i < n; i++) cols[1][i] = Math.exp(-taus[i] / T) * (osc ? Math.cos(w * taus[i]) : 1);
    if (osc) { const s = new Float64Array(n); for (let i = 0; i < n; i++) s[i] = Math.exp(-taus[i] / T) * Math.sin(w * taus[i]); cols.push(s); }
    return cols;
  }
  function lsq(cols, y) {
    const k = cols.length, n = y.length, N = [], b = [];
    for (let i = 0; i < k; i++) { N.push(new Array(k).fill(0)); b.push(0); for (let j = 0; j < k; j++) { let s = 0; for (let m = 0; m < n; m++) s += cols[i][m] * cols[j][m]; N[i][j] = s + (i === j ? 1e-12 : 0); } for (let m = 0; m < n; m++) b[i] += cols[i][m] * y[m]; }
    const co = solve(N, b); let ss = 0;
    for (let m = 0; m < n; m++) { let v = 0; for (let i = 0; i < k; i++) v += co[i] * cols[i][m]; ss += (y[m] - v) * (y[m] - v); }
    return { co, ss };
  }
  function nelderMead(f, x0, step, iters) {
    const n = x0.length, S = [x0.slice()];
    for (let i = 0; i < n; i++) { const p = x0.slice(); p[i] += step[i]; S.push(p); }
    let F = S.map(f);
    for (let it = 0; it < iters; it++) {
      const idx = S.map((_, i) => i).sort((a, b) => F[a] - F[b]); const Ss = idx.map(i => S[i]), Fs = idx.map(i => F[i]);
      for (let i = 0; i <= n; i++) { S[i] = Ss[i]; F[i] = Fs[i]; }
      if (Math.abs(F[n] - F[0]) < 1e-14 * (1 + Math.abs(F[0]))) break;
      const c = new Array(n).fill(0); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) c[j] += S[i][j] / n;
      const mv = (a, b, t) => a.map((v, j) => v + t * (b[j] - v));
      const xr = mv(c, S[n], -1), fr = f(xr);
      if (fr < F[0]) { const xe = mv(c, S[n], -2), fe = f(xe); if (fe < fr) { S[n] = xe; F[n] = fe; } else { S[n] = xr; F[n] = fr; } }
      else if (fr < F[n - 1]) { S[n] = xr; F[n] = fr; }
      else {
        const xc = fr < F[n] ? mv(c, xr, 0.5) : mv(c, S[n], 0.5), fc = f(xc);
        if (fc < Math.min(fr, F[n])) { S[n] = xc; F[n] = fc; }
        else for (let i = 1; i <= n; i++) { S[i] = mv(S[0], S[i], 0.5); F[i] = f(S[i]); }
      }
    }
    let b = 0; for (let i = 1; i <= n; i++) if (F[i] < F[b]) b = i;
    return { x: S[b], f: F[b] };
  }
  function fitDecay(taus, ys, osc, o) {
    o = o || {};
    const n = taus.length, span = taus[n - 1] - taus[0] || 1;
    let dmin = Infinity; for (let i = 1; i < n; i++) dmin = Math.min(dmin, taus[i] - taus[i - 1]);
    const wmax = osc ? Math.PI / dmin : 0, nW = o.nW || 64, nT = o.nT || 16;
    const lo = Math.log(0.03 * span), hi = Math.log(30 * span);
    const cost = (lt, w) => (lt < Math.log(0.005 * span) || lt > Math.log(300 * span) || (osc && (w < 0 || w > 1.5 * wmax))) ? Infinity : lsq(basis(taus, Math.exp(lt), w, osc), ys).ss;
    let best = { c: Infinity, lt: 0, w: 0 };
    for (let a = 0; a < nT; a++) {
      const lt = lo + (hi - lo) * a / (nT - 1);
      if (osc) for (let b = 1; b <= nW; b++) { const w = wmax * b / nW, c = cost(lt, w); if (c < best.c) best = { c, lt, w }; }
      else { const c = cost(lt, 0); if (c < best.c) best = { c, lt, w: 0 }; }
    }
    const r = osc ? nelderMead(v => cost(v[0], v[1]), [best.lt, best.w], [0.3, wmax / nW], 120) : nelderMead(v => cost(v[0], 0), [best.lt], [0.3], 60);
    const lt = r.x[0], w = osc ? r.x[1] : 0, T = Math.exp(lt), L = lsq(basis(taus, T, w, osc), ys);
    // covariance from the Jacobian
    const p = osc ? 5 : 3; let sigmaT = NaN;
    if (n > p) {
      const J = [];
      for (let i = 0; i < n; i++) {
        const e = Math.exp(-taus[i] / T);
        if (osc) { const c = Math.cos(w * taus[i]), s = Math.sin(w * taus[i]), A = L.co[1], B = L.co[2]; J.push([1, e * c, e * s, e * (taus[i] / (T * T)) * (A * c + B * s), e * taus[i] * (-A * s + B * c)]); }
        else J.push([1, e, L.co[1] * e * taus[i] / (T * T)]);
      }
      const N = Array.from({ length: p }, (_, a) => Array.from({ length: p }, (_, b) => { let s = 0; for (let i = 0; i < n; i++) s += J[i][a] * J[i][b]; return s + (a === b ? 1e-12 : 0); }));
      const inv = inverse(N), s2 = L.ss / (n - p), vT = inv[osc ? 3 : 2][osc ? 3 : 2] * s2;
      sigmaT = vT > 0 ? Math.sqrt(vT) : NaN;
    }
    const ok = isFinite(T) && T > 0.006 * span && T < 250 * span;
    return { T, sigmaT, omega: w, c: L.co[0], A: L.co[1], B: osc ? L.co[2] : 0, ss: L.ss, ok,
      model: t => L.co[0] + Math.exp(-t / T) * (L.co[1] * (osc ? Math.cos(w * t) : 1) + (osc ? L.co[2] * Math.sin(w * t) : 0)) };
  }

  /* ---------- shot noise and Monte Carlo ---------- */
  function mulberry32(a) { return function () { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  function binomial(rng, n, p) { let k = 0; for (let i = 0; i < n; i++) if (rng() < p) k++; return k; }
  function measure(rng, P, shots) { return Float64Array.from(P, p => binomial(rng, shots, Math.min(1, Math.max(0, p))) / shots); }
  function delays(n, tmax) { return Float64Array.from({ length: n }, (_, i) => tmax * (i + 1) / n); }
  function monteCarlo(o) {
    const rng = mulberry32(o.seed || 1), taus = o.taus, osc = o.kind !== 'echo', P = idealP1(o.par, taus, o.kind);
    const Ts = []; let fails = 0, cover = 0, cn = 0;
    for (let t = 0; t < o.trials; t++) {
      const f = fitDecay(taus, measure(rng, P, o.shots), osc, { nW: 32, nT: 10 });
      if (!f.ok) { fails++; continue; }
      Ts.push(f.T);
      if (isFinite(f.sigmaT)) { cn++; if (Math.abs(f.T - o.par.T2) < f.sigmaT) cover++; }
    }
    // robust summary: heavy tails appear when the fit is poorly constrained, so use percentiles
    Ts.sort((a, b) => a - b);
    const n = Ts.length, qt = p => n ? Ts[Math.min(n - 1, Math.max(0, Math.round(p * (n - 1))))] : NaN;
    const med = qt(0.5), spread = (qt(0.8413) - qt(0.1587)) / 2;
    return { n, fails, median: med, spread, relStd: spread / o.par.T2, relBias: (med - o.par.T2) / o.par.T2, coverage: cn ? cover / cn : NaN };
  }

  return { TWO_PI, affine, expm4, propagator, apply, rk4, rabiP1, gaussNodes, sequenceP1, idealP1, fitDecay, mulberry32, measure, delays, monteCarlo };
});
