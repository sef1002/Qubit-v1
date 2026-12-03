// Run with:  node test/qubit.test.js
const Q = require('../qubit.js');
let failed = 0;
function check(name, ok, info) { console.log((ok ? 'ok   ' : 'FAIL ') + name + (info ? '  (' + info + ')' : '')); if (!ok) failed++; }
const TAU = 2 * Math.PI;

// 1. exact propagator vs RK4 (they solve the same Bloch equations two ways)
{
  const Om = TAU * 1.3, De = TAU * 0.7, T1 = 8, T2 = 5, r0 = [0, 0, 1], tEnd = 12;
  const tr = Q.rk4(Om, De, T1, T2, r0, tEnd, 6000);
  let err = 0;
  for (let i = 0; i <= 6000; i += 250) { const r = Q.apply(Q.propagator(Om, De, T1, T2, tr.t[i]), r0); err = Math.max(err, Math.abs(r[0] - tr.x[i]), Math.abs(r[1] - tr.y[i]), Math.abs(r[2] - tr.z[i])); }
  check('RK4 matches the exact matrix-exponential solution', err < 1e-7, 'max error ' + err.toExponential(1));
}
// 2. undamped: generalised Rabi formula, and |r| is conserved
{
  const Om = TAU * 1.0, De = TAU * 0.6; let e = 0, nrm = 0;
  for (let t = 0; t <= 6; t += 0.37) { const r = Q.apply(Q.propagator(Om, De, Infinity, Infinity, t), [0, 0, 1]); e = Math.max(e, Math.abs((1 - r[2]) / 2 - Q.rabiP1(Om, De, t))); nrm = Math.max(nrm, Math.abs(Math.hypot(...r) - 1)); }
  check('undamped evolution reproduces P1 = (Om^2/W^2) sin^2(Wt/2)', e < 1e-12, e.toExponential(1));
  check('Bloch vector length is conserved without decay', nrm < 1e-12, nrm.toExponential(1));
}
// 3. relaxation: T1 on z, T2 on the transverse part
{
  const T1 = 8, T2 = 5, t = 3.1;
  const r = Q.apply(Q.propagator(0, 0, T1, T2, t), [0, 0, -1]);
  check('T1: z(t) = 1 - 2 e^{-t/T1} from |1>', Math.abs(r[2] - (1 - 2 * Math.exp(-t / T1))) < 1e-12);
  const q = Q.apply(Q.propagator(0, 0, T1, T2, t), [1, 0, 0]);
  check('T2: transverse part decays as e^{-t/T2}', Math.abs(q[0] - Math.exp(-t / T2)) < 1e-12);
}
// 4. Ramsey and echo: simulation with real pulses vs the textbook formulas
{
  const par = { OmP: TAU * 25, T1: 8, T2: 5, delta: TAU * 0.3, sigma: 0 }, taus = Q.delays(40, 15);
  // a finite pi/2 pulse of length tp acts like 2 tp / pi of extra free evolution; two of them add 4 tp / pi
  const tp = (Math.PI / 2) / par.OmP, shift = 4 * tp / Math.PI, tausEff = taus.map(t => t + shift);
  const raw = Q.sequenceP1(par, taus, 'ramsey'), rawIdeal = Q.idealP1(par, taus, 'ramsey');
  let e0 = 0; for (let i = 0; i < raw.length; i++) e0 = Math.max(e0, Math.abs(raw[i] - rawIdeal[i]));
  console.log('     (instant-pulse formula differs from finite pulses by up to ' + e0.toExponential(1) + ' before correcting for pulse length)');
  for (const kind of ['ramsey', 'echo']) {
    const a = Q.sequenceP1(par, taus, kind), b = Q.idealP1(par, kind === 'ramsey' ? tausEff : taus, kind);
    let e = 0; for (let i = 0; i < a.length; i++) e = Math.max(e, Math.abs(a[i] - b[i]));
    check(kind + ': finite-pulse simulation matches the formula', e < (kind === 'echo' ? 4e-3 : 2e-3), 'max difference ' + e.toExponential(1));
  }
  const p2 = Object.assign({}, par, { sigma: TAU * 0.15 });
  const a = Q.sequenceP1(p2, taus, 'ramsey'), b = Q.idealP1(p2, tausEff, 'ramsey');
  let e = 0; for (let i = 0; i < a.length; i++) e = Math.max(e, Math.abs(a[i] - b[i]));
  // the remaining ~8e-3 is real physics: a detuned pulse tilts its axis, so relaxed z leaks into the readout
  check('Ramsey with quasi-static detuning: Gaussian envelope formula (to 1%)', e < 1e-2, e.toExponential(1));
  const ec0 = Q.sequenceP1(par, taus, 'echo'), ec1 = Q.sequenceP1(p2, taus, 'echo');
  let d = 0; for (let i = 0; i < ec0.length; i++) d = Math.max(d, Math.abs(ec0[i] - ec1[i]));
  check('echo cancels the quasi-static detuning', d < 6e-3, d.toExponential(1));
}
// 5. fit recovers noiseless parameters
{
  const par = { T2: 5, delta: TAU * 0.3, sigma: 0 }, taus = Q.delays(25, 15);
  let f = Q.fitDecay(taus, Q.idealP1(par, taus, 'ramsey'), true);
  check('Ramsey fit: T2 from noiseless data', Math.abs(f.T - 5) < 1e-4 && Math.abs(f.omega - par.delta) < 1e-4, f.T.toFixed(5) + ' µs, ' + (f.omega / TAU).toFixed(5) + ' MHz');
  f = Q.fitDecay(taus, Q.idealP1(par, taus, 'echo'), false);
  check('echo fit: T2 from noiseless data', Math.abs(f.T - 5) < 1e-4, f.T.toFixed(5));
}
// 6. Monte Carlo: how the error of T2 scales
{
  const par = { T2: 5, delta: TAU * 0.3, sigma: 0 }, taus = Q.delays(25, 15), t0 = Date.now(), res = [];
  for (const shots of [25, 100, 400]) res.push(Q.monteCarlo({ kind: 'ramsey', par, taus, shots, trials: 200, seed: 7 }));
  console.log('     ' + res.map((r, i) => ['25', '100', '400'][i] + ' shots: rel. std ' + r.relStd.toFixed(4) + ', bias ' + r.relBias.toFixed(4) + ', fails ' + r.fails + ', 1-sigma coverage ' + r.coverage.toFixed(2)).join('\n     ') + '\n     (' + (Date.now() - t0) + ' ms)');
  const slope = Math.log(res[2].relStd / res[0].relStd) / Math.log(400 / 25);
  check('error of T2 falls as 1/sqrt(shots)', Math.abs(slope + 0.5) < 0.2, 'log-log slope ' + slope.toFixed(2) + ' (steeper than -1/2 at few shots, where the fit is poor)');
  check('fit uncertainty is honest (about 68% inside 1 sigma)', res.every(r => r.coverage > 0.58 && r.coverage < 0.78), res.map(r => r.coverage.toFixed(2)).join(', '));
  check('no meaningful bias at 400 shots', Math.abs(res[2].relBias) < 0.01, res[2].relBias.toFixed(4));
}
console.log(failed ? '\n' + failed + ' check(s) failed' : '\nall checks passed');
process.exit(failed ? 1 : 0);
