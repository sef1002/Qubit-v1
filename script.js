/* Qubit Lab: interface and figures. The physics lives in qubit.js. */
(function () {
  'use strict';
  const TAU = 2 * Math.PI, TMAX = 12, NSTEP = 4000, PULSE_MHZ = 25;
  const $ = id => document.getElementById(id);
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  let C = {};
  function readColors() {
    C = { plate: css('--plate'), ink: css('--ink'), muted: css('--muted'), dim: css('--dim'), rule: css('--rule'), strong: css('--rule-strong'),
      out: css('--out'), cut: css('--cut'), mask: css('--mask'), grid: css('--grid'), gridStrong: css('--grid-strong') };
  }
  readColors();
  const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, sans-serif';

  const S = { fr: 1, dl: 0, t1: 8, t2: 5, spd: 1, seq: 'ramsey', rd: 0.3, qs: 0, shots: 100, npts: 25, tw: 3, seed: 1,
    t: 0, playing: true, az: -0.62, el: 0.42, traj: null, exp: null, mc: null, mcStamp: '', mcRunning: false, mcToken: 0 };

  /* ---------- helpers ---------- */
  function niceStep(span, target) { const raw = span / target, p = Math.pow(10, Math.floor(Math.log10(raw))), m = raw / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p; }
  function ticks(lo, hi, target) { const st = niceStep(hi - lo, target), out = []; for (let v = Math.ceil(lo / st - 1e-9) * st; v <= hi + 1e-9; v += st) out.push(Math.abs(v) < st * 1e-9 ? 0 : +v.toPrecision(12)); return out; }
  const fmtNum = v => (Math.abs(v) < 1e-9 ? '0' : String(+v.toPrecision(3)));
  const fmtT = v => (+v.toPrecision(3)) + ' µs';
  function figure(canvas, draw) {
    const f = { canvas, w: 0, h: 0, dpr: 1, ctx: canvas.getContext('2d') };
    f.draw = function () {
      const dpr = Math.min(window.devicePixelRatio || 1, 3), w = canvas.clientWidth, h = canvas.clientHeight;
      if (!w || !h) return;
      if (w !== f.w || h !== f.h || dpr !== f.dpr) { f.w = w; f.h = h; f.dpr = dpr; canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
      f.ctx.setTransform(dpr, 0, 0, dpr, 0, 0); f.ctx.clearRect(0, 0, w, h); draw(f.ctx, w, h, f);
    };
    new ResizeObserver(f.draw).observe(canvas);
    return f;
  }
  function panel(box, r) {
    const lx = r.xlog ? Math.log10 : (v => v), ly = r.ylog ? Math.log10 : (v => v);
    return Object.assign({}, box, r, {
      px: v => box.x + (lx(v) - lx(r.x0)) / (lx(r.x1) - lx(r.x0)) * box.w,
      py: v => box.y + box.h - (ly(v) - ly(r.y0)) / (ly(r.y1) - ly(r.y0)) * box.h });
  }
  function frame(ctx, P, xt, yt, o) {
    o = o || {};
    ctx.save(); ctx.lineWidth = 1; ctx.font = '11px ' + SANS; ctx.fillStyle = C.muted; ctx.textBaseline = 'middle'; ctx.textAlign = 'right';
    yt.forEach(v => { const y = Math.round(P.py(v)) + 0.5; ctx.strokeStyle = v === 0 ? C.gridStrong : C.grid; ctx.beginPath(); ctx.moveTo(P.x, y); ctx.lineTo(P.x + P.w, y); ctx.stroke(); ctx.fillText((o.fy || fmtNum)(v), P.x - 7, y); });
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    xt.forEach(v => { const x = Math.round(P.px(v)) + 0.5; ctx.strokeStyle = C.grid; ctx.beginPath(); ctx.moveTo(x, P.y); ctx.lineTo(x, P.y + P.h); ctx.stroke(); if (o.xlabels !== false) ctx.fillText((o.fx || fmtNum)(v), x, P.y + P.h + 6); });
    ctx.strokeStyle = C.strong; ctx.strokeRect(P.x + 0.5, P.y + 0.5, P.w - 1, P.h - 1); ctx.restore();
  }
  function label(ctx, text, x, y, color, align, size) { ctx.save(); ctx.font = (size || 12) + 'px ' + SANS; ctx.fillStyle = color || C.muted; ctx.textAlign = align || 'left'; ctx.textBaseline = 'alphabetic'; ctx.fillText(text, x, y); ctx.restore(); }
  function line(ctx, P, xs, ys, color, lw, dash) {
    ctx.save(); ctx.beginPath(); ctx.rect(P.x, P.y, P.w, P.h); ctx.clip(); ctx.strokeStyle = color; ctx.lineWidth = lw; ctx.lineJoin = 'round'; if (dash) ctx.setLineDash(dash);
    ctx.beginPath(); for (let i = 0; i < xs.length; i++) { const x = P.px(xs[i]), y = P.py(ys[i]); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); } ctx.stroke(); ctx.restore();
  }

  /* ---------- Figure 1: Bloch sphere and Rabi curve ---------- */
  function buildTraj() {
    const Om = TAU * S.fr, De = TAU * S.dl;
    S.traj = Qubit.rk4(Om, De, S.t1, S.t2, [0, 0, 1], TMAX, NSTEP);
    // solver check against the exact propagator
    let err = 0;
    for (let i = 0; i <= NSTEP; i += 100) { const r = Qubit.apply(Qubit.propagator(Om, De, S.t1, S.t2, S.traj.t[i]), [0, 0, 1]); err = Math.max(err, Math.abs(r[0] - S.traj.x[i]), Math.abs(r[1] - S.traj.y[i]), Math.abs(r[2] - S.traj.z[i])); }
    S.solverErr = err;
    const xs = [], ys = [];
    for (let i = 0; i <= 400; i++) { const t = TMAX * i / 400; xs.push(t); ys.push(Qubit.rabiP1(Om, De, t)); }
    S.rabiX = xs; S.rabiY = ys;
    S.p1 = Float64Array.from(S.traj.z, z => (1 - z) / 2);
  }
  function proj(x, y, z) {
    const ca = Math.cos(S.az), sa = Math.sin(S.az), ce = Math.cos(S.el), se = Math.sin(S.el);
    const x1 = x * ca - y * sa, y1 = x * sa + y * ca;
    return { sx: x1, sy: z * ce + y1 * se, d: y1 * ce - z * se };   // d > 0 is behind the centre
  }
  const fig1a = figure($('fBloch'), (ctx, w, h) => {
    if (!S.traj) return;
    const cx = w / 2, cy = h / 2, R = Math.min(w, h) * 0.36;
    const X = p => cx + R * p.sx, Y = p => cy - R * p.sy;
    ctx.save(); ctx.lineCap = 'round';
    // sphere outline
    ctx.strokeStyle = C.strong; ctx.lineWidth = 1.3; ctx.beginPath(); ctx.arc(cx, cy, R, 0, 6.2832); ctx.stroke();
    function ring(fn, color) {
      const n = 120;
      for (let pass = 0; pass < 2; pass++) {
        ctx.beginPath(); let started = false;
        for (let i = 0; i <= n; i++) {
          const a = TAU * i / n, q = fn(a), p = proj(q[0], q[1], q[2]), back = p.d > 0;
          if ((pass === 0) !== back) { started = false; continue; }
          started ? ctx.lineTo(X(p), Y(p)) : ctx.moveTo(X(p), Y(p)); started = true;
        }
        ctx.strokeStyle = color; ctx.lineWidth = pass === 0 ? 1.2 : 1; ctx.setLineDash(pass === 0 ? [] : [2, 4]); ctx.globalAlpha = pass === 0 ? 0.9 : 0.5; ctx.stroke();
      }
      ctx.globalAlpha = 1; ctx.setLineDash([]);
    }
    ring(a => [Math.cos(a), Math.sin(a), 0], C.strong);
    ring(a => [Math.cos(a), 0, Math.sin(a)], C.grid.replace('0.1', '0.35'));
    ring(a => [0, Math.cos(a), Math.sin(a)], C.grid.replace('0.1', '0.35'));
    // axes
    const axes = [['x', [1.22, 0, 0]], ['y', [0, 1.22, 0]], ['|0⟩', [0, 0, 1.2]], ['|1⟩', [0, 0, -1.2]]];
    ctx.lineWidth = 1; ctx.strokeStyle = C.dim; ctx.fillStyle = C.muted; ctx.font = '13px ' + SANS; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    axes.forEach(a => {
      const p = proj(a[1][0], a[1][1], a[1][2]), p0 = proj(-a[1][0] * (a[0][0] === '|' ? 1 : 0), -a[1][1] * (a[0][0] === '|' ? 1 : 0), -a[1][2] * (a[0][0] === '|' ? 1 : 0));
      ctx.globalAlpha = p.d > 0.3 ? 0.55 : 1; ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(X(p), Y(p)); ctx.stroke();
      ctx.fillText(a[0], X(p) + (p.sx >= 0 ? 12 : -12) * (a[0][0] === '|' ? 0 : 1), Y(p) + (a[0][0] === '|' ? (a[1][2] > 0 ? -9 : 9) : 0));
      void p0;
    });
    ctx.globalAlpha = 1;
    // drive axis (the rotation axis of the Bloch equation)
    const Ox = S.fr, Oz = S.dl, on = Math.hypot(Ox, Oz);
    if (on > 1e-9) {
      const d = [Ox / on, 0, Oz / on], p1 = proj(d[0] * 1.05, 0, d[2] * 1.05), p2 = proj(-d[0] * 1.05, 0, -d[2] * 1.05);
      ctx.strokeStyle = C.mask; ctx.lineWidth = 2; ctx.setLineDash([6, 4]); ctx.beginPath(); ctx.moveTo(X(p2), Y(p2)); ctx.lineTo(X(p1), Y(p1)); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = C.mask; ctx.font = '600 13px ' + SANS; ctx.textAlign = 'left'; ctx.fillText('Ω', X(p1) + 6, Y(p1) - 4);
    }
    // trail and state vector
    const i = Math.min(NSTEP, Math.floor(S.t / TMAX * NSTEP)), T = S.traj, i0 = Math.max(0, i - 700);
    for (let k = i0 + 1; k <= i; k += 3) {
      const a = proj(T.x[k - 3 < i0 ? i0 : k - 3], T.y[k - 3 < i0 ? i0 : k - 3], T.z[k - 3 < i0 ? i0 : k - 3]), b = proj(T.x[k], T.y[k], T.z[k]);
      ctx.strokeStyle = C.out; ctx.globalAlpha = 0.12 + 0.7 * (k - i0) / Math.max(1, i - i0); ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(X(a), Y(a)); ctx.lineTo(X(b), Y(b)); ctx.stroke();
    }
    ctx.globalAlpha = 1;
    const e = proj(T.x[i], T.y[i], T.z[i]), ex = X(e), ey = Y(e), dx = ex - cx, dy = ey - cy, len = Math.hypot(dx, dy);
    ctx.strokeStyle = C.out; ctx.fillStyle = C.out; ctx.lineWidth = 3;
    if (len > 2) {
      const ux = dx / len, uy = dy / len, hl = Math.min(13, len * 0.5);
      ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(ex - ux * hl * 0.6, ey - uy * hl * 0.6); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(ex, ey); ctx.lineTo(ex - ux * hl - uy * hl * 0.42, ey - uy * hl + ux * hl * 0.42); ctx.lineTo(ex - ux * hl + uy * hl * 0.42, ey - uy * hl - ux * hl * 0.42); ctx.closePath(); ctx.fill();
    }
    ctx.strokeStyle = C.plate; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(ex, ey, 5, 0, 6.2832); ctx.fillStyle = C.out; ctx.fill(); ctx.stroke();
    ctx.restore();
    label(ctx, 'Bloch sphere', 12, 22, C.ink, 'left', 12);
    label(ctx, 't = ' + S.t.toFixed(2) + ' µs', w - 12, 22, C.muted, 'right', 12);
  });
  const fig1b = figure($('fRabi'), (ctx, w, h) => {
    if (!S.traj) return;
    const L = 46, R = 14, T = 30, B = 36;
    const P = panel({ x: L, y: T, w: w - L - R, h: h - T - B }, { x0: 0, x1: TMAX, y0: 0, y1: 1.05 });
    frame(ctx, P, ticks(0, TMAX, 6), [0, 0.25, 0.5, 0.75, 1], {});
    line(ctx, P, S.rabiX, S.rabiY, C.dim, 1.4, [5, 4]);
    line(ctx, P, S.traj.t, S.p1, C.out, 2.2);
    const i = Math.min(NSTEP, Math.floor(S.t / TMAX * NSTEP)), x = P.px(S.traj.t[i]);
    ctx.save(); ctx.strokeStyle = C.mask; ctx.lineWidth = 1.2; ctx.setLineDash([4, 3]); ctx.beginPath(); ctx.moveTo(x + 0.5, P.y); ctx.lineTo(x + 0.5, P.y + P.h); ctx.stroke(); ctx.restore();
    ctx.fillStyle = C.out; ctx.strokeStyle = C.plate; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(x, P.py(S.p1[i]), 5, 0, 6.2832); ctx.fill(); ctx.stroke();
    label(ctx, 'P₁(t)  probability of |1⟩', P.x, T - 10, C.ink, 'left', 12);
    label(ctx, 't (µs)', P.x + P.w, P.y + P.h + 31, C.dim, 'right', 11);
    label(ctx, 'grey dashed: no decay', P.x + P.w - 6, P.y + 16, C.dim, 'right', 11);
  });
  // rotate the sphere by dragging
  (function () {
    const cv = $('fBloch'); let last = null;
    cv.addEventListener('pointerdown', e => { last = [e.clientX, e.clientY]; cv.setPointerCapture(e.pointerId); });
    cv.addEventListener('pointermove', e => {
      if (!last) return;
      S.az += (e.clientX - last[0]) * 0.01; S.el = Math.max(-1.4, Math.min(1.4, S.el + (e.clientY - last[1]) * 0.01));
      last = [e.clientX, e.clientY]; if (!S.playing) fig1a.draw();
    });
    const end = () => { last = null; }; cv.addEventListener('pointerup', end); cv.addEventListener('pointercancel', end);
  })();

  function readout1() {
    const Om = TAU * S.fr, De = TAU * S.dl, We = Math.hypot(Om, De), i = Math.min(NSTEP, Math.floor(S.t / TMAX * NSTEP));
    setText('r1Eff', (We / TAU).toFixed(2) + ' MHz'); setText('r1Per', (TAU / We).toFixed(3) + ' µs'); setText('r1Max', (Om * Om / (We * We)).toFixed(3));
    setText('r1P', S.p1[i].toFixed(3)); setText('r1T', 't = ' + S.t.toFixed(2) + ' µs');
    setText('r1Len', Math.hypot(S.traj.x[i], S.traj.y[i], S.traj.z[i]).toFixed(3));
    setText('r1Err', S.solverErr.toExponential(0));
  }
  function setText(id, t) { const el = $(id); if (el.textContent !== t) el.textContent = t; }

  /* ---------- Figure 2: a simulated Ramsey / echo experiment ---------- */
  function parFor() { return { OmP: TAU * PULSE_MHZ, T1: S.t1, T2: S.t2, delta: S.seq === 'ramsey' ? TAU * S.rd : TAU * 0.3, sigma: TAU * S.qs }; }
  function runExperiment() {
    const par = parFor(), tmax = S.tw * S.t2, taus = Qubit.delays(S.npts, tmax), osc = S.seq === 'ramsey';
    const pTrue = Qubit.sequenceP1(par, taus, S.seq);
    const rng = Qubit.mulberry32(S.seed * 7919 + 13), ys = Qubit.measure(rng, pTrue, S.shots);
    const fit = Qubit.fitDecay(taus, ys, osc);
    const fx = [], fyT = [];
    for (let i = 0; i <= 240; i++) fx.push(tmax * i / 240);
    const dense = Qubit.sequenceP1(par, Float64Array.from(fx), S.seq);
    S.exp = { par, taus, ys, fit, tmax, fx, fyTrue: dense, osc, dt: tmax / S.npts };
    void fyT;
  }
  const fig2 = figure($('fExp'), (ctx, w, h) => {
    const E = S.exp; if (!E) return;
    const L = 52, R = 16, T = 30, B = 34, gap = 22, hr = 0.2, ph = (h - T - B - gap);
    const A = panel({ x: L, y: T, w: w - L - R, h: ph * (1 - hr) }, { x0: 0, x1: E.tmax, y0: -0.05, y1: 1.05 });
    const Rr = panel({ x: L, y: T + A.h + gap, w: w - L - R, h: ph * hr }, { x0: 0, x1: E.tmax, y0: -0.25, y1: 0.25 });
    const xt = ticks(0, E.tmax, 8);
    frame(ctx, A, xt, [0, 0.25, 0.5, 0.75, 1], { xlabels: false });
    frame(ctx, Rr, xt, [-0.2, 0, 0.2], {});
    line(ctx, A, E.fx, E.fyTrue, C.dim, 1.5, [5, 4]);
    const mf = E.fx.map(t => E.fit.model(t));
    line(ctx, A, E.fx, mf, C.out, 2.2);
    ctx.save(); ctx.beginPath(); ctx.rect(A.x, A.y, A.w, A.h); ctx.clip();
    for (let i = 0; i < E.taus.length; i++) {
      const p = Math.min(1 - 0.5 / S.shots, Math.max(0.5 / S.shots, E.ys[i])), sd = Math.sqrt(p * (1 - p) / S.shots), x = A.px(E.taus[i]);
      ctx.strokeStyle = C.muted; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(x, A.py(E.ys[i] - sd)); ctx.lineTo(x, A.py(E.ys[i] + sd)); ctx.stroke();
      ctx.fillStyle = C.ink; ctx.beginPath(); ctx.arc(x, A.py(E.ys[i]), 3.2, 0, 6.2832); ctx.fill();
    }
    ctx.restore();
    ctx.save(); ctx.beginPath(); ctx.rect(Rr.x, Rr.y, Rr.w, Rr.h); ctx.clip(); ctx.fillStyle = C.ink;
    for (let i = 0; i < E.taus.length; i++) { ctx.beginPath(); ctx.arc(Rr.px(E.taus[i]), Rr.py(E.ys[i] - E.fit.model(E.taus[i])), 2.4, 0, 6.2832); ctx.fill(); }
    ctx.restore();
    label(ctx, E.osc ? 'P₁ after π/2 – wait τ – π/2' : 'P₁ after π/2 – τ/2 – π – τ/2 – π/2', A.x, T - 10, C.ink, 'left', 12);
    label(ctx, 'data − fit', Rr.x + 8, Rr.y + 14, C.dim, 'left', 11);
    label(ctx, 'delay τ (µs)', Rr.x + Rr.w, Rr.y + Rr.h + 31, C.dim, 'right', 11);
    const f = E.fit;
    label(ctx, f.ok ? 'fit: ' + fmtT(f.T) + (isFinite(f.sigmaT) ? ' ± ' + (+f.sigmaT.toPrecision(2)) : '') : 'fit failed', A.x + A.w - 6, A.y + 17, f.ok ? C.out : C.cut, 'right', 12);
  });
  function readout2() {
    const E = S.exp, f = E.fit, true2 = S.t2;
    setText('r2True', fmtT(true2));
    setText('r2Fit', f.ok ? fmtT(f.T) : 'failed');
    setText('r2FitS', f.ok && isFinite(f.sigmaT) ? '± ' + (+f.sigmaT.toPrecision(2)) + ' µs (1σ)' : '–');
    const z = f.ok && isFinite(f.sigmaT) ? (f.T - true2) / f.sigmaT : NaN;
    setText('r2Z', isFinite(z) ? Math.abs(z).toFixed(1) + ' σ' : '–');
    $('r2ZBox').className = 'stat' + (isFinite(z) && Math.abs(z) > 2 ? ' warn' : '');
    if (E.osc) { setText('r2F', f.ok ? (f.omega / TAU).toFixed(3) + ' MHz' : '–'); setText('r2FS', 'true ' + S.rd.toFixed(2) + ' MHz'); }
    else { setText('r2F', 'none'); setText('r2FS', 'echo has no fringes'); }
    const nyq = 1 / (2 * E.dt);
    setText('r2N', nyq.toFixed(2) + ' MHz');
    $('r2NBox').className = 'stat' + (E.osc && S.rd > nyq ? ' warn' : '');
    setText('r2Shots', String(S.npts * S.shots));
    const ramseyStar = E.osc && S.qs > 0;
    setText('r2FitS', (f.ok && isFinite(f.sigmaT) ? '± ' + (+f.sigmaT.toPrecision(2)) + ' µs (1σ)' : '–') + (ramseyStar ? ' · this is T₂*' : ''));
  }

  /* ---------- Figure 3: Monte Carlo ---------- */
  const SHOTS_LIST = [10, 25, 60, 150, 400, 1000], WIN_LIST = [0.3, 0.5, 1, 2, 3, 4, 6], TRIALS = 80;
  const stamp = () => JSON.stringify([S.seq, S.rd, S.t1, S.t2, S.npts, S.shots, S.tw]);
  function mcAxes(ctx, w, h, xlo, xhi, xt, title, xtitle, fx) {
    const L = 54, R = 14, T = 30, B = 36;
    const P = panel({ x: L, y: T, w: w - L - R, h: h - T - B }, { x0: xlo, x1: xhi, y0: 0.02, y1: 3, xlog: true, ylog: true });
    frame(ctx, P, xt, [0.03, 0.1, 0.3, 1, 3], { fx, fy: v => (v * 100 < 10 ? +(v * 100).toFixed(1) : Math.round(v * 100)) + '%' });
    label(ctx, title, P.x, T - 10, C.ink, 'left', 12); label(ctx, xtitle, P.x + P.w, P.y + P.h + 31, C.dim, 'right', 11);
    return P;
  }
  const clampY = v => Math.min(2.9, Math.max(0.021, v));
  const fig3a = figure($('fMCa'), (ctx, w, h) => {
    const P = mcAxes(ctx, w, h, 8, 1300, SHOTS_LIST, 'error of T₂ vs shots per point', 'shots per point', v => String(v));
    const M = S.mc; if (!M || !M.a.length) { label(ctx, S.mcRunning ? 'running…' : 'press Run Monte Carlo', P.x + P.w / 2, P.y + P.h / 2, C.dim, 'center', 13); return; }
    const pts = M.a.filter(d => d.relStd > 0), sp = pts.filter(d => d.x >= 25);
    // 1/sqrt(N) reference through the last point
    if (pts.length > 1) { const last = pts[pts.length - 1], xs = [8, 1300], ys = xs.map(x => last.relStd * Math.sqrt(last.x / x)); line(ctx, P, xs, ys.map(clampY), C.dim, 1.4, [5, 4]); label(ctx, 'slope −½', P.px(14), P.py(clampY(last.relStd * Math.sqrt(last.x / 14))) - 8, C.dim, 'left', 11); }
    line(ctx, P, pts.map(d => d.x), pts.map(d => clampY(d.relStd)), C.out, 1.6);
    pts.forEach(d => { ctx.fillStyle = C.out; ctx.strokeStyle = C.plate; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.arc(P.px(d.x), P.py(clampY(d.relStd)), 4.2, 0, 6.2832); ctx.fill(); ctx.stroke(); });
    if (sp.length > 2) {
      const lx = sp.map(d => Math.log(d.x)), ly = sp.map(d => Math.log(d.relStd)), n = sp.length, mx = lx.reduce((a, b) => a + b) / n, my = ly.reduce((a, b) => a + b) / n;
      let sxy = 0, sxx = 0; for (let i = 0; i < n; i++) { sxy += (lx[i] - mx) * (ly[i] - my); sxx += (lx[i] - mx) * (lx[i] - mx); }
      M.slope = sxy / sxx; label(ctx, 'fitted slope ' + M.slope.toFixed(2) + ' (25 shots and up)', P.x + P.w - 6, P.y + 17, C.out, 'right', 12);
    }
  });
  const fig3b = figure($('fMCb'), (ctx, w, h) => {
    const P = mcAxes(ctx, w, h, 0.25, 7.5, WIN_LIST, 'error of T₂ vs longest delay', 'longest delay (units of T₂)', v => String(v));
    const x = P.px(S.tw); ctx.save(); ctx.strokeStyle = C.mask; ctx.lineWidth = 1.3; ctx.setLineDash([5, 4]); ctx.beginPath(); ctx.moveTo(x + 0.5, P.y); ctx.lineTo(x + 0.5, P.y + P.h); ctx.stroke(); ctx.restore();
    const M = S.mc; if (!M || !M.b.length) return;
    line(ctx, P, M.b.map(d => d.x), M.b.map(d => clampY(d.relStd)), C.out, 1.6);
    M.b.forEach(d => {
      ctx.fillStyle = C.out; ctx.strokeStyle = C.plate; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.arc(P.px(d.x), P.py(clampY(d.relStd)), 4.2, 0, 6.2832); ctx.fill(); ctx.stroke();
      if (d.fails > 0) label(ctx, String(d.fails), P.px(d.x), P.py(clampY(d.relStd)) - 9, C.cut, 'center', 11);
    });
    label(ctx, 'red: failed fits of ' + TRIALS, P.x + 8, P.y + 17, C.cut, 'left', 11);
  });
  function mcMessage() {
    const stale = S.mc && !S.mcRunning && S.mcStamp !== stamp();
    const el = $('mcMsg');
    if (S.mcRunning) { el.className = ''; return; }
    if (!S.mc) { el.textContent = ''; return; }
    el.className = stale ? 'stale' : '';
    el.textContent = stale ? 'Settings changed since this run. Press Run Monte Carlo.' : 'Done. ' + (S.seq === 'ramsey' ? 'Ramsey' : 'Echo') + ', ' + S.npts + ' points, T₂ = ' + S.t2 + ' µs.';
  }
  function runMC() {
    const token = ++S.mcToken; S.mcRunning = true; S.mcStamp = stamp();
    const seq = S.seq, par = { T2: S.t2, delta: TAU * S.rd, sigma: 0 }, npts = S.npts, shots = S.shots, tw = S.tw;
    const cfgs = SHOTS_LIST.map(s => ({ part: 'a', x: s, shots: s, tw })).concat(WIN_LIST.map(m => ({ part: 'b', x: m, shots, tw: m })));
    S.mc = { a: [], b: [], slope: NaN }; $('runmc').disabled = true; $('mcProg').max = cfgs.length; $('mcProg').value = 0; $('mcMsg').className = ''; $('mcMsg').textContent = 'Running…';
    let i = 0;
    (function step() {
      if (token !== S.mcToken) return;
      const c = cfgs[i], r = Qubit.monteCarlo({ kind: seq, par, taus: Qubit.delays(npts, c.tw * S.t2), shots: c.shots, trials: TRIALS, seed: 11 + i });
      S.mc[c.part].push({ x: c.x, relStd: r.relStd, relBias: r.relBias, fails: r.fails });
      i++; $('mcProg').value = i; fig3a.draw(); fig3b.draw();
      if (i < cfgs.length) setTimeout(step, 0);
      else { S.mcRunning = false; $('runmc').disabled = false; mcMessage(); fig3a.draw(); fig3b.draw(); }
    })();
  }

  /* ---------- controls ---------- */
  const fmt = { fr: v => v.toFixed(1) + ' MHz', dl: v => (v > 0 ? '+' : '') + v.toFixed(1) + ' MHz', t1: v => v + ' µs', t2: v => v + ' µs', spd: v => '×' + v.toFixed(1),
    rd: v => v.toFixed(2) + ' MHz', qs: v => v.toFixed(2) + ' MHz', shots: v => String(Math.round(Math.pow(10, v))), npts: v => String(v), tw: v => v.toFixed(1) + ' T₂' };
  function readControls() {
    S.fr = +$('fr').value; S.dl = +$('dl').value; S.t1 = +$('t1').value; S.t2 = +$('t2').value; S.spd = +$('spd').value;
    if (S.t2 > 2 * S.t1) { S.t2 = 2 * S.t1; $('t2').value = S.t2; }
    S.seq = document.querySelector('input[name="seq"]:checked').value;
    S.rd = +$('rd').value; S.qs = +$('qs').value; S.shots = Math.round(Math.pow(10, +$('shots').value)); S.npts = +$('npts').value; S.tw = +$('tw').value;
  }
  function syncUi() {
    Object.keys(fmt).forEach(id => {
      const el = $(id), mn = +el.min, mx = +el.max;
      el.style.setProperty('--pct', ((+el.value - mn) / (mx - mn) * 100) + '%');
      $(id + 'Out').textContent = fmt[id](+el.value) + (id === 't2' && S.t2 >= 2 * S.t1 ? ' (=2T₁)' : '');
    });
    $('rdWrap').hidden = S.seq !== 'ramsey';
  }
  function onFig1() { readControls(); syncUi(); buildTraj(); S.t = Math.min(S.t, TMAX); renderFig1(); runExperiment(); fig2.draw(); readout2(); mcMessage(); fig3b.draw(); }
  function onFig2() { readControls(); syncUi(); runExperiment(); fig2.draw(); readout2(); mcMessage(); fig3b.draw(); }
  function renderFig1() { fig1a.draw(); fig1b.draw(); readout1(); }
  ['fr', 'dl', 't1', 't2'].forEach(id => $(id).addEventListener('input', onFig1));
  $('spd').addEventListener('input', () => { readControls(); syncUi(); });
  ['rd', 'qs', 'shots', 'npts', 'tw'].forEach(id => $(id).addEventListener('input', () => { S.seed = 1; onFig2(); }));
  document.querySelectorAll('input[name="seq"]').forEach(e => e.addEventListener('change', () => { S.seed = 1; onFig2(); }));
  $('newrun').addEventListener('click', () => { S.seed++; runExperiment(); fig2.draw(); readout2(); });
  $('runmc').addEventListener('click', () => { readControls(); runMC(); });

  document.addEventListener('click', e => {
    const b = e.target.closest && e.target.closest('.try'); if (!b) return;
    try {
      const set = b.dataset.set && JSON.parse(b.dataset.set), seg = b.dataset.seg && JSON.parse(b.dataset.seg);
      if (seg) Object.keys(seg).forEach(n => { const el = document.querySelector('input[name="' + n + '"][value="' + seg[n] + '"]'); if (el) el.checked = true; });
      if (set) Object.keys(set).forEach(id => { $(id).value = set[id]; });
      S.seed = 1; S.t = 0; onFig1();
      const go = $(b.dataset.go || 'fig1');
      go.scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth', block: 'start' });
    } catch (err) { /* ignore */ }
  });

  /* ---------- play loop ---------- */
  const playBtn = $('play');
  function setPlaying(on) { S.playing = on; playBtn.textContent = on ? 'Pause' : 'Play'; playBtn.setAttribute('aria-pressed', String(on)); }
  playBtn.addEventListener('click', () => setPlaying(!S.playing));
  addEventListener('keydown', e => { if (e.code === 'Space' && !/INPUT|BUTTON|SELECT|TEXTAREA/.test(document.activeElement.tagName)) { e.preventDefault(); setPlaying(!S.playing); } });
  let last = performance.now();
  function tick(now) {
    const dt = Math.min(0.05, (now - last) / 1000); last = now;
    if (S.playing && !document.hidden) { S.t += dt * S.spd * 3; if (S.t > TMAX) S.t -= TMAX; renderFig1(); }
    requestAnimationFrame(tick);
  }
  const mq = matchMedia('(prefers-color-scheme: dark)');
  (mq.addEventListener ? mq.addEventListener.bind(mq, 'change') : mq.addListener.bind(mq))(() => { readColors(); renderFig1(); fig2.draw(); fig3a.draw(); fig3b.draw(); });
  const yr = $('yr'); if (yr) yr.textContent = new Date().getFullYear();

  if (matchMedia('(prefers-reduced-motion: reduce)').matches) setPlaying(false);
  onFig1();
  requestAnimationFrame(t => { last = t; requestAnimationFrame(tick); });
  setTimeout(runMC, 500);
  window.__qubit = { S, runMC, onFig1, onFig2 };
})();
