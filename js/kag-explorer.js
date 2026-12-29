/* UI for the 41K / 109Ag Zeeman-splitting explorer (canvas plots + controls).
 * Physics lives in kag-physics.js. */
(function () {
  "use strict";
  const { SPECIES, Spectrum, transitionRules, ket, stateKey, sameState,
          FIELD_GRID, B_MAX, B_INITIAL, C } = window.KAG;

  const PALETTE = ["#9275b2", "#4b8b95", "#bb8652", "#7785b1"];
  const BLUE = "#1261af", RED = "#bf423a", INK = "#172c43", MUTED = "#596b7c";
  const RULE_COLORS = { allowed: "#2e7d32", weak: "#b7791f", forbidden: "#bf423a" };
  const AB = ["A", "B"];
  const COLORS = [BLUE, RED];

  const $ = (id) => document.getElementById(id);
  const el = {
    speciesRadios: document.querySelectorAll("input[name=kag-species]"),
    basisRadios: document.querySelectorAll("input[name=kag-basis]"),
    basisNote: $("kag-basis-note"),
    slider: $("kag-slider"), entry: $("kag-entry"),
    manifold: [$("kag-manifold-0"), $("kag-manifold-1")],
    state: [$("kag-state-0"), $("kag-state-1")],
    result: $("kag-result"), e1: $("kag-e1"), m1: $("kag-m1"), details: $("kag-details"),
    title: $("kag-title"),
    canvasTop: $("kag-plot-top"), canvasMain: $("kag-plot-main"), canvasGap: $("kag-plot-gap"),
  };

  const S = {
    species: "41K", B: B_INITIAL, basis: "coupled",
    names: [], models: {}, spectra: {}, centroids: {},
    keys: [null, null], states: [null, null],
  };

  // ------------------------------------------------------------ formatting
  const sep = (x, d) => x.toLocaleString("en-US", { minimumFractionDigits: d, maximumFractionDigits: d });
  const signed = (x, d) => (x < 0 ? "-" : "+") + sep(Math.abs(x), d);
  const fmtG = (x, p) => String(Number(x.toPrecision(p)));
  const fmtInt = (n) => (n < 0 ? "-" : "+") + Math.abs(n);
  const esc = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;");

  // ---------------------------------------------------------------- model
  function loadSpecies(name) {
    const sp = SPECIES[name];
    S.species = name;
    S.names = sp.manifolds.map((m) => m[0]);
    S.models = {}; S.spectra = {}; S.centroids = {};
    sp.manifolds.forEach(([k, params], i) => {
      S.models[k] = new Spectrum(params, sp.I, sp.g_I);
      S.spectra[k] = S.models[k].energies(FIELD_GRID);
      S.centroids[k] = sp.centroids[i];
    });
    S.keys = [S.names[0], S.names[0]];
    S.states = sp.defaults.map((s) => s.slice());
  }

  function label(key, state) {
    return ket(S.basis === "coupled" ? state : S.models[key].uncoupled.get(stateKey(state)));
  }

  function fillManifolds() {
    el.manifold.forEach((sel, i) => {
      sel.innerHTML = "";
      S.names.forEach((n) => {
        const o = document.createElement("option");
        o.value = n; o.textContent = n;
        sel.appendChild(o);
      });
      sel.value = S.keys[i];
    });
  }

  function fillStates() {
    el.state.forEach((sel, i) => {
      const key = S.keys[i];
      sel.innerHTML = "";
      S.models[key].states.forEach((s, idx) => {
        const o = document.createElement("option");
        o.value = idx; o.textContent = label(key, s);
        sel.appendChild(o);
      });
      sel.value = S.models[key].states.findIndex((s) => sameState(s, S.states[i]));
    });
  }

  // --------------------------------------------------------------- plotting
  function niceStep(range, target) {
    const raw = range / target;
    const p = Math.pow(10, Math.floor(Math.log10(raw)));
    const f = raw / p;
    return (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
  }
  function ticks(lo, hi, target) {
    const step = niceStep(hi - lo, target);
    const out = [];
    for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(v);
    const dec = step >= 1 ? 0 : Math.min(8, Math.ceil(-Math.log10(step) - 1e-9));
    return { vals: out, fmt: (v) => (Math.abs(v) < step * 1e-9 ? 0 : v).toFixed(dec).replace("-", "−") };
  }

  /** Draw a plot into `canvas`; returns geometry for pointer->field mapping. */
  function renderPlot(canvas, o) {
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth, H = canvas.clientHeight;
    if (canvas.width !== Math.round(W * dpr) || canvas.height !== Math.round(H * dpr)) {
      canvas.width = Math.round(W * dpr);
      canvas.height = Math.round(H * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const m = { l: 78, r: 14, t: 30, b: o.xlabel ? 44 : 10 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;

    let lo = Infinity, hi = -Infinity;
    for (const s of o.series) for (let i = 0; i < s.y.length; i++) {
      if (s.y[i] < lo) lo = s.y[i];
      if (s.y[i] > hi) hi = s.y[i];
    }
    if (!(hi > lo)) { lo -= 1; hi += 1; }
    const pad = (hi - lo) * 0.05;
    lo -= pad; hi += pad;
    const [x0, x1] = o.xlim;
    const X = (x) => m.l + ((x - x0) / (x1 - x0)) * pw;
    const Y = (y) => m.t + (1 - (y - lo) / (hi - lo)) * ph;

    ctx.fillStyle = "#fff";
    ctx.fillRect(m.l, m.t, pw, ph);
    ctx.font = "11px system-ui, -apple-system, 'Segoe UI', sans-serif";

    // grid + ticks
    const tx = ticks(x0, x1, Math.max(4, Math.floor(pw / 90)));
    const ty = ticks(lo, hi, Math.max(3, Math.floor(ph / 45)));
    ctx.lineWidth = 1;
    ctx.strokeStyle = "rgba(0,0,0,0.09)";
    ctx.beginPath();
    tx.vals.forEach((v) => { ctx.moveTo(X(v), m.t); ctx.lineTo(X(v), m.t + ph); });
    ty.vals.forEach((v) => { ctx.moveTo(m.l, Y(v)); ctx.lineTo(m.l + pw, Y(v)); });
    ctx.stroke();

    // curves (clipped to the axes)
    ctx.save();
    ctx.beginPath(); ctx.rect(m.l, m.t, pw, ph); ctx.clip();
    for (const s of o.series) {
      ctx.strokeStyle = s.color; ctx.lineWidth = s.lw; ctx.globalAlpha = s.alpha === undefined ? 1 : s.alpha;
      ctx.setLineDash(s.dash || []);
      ctx.beginPath();
      for (let i = 0; i < s.y.length; i++) {
        const px = X(FIELD_GRID[i]), py = Y(s.y[i]);
        if (i) ctx.lineTo(px, py); else ctx.moveTo(px, py);
      }
      ctx.stroke();
    }
    ctx.restore();
    ctx.setLineDash([]); ctx.globalAlpha = 1;

    // field marker
    ctx.strokeStyle = "#52677a"; ctx.lineWidth = 1; ctx.setLineDash([5, 4]);
    ctx.beginPath(); ctx.moveTo(X(S.B), m.t); ctx.lineTo(X(S.B), m.t + ph); ctx.stroke();
    ctx.setLineDash([]);

    if (o.arrow) {
      const xa = X(S.B), y0 = Y(o.arrow[0]), y1 = Y(o.arrow[1]);
      ctx.strokeStyle = INK; ctx.fillStyle = INK; ctx.lineWidth = 1.4;
      ctx.beginPath(); ctx.moveTo(xa, y0); ctx.lineTo(xa, y1); ctx.stroke();
      for (const [ya, dir] of [[y0, y1 > y0 ? 1 : -1], [y1, y1 > y0 ? -1 : 1]]) {
        ctx.beginPath();
        ctx.moveTo(xa, ya);
        ctx.lineTo(xa - 4, ya + 8 * dir);
        ctx.lineTo(xa + 4, ya + 8 * dir);
        ctx.closePath(); ctx.fill();
      }
    }
    for (const p of o.points) {
      ctx.beginPath(); ctx.arc(X(S.B), Y(p.y), 4.6, 0, 2 * Math.PI);
      ctx.fillStyle = p.color; ctx.fill();
      ctx.strokeStyle = "#fff"; ctx.lineWidth = 1.4; ctx.stroke();
    }

    // frame, tick labels
    ctx.strokeStyle = "#c3cdd6"; ctx.lineWidth = 1;
    ctx.strokeRect(m.l + 0.5, m.t + 0.5, pw, ph);
    ctx.fillStyle = "#3b4a58"; ctx.textAlign = "right"; ctx.textBaseline = "middle";
    ty.vals.forEach((v) => ctx.fillText(ty.fmt(v), m.l - 7, Y(v)));
    if (o.xlabel) {
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      tx.vals.forEach((v) => ctx.fillText(tx.fmt(v), X(v), m.t + ph + 6));
      ctx.font = "bold 12px system-ui, -apple-system, 'Segoe UI', sans-serif";
      ctx.fillText(o.xlabel, m.l + pw / 2, m.t + ph + 24);
    }
    ctx.save();
    ctx.translate(10, m.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.font = "12px system-ui, -apple-system, 'Segoe UI', sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "top"; ctx.fillStyle = "#222";
    ctx.fillText(o.ylabel, 0, 0);
    ctx.restore();

    // title (left) and legend (right) share the header row
    ctx.font = "bold 13px system-ui, -apple-system, 'Segoe UI', sans-serif";
    ctx.textAlign = "left"; ctx.textBaseline = "alphabetic"; ctx.fillStyle = INK;
    ctx.fillText(o.title, m.l, 19);
    if (o.legend && o.legend.length) {
      ctx.font = "12px system-ui, -apple-system, 'Segoe UI', sans-serif";
      let x = W - m.r;
      for (const item of [...o.legend].reverse()) {
        const w = ctx.measureText(item.text).width;
        x -= w;
        ctx.fillStyle = "#222"; ctx.textAlign = "left"; ctx.fillText(item.text, x, 19);
        x -= 26;
        ctx.strokeStyle = item.color; ctx.lineWidth = 2.6; ctx.setLineDash(item.dash || []);
        ctx.beginPath(); ctx.moveTo(x, 15); ctx.lineTo(x + 20, 15); ctx.stroke();
        ctx.setLineDash([]);
        x -= 14;
      }
    }
    canvas._geom = { left: m.l, width: pw, x0, x1 };
  }

  function manifoldPlot(canvas, key, local, xlim) {
    const series = [];
    for (const [k, y] of S.spectra[key]) {
      const F = parseInt(k.split(",")[0], 10);
      series.push({ y, color: PALETTE[F % PALETTE.length], lw: 1.1, alpha: 0.6 });
    }
    const points = [], legend = [];
    for (let i = 0; i < 2; i++) {
      if (S.keys[i] !== key) continue;
      const dash = i === 0 ? [] : [7, 4];
      series.push({ y: S.spectra[key].get(stateKey(S.states[i])), color: COLORS[i], lw: 2.6, dash });
      points.push({ y: local[i], color: COLORS[i] });
      legend.push({ text: AB[i] + "  " + label(key, S.states[i]), color: COLORS[i], dash });
    }
    renderPlot(canvas, {
      xlim, series, points, legend,
      title: key + "    •    centroid " + (S.centroids[key] / 1e6).toFixed(9) + " THz",
      ylabel: "(E − E_c)/h  (MHz)",
      arrow: null,
    });
    return { series, points };
  }

  // ------------------------------------------------------------------ draw
  function draw() {
    const cross = S.keys[0] !== S.keys[1];
    const local = S.keys.map((k, i) => S.models[k].energyAt(S.B, S.states[i]));
    const base = S.centroids[S.keys[1]] - S.centroids[S.keys[0]];
    const shifts = S.keys.map((k, i) => S.spectra[k].get(stateKey(S.states[i])));
    const diff = local[1] - local[0];
    const sgnd = base + diff;
    const gap = Math.abs(sgnd);
    const xlim = [0, B_MAX];

    el.canvasTop.style.display = cross ? "block" : "none";
    el.canvasMain.style.height = cross ? "200px" : "380px";
    el.canvasTop.style.height = "200px";

    if (cross) {
      const [lower, upper] = [...S.keys].sort((a, b) => S.centroids[a] - S.centroids[b]);
      manifoldPlot(el.canvasTop, upper, local, xlim);
      manifoldPlot(el.canvasMain, lower, local, xlim);
    } else {
      const key = S.keys[0];
      const { series } = manifoldPlot(el.canvasMain, key, local, xlim);
      // redraw with the A<->B arrow (needs the final y-range, so pass arrow in)
      if (Math.abs(sgnd) > 1e-10) {
        const points = [0, 1].map((i) => ({ y: local[i], color: COLORS[i] }));
        const legend = [0, 1].map((i) => ({
          text: AB[i] + "  " + label(key, S.states[i]), color: COLORS[i], dash: i ? [7, 4] : [] }));
        renderPlot(el.canvasMain, {
          xlim, series, points, legend, arrow: [local[0], local[1]],
          title: key + "    •    centroid " + (S.centroids[key] / 1e6).toFixed(9) + " THz",
          ylabel: "(E − E_c)/h  (MHz)",
        });
      }
    }

    // gap plot: variation about the optical centroid separation
    const sg = Math.sign(base) || 1;
    let gy, gv, ylabel, title;
    if (cross) {
      gy = shifts[1].map((v, i) => sg * (v - shifts[0][i]));
      gv = sg * diff;
      ylabel = "Gap − centroid gap  (MHz)";
      title = "Transition frequency relative to " + (Math.abs(base) / 1e6).toFixed(9) + " THz";
      el.result.textContent = (gap / 1e6).toFixed(9) + " THz";
    } else {
      gy = shifts[1].map((v, i) => Math.abs(v - shifts[0][i]));
      gv = gap;
      ylabel = "|E_B − E_A|/h  (MHz)";
      title = "Transition frequency vs magnetic field";
      el.result.textContent = sep(gap, 6) + " MHz";
    }
    renderPlot(el.canvasGap, {
      xlim, series: [{ y: Float64Array.from(gy), color: "#283e58", lw: 2 }],
      points: [{ y: gv, color: "#283e58" }], legend: [],
      title, ylabel, xlabel: "Magnetic field (G)",
    });

    el.title.innerHTML = SPECIES[S.species].label + " &nbsp;|&nbsp; Hyperfine–Zeeman explorer";
    el.basisNote.textContent = S.basis === "coupled"
      ? "Zero-field adiabatic labels; F can mix at finite B."
      : "High-field labels; actual component weights below.";

    // details
    const dmF = fmtInt(S.states[1][1] - S.states[0][1]);
    const lines = ["B = " + fmtG(S.B, 6) + " G    |    (E_B − E_A)/h = " + signed(sgnd, 6) + " MHz"];
    if (cross) lines.push("Vacuum λ: " + ((C / (gap * 1e6)) * 1e9).toFixed(6) + " nm   |   ΔmF = " + dmF);
    else lines.push("Shifts A: " + signed(local[0], 4) + "   B: " + signed(local[1], 4) + " MHz   |   ΔmF = " + dmF);
    S.keys.forEach((key, i) => {
      const model = S.models[key], s = S.states[i];
      const w = model.weights(S.B, s);
      const ordered = [...w].sort((a, b) => b[2] - a[2]);
      const hf = model.uncoupled.get(stateKey(s));
      const wHf = w.find((c) => c[0] === hf[0] && c[1] === hf[1])[2];
      lines.push(AB[i] + ": " + ket(s) + " → " + ket(hf) + "   (" + (wHf * 100).toFixed(1) + "% high-field character)");
      const pieces = ordered.map((c) => ket([c[0], c[1]]) + " " + (c[2] * 100).toFixed(1) + "%");
      for (let j = 0; j < pieces.length; j += 2) lines.push("     " + pieces.slice(j, j + 2).join("   "));
    });
    el.details.textContent = lines.join("\n");

    const par = S.keys.map((k) => SPECIES[S.species].parity[S.names.indexOf(k)]);
    const { e1, m1 } = transitionRules(
      S.models[S.keys[0]], S.states[0], par[0], S.models[S.keys[1]], S.states[1], par[1], S.B);
    [[el.e1, "E1", e1], [el.m1, "M1", m1]].forEach(([node, name, r]) => {
      let msg;
      if (r.status === "forbidden") msg = name + "  forbidden  (" + r.why + ")";
      else {
        const tag = r.status === "allowed" ? "allowed" : "weakly allowed (field-mixed)";
        msg = name + "  " + tag + "  ·  " + r.pol + "  ·  S = " + Number(r.strength.toPrecision(3));
      }
      node.textContent = msg;
      node.style.color = RULE_COLORS[r.status];
    });
  }

  // -------------------------------------------------------------- controls
  function setField(value, source) {
    if (!Number.isFinite(value)) return;
    S.B = Math.min(B_MAX, Math.max(0, value));
    if (source !== "slider") el.slider.value = S.B;
    if (source !== "entry") el.entry.value = fmtG(S.B, 8);
    draw();
  }

  el.slider.addEventListener("input", () => setField(parseFloat(el.slider.value), "slider"));
  el.entry.addEventListener("change", () => {
    const v = parseFloat(el.entry.value);
    if (Number.isFinite(v) && v >= 0 && v <= B_MAX) setField(v, "entry");
    else el.entry.value = fmtG(S.B, 8); // invalid: revert, like the original
  });

  el.speciesRadios.forEach((r) => r.addEventListener("change", () => {
    if (!r.checked || r.value === S.species) return;
    loadSpecies(r.value); fillManifolds(); fillStates(); draw();
  }));
  el.basisRadios.forEach((r) => r.addEventListener("change", () => {
    if (!r.checked) return;
    S.basis = r.value; fillStates(); draw();
  }));
  [0, 1].forEach((i) => {
    el.manifold[i].addEventListener("change", () => {
      const key = el.manifold[i].value;
      S.keys[i] = key;
      if (!S.models[key].states.some((s) => sameState(s, S.states[i]))) S.states[i] = S.models[key].states[0].slice();
      fillStates(); draw();
    });
    el.state[i].addEventListener("change", () => {
      S.states[i] = S.models[S.keys[i]].states[parseInt(el.state[i].value, 10)].slice();
      draw();
    });
  });

  // click / drag on any plot to set the field
  [el.canvasTop, el.canvasMain, el.canvasGap].forEach((cv) => {
    let down = false;
    const move = (e) => {
      const g = cv._geom;
      if (!g) return;
      const r = cv.getBoundingClientRect();
      const f = (e.clientX - r.left - g.left) / g.width;
      setField(g.x0 + Math.min(1, Math.max(0, f)) * (g.x1 - g.x0), "plot");
    };
    cv.addEventListener("pointerdown", (e) => { down = true; cv.setPointerCapture(e.pointerId); move(e); });
    cv.addEventListener("pointermove", (e) => { if (down) move(e); });
    cv.addEventListener("pointerup", () => { down = false; });
    cv.addEventListener("pointercancel", () => { down = false; });
  });

  let resizeTimer = null;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(draw, 60);
  });

  // ------------------------------------------------------------------ init
  loadSpecies("41K");
  fillManifolds();
  fillStates();
  el.slider.max = B_MAX;
  el.slider.value = S.B;
  el.entry.value = fmtG(S.B, 8);
  draw();
})();
