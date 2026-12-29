/* Physics core for the 41K / 109Ag hyperfine-Zeeman explorer.
 *
 * Direct JavaScript port of interactive_k_ag_spectrum.py (no DOM code here, so
 * it can be tested outside a browser).  H/h in MHz, B in gauss, angular
 * momenta in units of hbar.  Fine-structure manifolds are independent.
 *
 * Constants:
 *   41K : T. G. Tiecke, Properties of Potassium, tables 9-10
 *         (https://tobiastiecke.nl/archive/PotassiumProperties.pdf);
 *         hyperfine-free centroids from Phys. Rev. A 74, 032503 (2006).
 *   109Ag (I = 1/2, no quadrupole term): A(5S1/2) from Dahmen & Penselin 1967;
 *         A(5P1/2), A(5P3/2) from the values used in the original script.
 *         mu(109Ag) < 0, so F=1 lies BELOW F=0.  Centroids from NIST ASD,
 *         isotope-averaged.  g_J use ideal LS values.
 */
(function (root) {
  "use strict";

  const MU_B = 1.3996246; // mu_B/h, MHz/G
  const C = 299792458.0; // m/s
  const CM1_TO_MHZ = (C * 100) / 1e6;
  const M_E_OVER_M_P = 1 / 1836.15267343;
  const B_MAX = 1000;
  const B_INITIAL = 286;

  // [name, [J, A (MHz), B_hfs (MHz), g_J]]
  const K_MANIFOLDS = [
    ["Ground  4S1/2", [0.5, 127.0069352, 0, 2.00229421]],
    ["D1  4P1/2", [0.5, 15.245, 0, 2 / 3]],
    ["D2  4P3/2", [1.5, 3.363, 3.351, 4 / 3]],
  ];
  const AG_MANIFOLDS = [
    ["Ground  5S1/2", [0.5, -1976.932075, 0, 2.00229421]],
    ["D1  5P1/2", [0.5, -201.6, 0, 2 / 3]],
    ["D2  5P3/2", [1.5, -36.7, 0, 4 / 3]],
  ];

  const SPECIES = {
    "41K": {
      parity: [1, -1, -1],
      I: 1.5,
      g_I: -0.000077906,
      manifolds: K_MANIFOLDS,
      // optical centre-of-gravity frequencies relative to the ground state, MHz
      centroids: [0, 389286294.205, 391016406.21],
      defaults: [[1, 0], [1, 1]],
      label: "<sup>41</sup>K",
    },
    "109Ag": {
      parity: [1, -1, -1],
      I: 0.5,
      g_I: (0.1306906 / 0.5) * M_E_OVER_M_P,
      manifolds: AG_MANIFOLDS,
      centroids: [0, 29552.061 * CM1_TO_MHZ, 30472.703 * CM1_TO_MHZ],
      defaults: [[0, 0], [1, 1]],
      label: "<sup>109</sup>Ag",
    },
  };

  const FIELD_GRID = new Float64Array(2001);
  for (let i = 0; i < FIELD_GRID.length; i++) FIELD_GRID[i] = (B_MAX * i) / (FIELD_GRID.length - 1);

  // ---------------------------------------------------------------- matrices
  function zeros(n, m) {
    return Array.from({ length: n }, () => new Array(m === undefined ? n : m).fill(0));
  }
  function eye(n) {
    const a = zeros(n);
    for (let i = 0; i < n; i++) a[i][i] = 1;
    return a;
  }
  function diag(v) {
    const a = zeros(v.length);
    v.forEach((x, i) => (a[i][i] = x));
    return a;
  }
  function matmul(a, b) {
    const n = a.length, m = b[0].length, k = b.length;
    const out = zeros(n, m);
    for (let i = 0; i < n; i++)
      for (let l = 0; l < k; l++) {
        const x = a[i][l];
        if (x === 0) continue;
        for (let j = 0; j < m; j++) out[i][j] += x * b[l][j];
      }
    return out;
  }
  function kron(a, b) {
    const na = a.length, nb = b.length;
    const out = zeros(na * nb);
    for (let i = 0; i < na; i++)
      for (let j = 0; j < na; j++)
        for (let k = 0; k < nb; k++)
          for (let l = 0; l < nb; l++) out[i * nb + k][j * nb + l] = a[i][j] * b[k][l];
    return out;
  }
  function transpose(a) {
    return a[0].map((_, j) => a.map((r) => r[j]));
  }
  function lincomb(terms, n) {
    // terms: [[scalar, matrix], ...]
    const out = zeros(n);
    for (const [s, m] of terms)
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) out[i][j] += s * m[i][j];
    return out;
  }
  function submatrix(a, ix) {
    return ix.map((i) => ix.map((j) => a[i][j]));
  }

  // Symmetric eigensolver (cyclic Jacobi).  Returns eigenvalues ascending and
  // vectors[i][j] = component i of eigenvector j (columns), like numpy.eigh.
  function eigh(A) {
    const n = A.length;
    const a = A.map((r) => r.slice());
    const v = eye(n);
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
      if (off < 1e-20) break;
      for (let p = 0; p < n - 1; p++)
        for (let q = p + 1; q < n; q++) {
          const apq = a[p][q];
          if (Math.abs(apq) < 1e-300) continue;
          const theta = (a[q][q] - a[p][p]) / (2 * apq);
          const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
          const c = 1 / Math.sqrt(t * t + 1);
          const s = t * c;
          for (let k = 0; k < n; k++) {
            const akp = a[k][p], akq = a[k][q];
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
          }
          for (let k = 0; k < n; k++) {
            const apk = a[p][k], aqk = a[q][k];
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
          }
          for (let k = 0; k < n; k++) {
            const vkp = v[k][p], vkq = v[k][q];
            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
          }
        }
    }
    const idx = [...Array(n).keys()].sort((i, j) => a[i][i] - a[j][j]);
    return {
      values: idx.map((i) => a[i][i]),
      vectors: v.map((row) => idx.map((j) => row[j])),
    };
  }

  function angularMatrices(j) {
    const n = Math.round(2 * j + 1);
    const m = Array.from({ length: n }, (_, i) => -j + i);
    const z = diag(m);
    const p = zeros(n);
    for (let i = 0; i < n - 1; i++) p[i + 1][i] = Math.sqrt(j * (j + 1) - m[i] * (m[i] + 1));
    return [z, p, transpose(p)];
  }

  const stateKey = (s) => s[0] + "," + s[1];
  const compKey = (mi, mj) => Math.round(2 * mi) + "," + Math.round(2 * mj);

  // ---------------------------------------------------------------- Spectrum
  class Spectrum {
    constructor(params, I, gI) {
      const [J, A, Q, gJ] = params;
      this.I = I; this.J = J; this.gJ = gJ; this.g_I = gI;
      const [iz, ip, im] = angularMatrices(I);
      const [jz, jp, jm] = angularMatrices(J);
      const ni = iz.length, nj = jz.length, n = ni * nj;
      const Iz = kron(iz, eye(nj));
      const Jz = kron(eye(ni), jz);
      const K = lincomb(
        [[1, matmul(Iz, Jz)], [0.5, kron(ip, jm)], [0.5, kron(im, jp)]], n);
      let H0 = lincomb([[A, K]], n);
      if (J >= 1 && I >= 1) {
        const den = 2 * I * (2 * I - 1) * J * (2 * J - 1);
        const quad = lincomb(
          [[3, matmul(K, K)], [1.5, K], [-I * (I + 1) * J * (J + 1), eye(n)]], n);
        H0 = lincomb([[1, H0], [Q / den, quad]], n);
      }
      const Z = lincomb([[MU_B * gJ, Jz], [MU_B * gI, Iz]], n);
      const mf = Array.from({ length: n }, (_, i) => Iz[i][i] + Jz[i][i]);

      this.blocks = [];     // {labels, h, z}
      this.states = [];     // [F, mF]
      this.uncoupled = new Map(); // stateKey -> [mI, mJ]
      this.components = new Map(); // stateKey -> [[mI, mJ], ...]

      const top = Math.trunc(I + J);
      for (let m = -top; m <= top; m++) {
        const ix = [];
        mf.forEach((x, i) => { if (Math.abs(x - m) < 1e-9) ix.push(i); });
        const k = submatrix(K, ix), h = submatrix(H0, ix), z = submatrix(Z, ix);
        const { values: kval, vectors: v } = eigh(k);
        const F = kval.map((kv) => {
          const f2 = I * (I + 1) + J * (J + 1) + 2 * kv;
          return Math.round((Math.sqrt(1 + 4 * f2) - 1) / 2);
        });
        // zero-field energy of each F state: diag(v^T h v)
        const e0 = ix.map((_, c) => {
          let s = 0;
          for (let a = 0; a < ix.length; a++)
            for (let b = 0; b < ix.length; b++) s += v[a][c] * h[a][b] * v[b][c];
          return s;
        });
        const order = [...Array(ix.length).keys()].sort((a, b) => e0[a] - e0[b]);
        const labels = order.map((i) => [F[i], m]);
        this.states.push(...labels);
        this.blocks.push({ labels, h, z });
        const basis = ix.map((i) => [Iz[i][i], Jz[i][i]]);
        const zOrder = [...Array(ix.length).keys()].sort((a, b) => z[a][a] - z[b][b]);
        labels.forEach((s, i) => this.uncoupled.set(stateKey(s), basis[zOrder[i]]));
        labels.forEach((s) => this.components.set(stateKey(s), basis));
      }
      this.states.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    }

    /** Map stateKey -> Float64Array of E/h (MHz) over the given fields. */
    energies(fields) {
      const out = new Map();
      for (const { labels, h, z } of this.blocks) {
        const arrs = labels.map(() => new Float64Array(fields.length));
        const n = labels.length;
        for (let f = 0; f < fields.length; f++) {
          const M = h.map((row, i) => row.map((x, j) => x + fields[f] * z[i][j]));
          const { values } = eigh(M);
          for (let i = 0; i < n; i++) arrs[i][f] = values[i];
        }
        labels.forEach((s, i) => out.set(stateKey(s), arrs[i]));
      }
      return out;
    }

    energyAt(field, state) {
      return this.energies([field]).get(stateKey(state))[0];
    }

    /** Eigenvector at the field as Map "2mI,2mJ" -> [mI, mJ, amplitude]. */
    vector(field, state) {
      const key = stateKey(state);
      for (const { labels, h, z } of this.blocks) {
        const idx = labels.findIndex((s) => stateKey(s) === key);
        if (idx < 0) continue;
        const M = h.map((row, i) => row.map((x, j) => x + field * z[i][j]));
        const { vectors } = eigh(M);
        const comps = this.components.get(key);
        const out = new Map();
        comps.forEach((c, i) => out.set(compKey(c[0], c[1]), [c[0], c[1], vectors[i][idx]]));
        return out;
      }
      throw new Error("unknown state " + key);
    }

    /** [[mI, mJ, probability], ...] at the field. */
    weights(field, state) {
      return [...this.vector(field, state).values()].map(([a, b, c]) => [a, b, c * c]);
    }
  }

  // ------------------------------------------------- transition classification
  const FACT = [1];
  for (let i = 1; i < 40; i++) FACT[i] = FACT[i - 1] * i;
  const fact = (x) => FACT[Math.round(x)];

  /** Clebsch-Gordan <j1 m1 j2 m2 | J M> (Racah formula, half-integer safe). */
  function cg(j1, m1, j2, m2, J, M) {
    if (Math.abs(m1 + m2 - M) > 1e-9 || !(Math.abs(j1 - j2) <= J && J <= j1 + j2)) return 0;
    if (Math.abs(m1) > j1 || Math.abs(m2) > j2 || Math.abs(M) > J) return 0;
    let pre = Math.sqrt(
      ((2 * J + 1) * fact(J + j1 - j2) * fact(J - j1 + j2) * fact(j1 + j2 - J)) /
        fact(j1 + j2 + J + 1));
    pre *= Math.sqrt(
      fact(J + M) * fact(J - M) * fact(j1 - m1) * fact(j1 + m1) * fact(j2 - m2) * fact(j2 + m2));
    let tot = 0;
    for (let k = 0; k <= Math.round(j1 + j2 - J); k++) {
      const args = [k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k];
      if (Math.min(...args) < -1e-9) continue;
      let d = 1;
      for (const a of args) d *= fact(a);
      tot += (k % 2 ? -1 : 1) / d;
    }
    return pre * tot;
  }

  function addTo(map, mi, mj, c) {
    const k = compKey(mi, mj);
    const cur = map.get(k);
    if (cur) cur[2] += c; else map.set(k, [mi, mj, c]);
  }
  // Apply Jz / J+ / J- to the mJ (second) index.
  function angOp(vec, which, j) {
    const out = new Map();
    for (const [mi, mj, c] of vec.values()) {
      if (which === "z") addTo(out, mi, mj, c * mj);
      else {
        const d = which === "+" ? 1 : -1;
        const nw = mj + d;
        if (Math.abs(nw) <= j + 1e-9) addTo(out, mi, nw, c * Math.sqrt(j * (j + 1) - mj * (mj + d)));
      }
    }
    return out;
  }
  function swap(vec) {
    const out = new Map();
    for (const [a, b, c] of vec.values()) addTo(out, b, a, c);
    return out;
  }
  function overlap(u, v) {
    let s = 0;
    for (const [k, [, , c]] of u) {
      const w = v.get(k);
      if (w) s += c * w[2];
    }
    return s;
  }

  const sameState = (a, b) => a[0] === b[0] && a[1] === b[1];

  /** Returns {e1, m1}, each {status, strength, pol, why}. */
  function transitionRules(ma, sa, pa, mb, sb, pb, field) {
    if (ma === mb && sameState(sa, sb)) {
      const same = { status: "forbidden", strength: 0, pol: "", why: "same state" };
      return { e1: same, m1: same };
    }
    const va = ma.vector(field, sa), vb = mb.vector(field, sb);

    function rank1() {
      const out = { "-1": 0, "0": 0, "1": 0 };
      for (const [mi, mjb, cb] of vb.values())
        for (const q of [-1, 0, 1]) {
          const ca = va.get(compKey(mi, mjb + q));
          if (ca && ca[2]) out[q] += ca[2] * cb * cg(mb.J, mjb, 1, q, ma.J, mjb + q);
        }
      return out;
    }
    function verdict(a, whyForbidden) {
      const sq = {};
      for (const q of [-1, 0, 1]) sq[q] = a[q] * a[q];
      const tot = sq[-1] + sq[0] + sq[1];
      if (tot < 1e-12) return { status: "forbidden", strength: 0, pol: "", why: whyForbidden };
      const names = [];
      for (const [q, nm] of [[0, "π"], [1, "σ"], [-1, "σ"]])
        if (sq[q] > 1e-3 * tot && !names.includes(nm)) names.push(nm);
      return { status: tot > 1e-3 ? "allowed" : "weak", strength: tot, pol: names.join("/"), why: "" };
    }

    let e1, m1;
    if (pa === pb) e1 = { status: "forbidden", strength: 0, pol: "", why: "parity: same parity" };
    else e1 = verdict(rank1(), "ΔF / ΔmF rules");

    if (pa !== pb) m1 = { status: "forbidden", strength: 0, pol: "", why: "parity: opposite parity" };
    else if (ma === mb) {
      const a = {};
      for (const [q, w] of [[0, "z"], [1, "+"], [-1, "-"]]) {
        const jv = angOp(vb, w, ma.J);
        const iv = swap(angOp(swap(vb), w, ma.I));
        a[q] = ma.gJ * overlap(va, jv) + ma.g_I * overlap(va, iv);
      }
      m1 = verdict(a, "ΔF / ΔmF rules");
    } else m1 = verdict(rank1(), "ΔF / ΔmF rules");
    return { e1, m1 };
  }

  // -------------------------------------------------------------- formatting
  function fmtM(m) {
    if (m === 0) return "0";
    const n = Math.round(2 * m);
    if (n % 2) return (n > 0 ? "+" : "-") + Math.abs(n) + "/2";
    const k = n / 2;
    return (k > 0 ? "+" : "") + k;
  }
  const ket = (s) => "|" + fmtM(s[0]) + ", " + fmtM(s[1]) + "⟩";

  root.KAG = {
    MU_B, C, B_MAX, B_INITIAL, FIELD_GRID, SPECIES,
    Spectrum, transitionRules, cg, eigh, fmtM, ket, stateKey, compKey, sameState,
  };
})(typeof window !== "undefined" ? window : globalThis);
