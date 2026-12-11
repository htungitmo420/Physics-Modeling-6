const { test } = require("node:test");
const assert = require("node:assert/strict");
require("../js/physics.js");
const { solve, spectrum, gridEdges, gridHamiltonian, blochValues } = globalThis.Simulation;
const A = 0.0380998212;
const config = { a: 1, c: 1.5, height: 2.5, regime: "finite" };
const close = (x, y, tolerance) => assert.ok(Math.abs(x - y) < tolerance, `${x} != ${y}`);

function discriminant(energy, a, c, height) {
  const q = Math.sqrt(energy / A);
  const delta = (energy - height) / A;
  let C, S;
  if (delta < 0) {
    const p = Math.sqrt(-delta);
    C = Math.cosh(p * (c - a)); S = Math.sinh(p * (c - a)) / p;
  } else if (delta > 0) {
    const p = Math.sqrt(delta);
    C = Math.cos(p * (c - a)); S = Math.sin(p * (c - a)) / p;
  } else { C = 1; S = c - a; }
  return Math.cos(q * a) * C - (q * q + delta) * Math.sin(q * a) / q * S / 2;
}

test("Bloch eigenvalues agree with the exact discrete free-electron dispersion", () => {
  for (const n of [32, 96, 768]) {
    const h = gridHamiltonian(1, 1.5, 0, n);
    for (const k of [0, 0.13, 0.5, 0.91, 1]) {
      const exact = Array.from({ length: n }, (_, j) =>
        4 * h.kinetic * Math.sin((2 * Math.PI * j + Math.PI * k) / (2 * n)) ** 2)
        .sort((a, b) => a - b).slice(0, 5);
      const values = blochValues(h, k);
      values.forEach((value, i) => close(value, exact[i], 5e-8));
    }
  }
});

test("band edges match the independent analytic Kronig-Penney reference", () => {
  const result = solve(config);
  assert.equal(result.method, "finite-difference-bloch");
  close(result.gaps[0], 0.672528891, 4e-7);
  close(result.edges[0].min, 0.2364406, 4e-6);
  assert.ok(result.gridComparison[0].maxError > result.gridComparison[1].maxError);
  assert.ok(result.gridComparison[1].maxError > result.gridComparison[2].maxError);
  assert.equal(result.referenceIntervals, 1536);
  const error384 = result.gridComparison[1].maxError;
  const error768 = result.gridComparison[2].maxError;
  assert.ok(error384 / error768 > 4.5 && error384 / error768 < 5.5);
});

test("interior k values satisfy the continuous dispersion as the grid is refined", () => {
  const coarse = spectrum(1, 1.5, 2.5, "finite", 192);
  const fine = spectrum(1, 1.5, 2.5, "finite", 768);
  for (const k of [0.17, 0.37, 0.73]) {
    const first = coarse.at(k), second = fine.at(k);
    for (let i = 0; i < 5; i++) {
      const e1 = Math.abs(discriminant(first[i], 1, 1.5, 2.5) - Math.cos(Math.PI * k));
      const e2 = Math.abs(discriminant(second[i], 1, 1.5, 2.5) - Math.cos(Math.PI * k));
      assert.ok(e2 < e1 / 12, `D(E) residuals ${e1}, ${e2}`);
    }
  }
});

test("cyclic Bloch matrix agrees with independent half-cell edge eigenproblems", () => {
  for (const [a, c, height] of [[1, 1.5, 2.5], [0.35, 4, 15], [2.75, 2.85, 15], [0.97, 1.53, 8]]) {
    const n = 192;
    const h = gridHamiltonian(a, c, height, n);
    const center = blochValues(h, 0), boundary = blochValues(h, 1);
    const edges = gridEdges(a, c, height, n);
    edges.forEach(({ min, max }, i) => {
      close(Math.min(center[i], boundary[i]), min, 1e-7);
      close(Math.max(center[i], boundary[i]), max, 1e-7);
    });
    const positive = blochValues(h, 0.37), negative = blochValues(h, -0.37);
    positive.forEach((value, i) => close(value, negative[i], 1e-10));
  }
});

test("free and isolated limits, narrow bands, and real-valued worker payload", () => {
  const free = solve({ ...config, regime: "free" });
  free.gaps.forEach(gap => close(gap, 0, 1e-9));
  const isolated = solve({ ...config, regime: "isolated" });
  isolated.edges.forEach(({ min, max }, i) => {
    close(min, A * (((i + 1) * Math.PI) / config.a) ** 2, 0.0004);
    assert.equal(min, max);
    assert.ok(isolated.bands[i].every(([, energy]) => energy === min));
  });
  const high = solve({ ...config, height: 15 });
  assert.ok(high.edges[0].max - high.edges[0].min < 0.00002);
  for (const result of [free, isolated, high]) {
    const cloned = structuredClone(result);
    assert.equal(cloned.bands.length, 5);
    assert.ok(cloned.bands.every(band => band.length === 81 && band.every(p => p.every(Number.isFinite))));
    assert.ok(cloned.gaps.every(gap => gap >= 0));
    assert.ok(cloned.bands.every((band, i) => band.every(([, energy]) =>
      energy >= cloned.edges[i].min - 1e-7 && energy <= cloned.edges[i].max + 1e-7)));
  }
});

test("unphysical parameters and unsuitable grids are rejected", () => {
  assert.throws(() => solve({ ...config, c: 0.5 }));
  assert.throws(() => solve({ ...config, height: NaN }));
  assert.throws(() => solve({ ...config, intervals: 127 }));
  assert.throws(() => solve({ ...config, regime: "unknown" }));
});
