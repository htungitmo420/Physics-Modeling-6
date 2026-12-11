(() => {
  "use strict";
  const KINETIC = 0.0380998212;
  const BAND_COUNT = 5;
  const DEFAULT_INTERVALS = 768;

  function bisect(fn, left, right, positiveLeft) {
    for (let iteration = 0; iteration < 55; iteration++) {
      const middle = (left + right) / 2;
      if (middle === left || middle === right) break;
      if ((fn(middle) > 0) === positiveLeft) left = middle;
      else right = middle;
    }
    return (left + right) / 2;
  }

  function edgeLimits(center, boundary) {
    return center.map((value, i) => ({
      min: Math.max(0, Math.min(value, boundary[i])), max: Math.max(0, value, boundary[i]),
    }));
  }

  function gaps(edges) {
    return edges.slice(1).map(({ min }, i) => Math.max(0, min - edges[i].max));
  }

  function gridEdges(a, c, height, intervals) {
    const dx = c / intervals;
    const kinetic = KINETIC / dx ** 2;
    const half = intervals / 2;
    const diagonal = Float64Array.from({ length: half + 1 }, (_, i) => {
      const left = Math.max(0, (i - 0.5) * dx);
      const right = Math.min(c / 2, (i + 0.5) * dx);
      const barrierFraction = Math.max(0, right - Math.max(left, a / 2)) / (right - left);
      return 2 * kinetic + height * barrierFraction;
    });

    function halfSpectrum(leftNeumann, rightNeumann) {
      // Dirichlet omits an endpoint. Reflecting a ghost node at a Neumann
      // endpoint gives sqrt(2) times the usual off-diagonal after symmetrizing.
      const first = leftNeumann ? 0 : 1;
      const last = rightNeumann ? half : half - 1;
      const offSquared = new Float64Array(last - first + 1).fill(kinetic ** 2);
      offSquared[0] = 0;
      if (leftNeumann) offSquared[1] *= 2;
      if (rightNeumann) offSquared[offSquared.length - 1] *= 2;

      function countBelow(energy) {
        let pivot = 1;
        let count = 0;
        for (let i = first; i <= last; i++) {
          pivot = diagonal[i] - energy - offSquared[i - first] / pivot;
          if (Math.abs(pivot) < kinetic * Number.EPSILON) pivot = -kinetic * Number.EPSILON;
          if (pivot < 0) count++;
        }
        return count;
      }

      return Array.from({ length: BAND_COUNT }, (_, i) => bisect(
        energy => countBelow(energy) <= i ? 1 : -1, -1, 4 * kinetic + height + 1, true,
      ));
    }

    const ordered = (first, second) => [...first, ...second].sort((x, y) => x - y).slice(0, BAND_COUNT);
    const periodic = ordered(halfSpectrum(true, true), halfSpectrum(false, false));
    const antiperiodic = ordered(halfSpectrum(true, false), halfSpectrum(false, true));
    return edgeLimits(periodic, antiperiodic);
  }

  function gridHamiltonian(a, c, height, intervals) {
    const dx = c / intervals;
    const kinetic = KINETIC / dx ** 2;
    // Center the well at zero; a translation does not change Bloch energies.
    // Cell averages preserve a discontinuity falling between mesh nodes.
    const diagonal = Float64Array.from({ length: intervals }, (_, i) => {
      const distance = Math.min(i, intervals - i) * dx;
      const left = distance - dx / 2;
      const right = distance + dx / 2;
      const overlap = Math.max(0, Math.min(right, a / 2) - Math.max(left, -a / 2));
      return 2 * kinetic + height * (1 - overlap / dx);
    });
    return { diagonal, kinetic };
  }

  function blochValues(hamiltonian, reducedK) {
    const { diagonal, kinetic } = hamiltonian;
    const n = diagonal.length;
    const phase = Math.PI * reducedK;
    const floor = kinetic * 1e-14;
    const guard = value => Math.abs(value) < floor ? -floor : value;
    // H is cyclic Hermitian: H[0,N-1] = -s exp(-ikc).
    // Eliminate the open chain and retain its complex coupling to the last
    // node. Sylvester inertia counts eigenvalues below a trial E in O(N).
    function countBelow(energy) {
      let pivot = guard(diagonal[0] - energy);
      let real = -kinetic * Math.cos(phase);
      let imaginary = -kinetic * Math.sin(phase);
      let last = diagonal[n - 1] - energy;
      let count = pivot < 0 ? 1 : 0;
      for (let i = 0; i < n - 1; i++) {
        last -= (real * real + imaginary * imaginary) / pivot;
        if (i === n - 2) break;
        const factor = -kinetic / pivot;
        real = (i === n - 3 ? -kinetic : 0) - factor * real;
        imaginary = -factor * imaginary;
        pivot = guard(diagonal[i + 1] - energy - kinetic * kinetic / pivot);
        if (pivot < 0) count++;
      }
      if (last < 0) count++;
      return count;
    }
    const lower = Math.min(...diagonal) - 2 * kinetic - 1;
    const upper = Math.max(...diagonal) + 2 * kinetic + 1;
    return Array.from({ length: BAND_COUNT }, (_, state) => Math.max(0, bisect(
      energy => countBelow(energy) <= state ? 1 : -1, lower, upper, true,
    )));
  }

  function isolatedValues(a, intervals) {
    // The infinite-barrier limit is a separate Dirichlet finite-difference
    // problem on the well, rather than a very large finite barrier.
    const kinetic = KINETIC / (a / intervals) ** 2;
    function countBelow(energy) {
      let pivot = 1;
      let count = 0;
      for (let i = 1; i < intervals; i++) {
        pivot = 2 * kinetic - energy - (i > 1 ? kinetic * kinetic / pivot : 0);
        if (Math.abs(pivot) < kinetic * 1e-14) pivot = -kinetic * 1e-14;
        if (pivot < 0) count++;
      }
      return count;
    }
    return Array.from({ length: BAND_COUNT }, (_, state) => bisect(
      energy => countBelow(energy) <= state ? 1 : -1, -1, 4 * kinetic + 1, true,
    ));
  }

  function spectrum(a, c, height, regime, intervals = DEFAULT_INTERVALS) {
    if (regime === "isolated") {
      const levels = isolatedValues(a, intervals);
      return { edges: levels.map(min => ({ min, max: min })), at: () => levels };
    }
    const potential = regime === "free" ? 0 : height;
    const edges = gridEdges(a, c, potential, intervals);
    const hamiltonian = gridHamiltonian(a, c, potential, intervals);
    return { edges, at: k => blochValues(hamiltonian, k) };
  }

  function solve({ a, c, height, regime, intervals = DEFAULT_INTERVALS }) {
    if (![a, c, height].every(Number.isFinite) || !(a > 0 && c > a && height >= 0)) {
      throw new Error("Требуется 0 < a < c и U ≥ 0.");
    }
    if (!["free", "finite", "isolated"].includes(regime)) {
      throw new Error("Неизвестный режим расчёта.");
    }
    if (!Number.isInteger(intervals) || intervals < 32 || intervals > 4096 || intervals % 2) {
      throw new Error("Число шагов должно быть чётным, от 32 до 4096.");
    }
    const { edges, at } = spectrum(a, c, height, regime, intervals);
    const steps = 40;
    const half = Array.from({ length: steps + 1 }, (_, i) => at(i / steps));
    const bands = edges.map((_, n) => Array.from({ length: 2 * steps + 1 }, (_, i) => {
      const j = i - steps;
      return [j / steps, half[Math.abs(j)][n]];
    }));
    const maxHeight = 15;
    const sweepHeights = Array.from({ length: 31 }, (_, i) => maxHeight * i / 30);
    if (regime === "finite" && !sweepHeights.some(u => Math.abs(u - height) < 1e-10)) {
      sweepHeights.push(height);
      sweepHeights.sort((u, v) => u - v);
    }
    const sweep = sweepHeights.map(u => [u, gaps(gridEdges(a, c, u, intervals))]);
    const referenceIntervals = 2 * intervals;
    const reference = regime === "isolated"
      ? isolatedValues(a, referenceIntervals).map(min => ({ min, max: min }))
      : gridEdges(a, c, regime === "free" ? 0 : height, referenceIntervals);
    const gridSizes = [intervals / 4, intervals / 2, intervals]
      .filter(n => Number.isInteger(n) && n >= 16 && n % 2 === 0);
    const gridComparison = gridSizes.map(n => {
      const numerical = regime === "isolated"
        ? isolatedValues(a, n).map(min => ({ min, max: min }))
        : gridEdges(a, c, regime === "free" ? 0 : height, n);
      const maxError = Math.max(...numerical.map(({ min, max }, i) => Math.max(
        Math.abs(min - reference[i].min), Math.abs(max - reference[i].max))));
      return { intervals: n, firstGap: gaps(numerical)[0], maxError };
    });
    return { method: "finite-difference-bloch", intervals, referenceIntervals,
      bands, edges, gaps: gaps(edges), sweep, maxHeight, gridComparison };
  }

  globalThis.Simulation = { solve, spectrum, gridEdges, gridHamiltonian, blochValues };
})();
