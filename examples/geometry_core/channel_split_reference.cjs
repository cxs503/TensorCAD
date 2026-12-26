"use strict";
// Independent verification for the TensorCAD planar wall handoff. Run with
// node examples/geometry_core/channel_split_reference.cjs (no npm packages).
// Fully developed flow only. The three differences E-W, NE-NW and SE-SW
// form a closed subsystem of D2Q9 at uniform density and zero transverse speed.
const tau = 0.85, nu = (tau - 0.5) / 3, target = 0.51;
const lower = 0.055, upper = 0.085, scales = [1, 2, 4, 8];
const force = 2e-5;
function check(ok, reason) {
  if (!ok) throw new Error(reason);
}

function geometry(scale, shift, phase = 0) {
  const low = 0.35 * scale + phase, high = (10.65 + shift) * scale + phase;
  const first = Math.ceil(low), last = Math.floor(high);
  const a = first - low, b = high - last;
  check(a > 0 && b > 0 && a !== 0.5 && b !== 0.5 && last > first,
        "ambiguous wall or interpolation branch");
  return {n: last - first + 1, a, b, g: force / scale ** 3, scale};
}

// The quadrature includes two zero-velocity wall values. Differentiate the
// last trapezoid's width as well as the velocity. Flux per unit depth is
// invariant under diffusive scaling (dx=1/scale, dt=dx^2).
function integrate({n, a, b, scale}, velocity, tangent) {
  let flux = 0, slope = 0;
  for (let i = 0; i < n; ++i) {
    const w = i === 0 ? (1 + a) / 2 : i === n - 1 ? (1 + b) / 2 : 1;
    flux += w * velocity[i];
    slope += w * tangent[i];
  }
  return {flux, slope: scale * (slope + velocity[n - 1] / 2)};
}

// Exact discrete profile for the stated BGK and exact-difference forcing.
// Its offset from the no-slip parabola is affine between two BFL wall slips.
function discrete(grid) {
  const {n, a, b, g} = grid, height = n - 1 + a + b;
  const slip = q => g * (2 * tau - 1 + 3 * Math.abs(q - 0.5) - q * q / (2 * nu));
  const v = [], d = [];
  for (let i = 0; i < n; ++i) {
    const z = (i + a) / height;
    v.push(g * (i + a) * (n - 1 - i + b) / (2 * nu) + (1 - z) * slip(a) + z * slip(b));
    d.push(g * (i + a) / (2 * nu) + z * (g * (3 * Math.sign(b - 0.5) - b / nu)
                                        - (slip(b) - slip(a)) / height));
  }
  return {v, d, ...integrate(grid, v, d)};
}

// Independent time march from rest. Rows 0..2 are horizontal, up and down
// differences. Rows 3..5 are their forward tangents with respect to b.
function march(grid, maxSteps = 60 * grid.n ** 2) {
  const {n, a, b, g} = grid, end = n - 1;
  const zeros = () => new Float64Array(n);
  const [h, p, m, dh, dp, dm, P, M, dP, dM, v, d] = Array.from({length: 12}, zeros);
  const keep = 1 - 1 / tau;
  const reflect = (q, out, upstream, back) => q < 0.5
    ? -2 * q * out - (1 - 2 * q) * upstream
    : back - (out + back) / (2 * q);
  for (let step = 1; step <= maxSteps; ++step) {
    for (let i = 0; i < n; ++i) {
      const w = ((h[i] + p[i] + m[i]) / tau + g) / 6;
      const dw = (dh[i] + dp[i] + dm[i]) / (6 * tau);
      h[i] = keep * h[i] + 4 * w;
      P[i] = keep * p[i] + w;
      M[i] = keep * m[i] + w;
      dh[i] = keep * dh[i] + 4 * dw;
      dP[i] = keep * dp[i] + dw;
      dM[i] = keep * dm[i] + dw;
    }
    for (let i = 1; i < n; ++i) {
      p[i] = P[i - 1];
      m[i - 1] = M[i];
      dp[i] = dP[i - 1];
      dm[i - 1] = dM[i];
    }
    p[0] = reflect(a, M[0], M[1], P[0]);
    m[end] = reflect(b, P[end], P[end - 1], M[end]);
    dp[0] = reflect(a, dM[0], dM[1], dP[0]);
    dm[end] = reflect(b, dP[end], dP[end - 1], dM[end])
      + (b < 0.5 ? 2 * (P[end - 1] - P[end]) : (P[end] + M[end]) / (2 * b * b));
    if (step % 128 !== 0) continue;
    let dv = 0, dd = 0, vmax = 0, dmax = 0;
    for (let i = 0; i < n; ++i) {
      const speed = h[i] + p[i] + m[i] + g / 2, slope = dh[i] + dp[i] + dm[i];
      dv = Math.max(dv, Math.abs(speed - v[i]));
      dd = Math.max(dd, Math.abs(slope - d[i]));
      vmax = Math.max(vmax, Math.abs(speed));
      dmax = Math.max(dmax, Math.abs(slope));
      v[i] = speed;
      d[i] = slope;
    }
    const change = Math.max(dv / vmax, dd / dmax);
    if (change < 1e-12) {
      const exact = discrete(grid);
      for (let i = 0; i < n; ++i) {
        check(Math.abs(v[i] - exact.v[i]) < 2e-9 * vmax, "steady velocity mismatch");
        check(Math.abs(d[i] - exact.d[i]) < 2e-9 * dmax, "steady tangent mismatch");
      }
      return {...integrate(grid, v, d), steps: step, change};
    }
  }
  throw new Error("velocity or tangent did not converge");
}

function split(scale, shift, solve, phase = 0) {
  const left = solve(geometry(scale, shift, phase)), right = solve(geometry(scale, -shift, phase));
  const total = left.flux + right.flux;
  const share = left.flux / total;
  const slope = (left.slope * right.flux + right.slope * left.flux) / total ** 2;
  check(Number.isFinite(share) && share > 0 && share < 1 && Number.isFinite(slope) && slope > 0,
        "invalid flux or nonmonotone split");
  return {share, slope, left, right};
}

function verifyInterval(scale, lo, hi) {
  for (const sign of [-1, 1]) {
    const a = geometry(scale, sign * lo), b = geometry(scale, sign * hi);
    check(a.n === b.n && (a.b - 0.5) * (b.b - 0.5) > 0, "topology or BFL branch changes");
  }
}

// Smallest transfer satisfying the share constraint on the given interval.
// The signed residual brackets the active constraint. Reject invalid inputs.
function design(scale, goal = target) {
  verifyInterval(scale, lower, upper);
  let lo = lower, hi = upper;
  const left = split(scale, lo, discrete), right = split(scale, hi, discrete);
  check(left.share < goal && goal < right.share, "active target must lie inside bracket");
  let x = (lo + hi) / 2;
  for (let iter = 1; iter <= 16; ++iter) {
    const {share, slope} = split(scale, x, discrete);
    const error = share - goal;
    if (Math.abs(error) <= 1e-13) return {x, iter};
    if (error > 0) hi = x;
    else lo = x;
    const trial = x - error / slope;
    x = lo < trial && trial < hi ? trial : (lo + hi) / 2;
  }
  throw new Error("split optimizer did not converge");
}

function continuum(x) {
  const l = (10.3 + x) ** 3, r = (10.3 - x) ** 3;
  return l / (l + r);
}

// A second design problem. On the 8x mesh search a quantized geometry
// interval using 32 translations. Membership is rebuilt at each trial.
// This search needs no derivative across a topology or BFL branch switch.
function continuumSlope(x) {
  const f = continuum(x);
  return 3 * f * (1 - f) * (1 / (10.3 + x) + 1 / (10.3 - x));
}

function phaseCheck(scale, shift, count) {
  const samples = Array.from({length: count}, (_, i) => {
    const offset = (i + 0.5) / count;
    const {share, slope} = split(scale, shift, discrete, offset);
    return {offset, share, slope};
  });
  const worst = samples.reduce((a, b) => a.share < b.share ? a : b);
  const max = Math.max(...samples.map(row => row.share));
  const slopeError = Math.max(...samples.map(row => Math.abs(row.slope / continuumSlope(shift) - 1)));
  return {scale, count, worst, max, slopeError, misses: samples.filter(row => row.share < target).length};
}

function robustDesign(nominal) {
  const scale = 8, count = 32, ticks = 100000;
  const first = Math.round(lower * ticks), last = Math.round(upper * ticks);
  for (let k = first; k <= last; ++k) {
    const x = k / ticks;
    let pass = true;
    for (let i = 0; i < count; ++i) {
      if (split(scale, x, discrete, (i + 0.5) / count).share < target) {
        pass = false;
        break;
      }
    }
    if (!pass) continue;
    const training = phaseCheck(scale, x, count);
    const previous = phaseCheck(scale, (k - 1) / ticks, count);
    const holdout = [8, 16, 32].map(r => phaseCheck(r, x, 509));
    const nominalHoldout = phaseCheck(scale, nominal, 509);
    const replay = split(scale, x, march, holdout[0].worst.offset);
    check(previous.misses > 0 && training.misses === 0, "quantized minimum was not bracketed");
    check(holdout.every(row => row.misses === 0 && row.max - target < 2e-4),
          "held-out split outside target band");
    check(replay.share >= target && Math.abs(replay.share - holdout[0].worst.share) < 1e-9,
          "worst held-out point failed time integration");
    return {shift: x, heights: [10.3 + x, 10.3 - x], continuumShare: continuum(x),
            tick: 1 / ticks, candidates: k - first + 1, training, previous,
            nominalHoldout, holdout, replay};
  }
  throw new Error("no feasible quantized shift");
}

function report() {
  const ideal = 10.3 * Math.tanh(Math.log(target / (1 - target)) / 6);
  const coarse = design(1).x;
  const baseline = geometry(1, 0), sensor = discrete(baseline);
  const sensorContinuum = force * (5 - 0.35) / (2 * nu);
  const sensorCheck = {row: 5, speed: sensor.v[4], slope: sensor.d[4], continuumSlope: sensorContinuum,
                       relativeError: Math.abs(sensor.d[4] / sensorContinuum - 1)};
  const rows = scales.map(scale => {
    const {x, iter} = design(scale);
    const measured = split(scale, x, march), delta = 1e-4;
    const minus = split(scale, x - delta, march), plus = split(scale, x + delta, march);
    const fd = (plus.share - minus.share) / (2 * delta);
    const relativeError = Math.abs(measured.slope / fd - 1);
    check(relativeError < 1e-6, "tangent and reconverged central difference disagree");
    check(minus.share < target && plus.share > target, "constraint has no local crossing");
    check(Math.abs(measured.share - target) < 1e-9, "independent split misses target");
    const shiftError = Math.abs(x / ideal - 1);
    return {scale, shift: x, iterations: iter, heights: [10.3 + x, 10.3 - x],
            measured, fd, relativeError, shiftError, continuumShare: continuum(x),
            continuumSlopeError: Math.abs(measured.slope / continuumSlope(x) - 1),
            coarseReplay: split(scale, coarse, discrete).share};
  });
  check(rows[3].shiftError < 0.002, "refined geometry misses continuum shift");
  return {schema: "channel-split-v1", target, ideal, baselineShare: continuum(0), sensorCheck, rows,
          robust: robustDesign(rows[3].shift)};
}

function mustReject(callback, reason) {
  try { callback(); }
  catch (err) { if (err.message.includes(reason)) return; throw err; }
  throw new Error("missing rejection: " + reason);
}
mustReject(() => design(1, 0.9), "inside bracket");
mustReject(() => verifyInterval(8, 0, upper), "topology");
mustReject(() => verifyInterval(4, 0, upper), "BFL branch");
mustReject(() => march(geometry(1, 0), 128), "did not converge");
console.log(JSON.stringify(report(), null, 2));
