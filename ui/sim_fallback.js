// ============================================================================
// Standalone Browser Physics Engine (Exact JS port of code/fastSim.jl)
// Used automatically if Julia server is offline, or for live Julia-vs-JS speed comparison.
// ============================================================================

(function (global) {
  "use strict";

  const REGION_C1 = [-4.428, 26.0, 159.0, -13.7];
  const REGION_C2 = [1.842, 37.0, 170.0, 0.500];
  const REGION_C3 = [0.0, 0.0797, 0.3664, 0.0];
  const REGION_C4 = [8.12e-3, 0.0, 0.0, 0.0];

  function log10DMonomer(wp, dT, unitShift = 14.0) {
    const a1 = REGION_C1[0] + dT * REGION_C3[0];
    const a2 = REGION_C1[1] + dT * REGION_C3[1];
    const a3 = REGION_C1[2] + dT * REGION_C3[2];
    const a4 = REGION_C1[3] + dT * REGION_C3[3];

    const b1 = REGION_C2[0] - dT * REGION_C4[0];
    const b2 = REGION_C2[1] - dT * REGION_C4[1];
    const b3 = REGION_C2[2] - dT * REGION_C4[2];
    const b4 = REGION_C2[3] - dT * REGION_C4[3];

    const r2 = (a1 - a2) / (b1 - b2);
    const r3 = (a2 - a3) / (b2 - b3);
    const r4 = (a3 - a4) / (b3 - b4);

    if (wp >= r4) return (a4 - b4 * wp) + unitShift;
    if (wp >= r3) return (a3 - b3 * wp) + unitShift;
    if (wp >= r2) return (a2 - b2 * wp) + unitShift;
    return (a1 - b1 * wp) + unitShift;
  }

  function foxTgCelsius(wp, tgPolyC, tgMonC) {
    const w = Math.min(1.0, Math.max(0.0, wp));
    const invTg = (w / (tgPolyC + 273.15)) + ((1.0 - w) / (tgMonC + 273.15));
    return (1.0 / invTg) - 273.15;
  }

  function radicalDiffusionNm2s(wp, dT, zmer) {
    const dMon = Math.pow(10.0, log10DMonomer(wp, dT, 14.0));
    return dMon / Math.pow(zmer, 0.5 + 1.75 * wp);
  }

  function propagationIntervalSec(wp, tempC, mw = 142.2, kpA = 2.673e6, kpEa = 22.36e3) {
    if (wp >= 1.0 - 1e-12) return Infinity;
    const R = 8.314;
    const M = ((1.0 - wp) / mw) * 1000.0;
    const kp = kpA * Math.exp(-kpEa / (R * (tempC + 273.15)));
    return 1.0 / (kp * M);
  }

  function wpPiecewiseLinear(wpInit, wpEnd, startTime, endTime, curTime) {
    if (curTime <= startTime || endTime <= startTime) return wpInit;
    if (curTime >= endTime) return wpEnd;
    return wpInit + (wpEnd - wpInit) * ((curTime - startTime) / (endTime - startTime));
  }

  function normalQuantileUpper(confidence) {
    const c = Math.min(1 - 1e-6, Math.max(1e-6, confidence));
    const p = 0.5 * (1.0 + c);
    const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.3577518672690, -30.66479806614716, 2.506628277459239];
    const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
    const cc = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
    if (p < 0.97575) {
      const q = p - 0.5;
      const r = q * q;
      return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
             (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    }
    const q = Math.sqrt(-2.0 * Math.log(1.0 - p));
    return -(((((cc[0] * q + cc[1]) * q + cc[2]) * q + cc[3]) * q + cc[4]) * q + cc[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  }

  function minTimeForStepsize(maxStepNm, dRadMax, confidence = 0.90) {
    const zQ = normalQuantileUpper(confidence);
    const l2StdTau1 = Math.sqrt(6.0 * Math.max(dRadMax, 1e-30));
    const ratio = maxStepNm / (zQ * l2StdTau1);
    return ratio * ratio;
  }

  // Fast deterministic Mulberry32 PRNG + Box-Muller normal generator
  function createRng(seed) {
    let s = (seed >>> 0) || ((Math.random() * 0xffffffff) >>> 0) || 123456789;
    let spare = null;
    function uniform() {
      s = (s + 0x6D2B79F5) | 0;
      let t = Math.imul(s ^ (s >>> 15), 1 | s);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296.0;
    }
    function randn() {
      if (spare !== null) {
        const v = spare;
        spare = null;
        return v;
      }
      let u = 0, v = 0;
      while (u === 0) u = uniform();
      while (v === 0) v = uniform();
      const mag = Math.sqrt(-2.0 * Math.log(u));
      spare = mag * Math.sin(2.0 * Math.PI * v);
      return mag * Math.cos(2.0 * Math.PI * v);
    }
    return { uniform, randn };
  }

  function closestDistToOrigin(ax, ay, az, bx, by, bz) {
    const dx = bx - ax, dy = by - ay, dz = bz - az;
    const len2 = dx * dx + dy * dy + dz * dz;
    if (len2 <= 0.0) return Math.sqrt(ax * ax + ay * ay + az * az);
    let t = -(ax * dx + ay * dy + az * dz) / len2;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    const cx = ax + t * dx, cy = ay + t * dy, cz = az + t * dz;
    return Math.sqrt(cx * cx + cy * cy + cz * cz);
  }

  function sphereIntersections(px, py, pz, vx, vy, vz, dt, Reff) {
    const dpx = vx * dt, dpy = vy * dt, dpz = vz * dt;
    const a = dpx * dpx + dpy * dpy + dpz * dpz;
    let t1 = 1.0, t2 = 1.0;
    if (a <= 0.0) return [t1, t2];
    const b = 2.0 * (px * dpx + py * dpy + pz * dpz);
    const c = (px * px + py * py + pz * pz) - Reff * Reff;
    const disc = b * b - 4.0 * a * c;
    if (disc > 0.0) {
      const s = Math.sqrt(disc);
      const inv2a = 0.5 / a;
      const r1 = (-b + s) * inv2a;
      if (r1 >= 0.0 && r1 < t1) t1 = r1;
      const r2 = (-b - s) * inv2a;
      if (r2 >= 0.0 && r2 < t2) t2 = r2;
    }
    return [t1, t2];
  }

  function locateLayer(rInner, r) {
    let idx = 0;
    for (let k = 1; k < rInner.length; k++) {
      if (r >= rInner[k]) idx = k;
      else break;
    }
    return idx;
  }

  const DEFAULT_STEP_CAP = 50000;
  const HARD_STEP_CEILING = 10000000;

  function estimateStepPlan(payload) {
    const rawLayers = payload.layers || [];
    const L = rawLayers.length;
    if (L === 0) {
      return {
        totalTimeSec: 0, dRadMax: 0, requestedSteps: 1000, cappedSteps: 1000,
        exceedsCap: false, stepCap: DEFAULT_STEP_CAP, rmsStepRequestedNm: 0,
        rmsStepCappedNm: 0, maxStepRequestedNm: 0, maxStepCappedNm: 0
      };
    }
    const rxnTemp = Number(payload.reaction_temp_c ?? 70.0);
    const tMon = Number(payload.t_monomer_c ?? -106.0);
    const useFox = Boolean(payload.use_fox_tg);
    const startWpT = Math.max(0.0, Number(payload.start_wp_time ?? 0.0));
    const endWpT = Math.max(1e-6, Number(payload.end_wp_time ?? 1800.0));
    const mw = Math.max(1.0, Number(payload.mw ?? 142.2));
    const kpA = Math.max(1.0, Number(payload.kp_A ?? 2.673e6));
    const kpEa = Math.max(0.0, Number(payload.kp_Ea ?? 22.36e3));
    const zmerInit = Math.max(1, Math.round(Number(payload.zmer_init ?? 4)));
    const nProp = Math.max(1, Math.round(Number(payload.n_prop_steps ?? 20)));
    const tauMode = payload.tau_mode || "fixed_steps";
    const conf = Number(payload.step_confidence ?? 0.90);

    const wpInits = rawLayers.map((l) => Math.min(0.999999, Math.max(0.0, Number(l.wp_init ?? 0.8))));
    const wpEnds = rawLayers.map((l) => Math.min(1.0, Math.max(0.0, Number(l.wp_end ?? 1.0))));
    const dRadInit = rawLayers.map((l, k) => {
      const effTg = useFox ? foxTgCelsius(wpInits[k], Number(l.tg ?? 45.1), tMon) : Number(l.tg ?? 45.1);
      return radicalDiffusionNm2s(wpInits[k], rxnTemp - effTg, zmerInit);
    });
    const dRadMax = Math.max(...dRadInit);

    let tSched = 0.0;
    for (let k = 0; k < nProp; k++) {
      const wp = wpPiecewiseLinear(wpInits[L - 1], wpEnds[L - 1], startWpT, endWpT, tSched);
      const dtp = propagationIntervalSec(wp, rxnTemp, mw, kpA, kpEa);
      if (!Number.isFinite(dtp) || dtp > 1e9) break;
      tSched += dtp;
    }
    if (tSched <= 0.0) {
      const minWp = Math.min(...wpInits);
      const dtp = propagationIntervalSec(Math.min(0.999, minWp), rxnTemp, mw, kpA, kpEa);
      tSched = dtp * nProp;
    }

    let requestedSteps;
    if (tauMode === "adaptive_step") {
      const tauEst = minTimeForStepsize(Math.max(0.1, Number(payload.max_step_nm ?? 30.0)), dRadMax, conf);
      const raw = Number.isFinite(tauEst) && tauEst > 0 ? Math.ceil(tSched / tauEst) : DEFAULT_STEP_CAP;
      requestedSteps = Math.min(HARD_STEP_CEILING, Math.max(10, raw));
    } else {
      requestedSteps = Math.min(HARD_STEP_CEILING, Math.max(10, Math.round(Number(payload.n_time_steps ?? 1000))));
    }
    const cappedSteps = Math.min(DEFAULT_STEP_CAP, requestedSteps);
    const tauReq = tSched / requestedSteps;
    const tauCap = tSched / cappedSteps;
    const zQ = normalQuantileUpper(conf);
    const rmsStepRequestedNm = Math.sqrt(6.0 * dRadMax * tauReq);
    const rmsStepCappedNm = Math.sqrt(6.0 * dRadMax * tauCap);

    return {
      totalTimeSec: tSched,
      dRadMax,
      requestedSteps,
      cappedSteps,
      exceedsCap: requestedSteps > DEFAULT_STEP_CAP,
      stepCap: DEFAULT_STEP_CAP,
      rmsStepRequestedNm,
      rmsStepCappedNm,
      maxStepRequestedNm: zQ * rmsStepRequestedNm,
      maxStepCappedNm: zQ * rmsStepCappedNm
    };
  }

  function runSimulationJS(payload) {
    const t0 = performance.now();
    const rawLayers = payload.layers || [];
    const L = rawLayers.length;
    const rInner = new Float64Array(L);
    const rOuter = new Float64Array(L);
    const layerTg = new Float64Array(L);
    const layerWpInit = new Float64Array(L);
    const layerWpEnd = new Float64Array(L);

    let prevR = 0.0;
    for (let i = 0; i < L; i++) {
      rInner[i] = prevR;
      rOuter[i] = Number(rawLayers[i].r_outer);
      layerTg[i] = Number(rawLayers[i].tg);
      layerWpInit[i] = Math.min(0.999999, Math.max(0.0, Number(rawLayers[i].wp_init)));
      layerWpEnd[i] = Math.min(1.0, Math.max(0.0, Number(rawLayers[i].wp_end ?? 1.0)));
      prevR = rOuter[i];
    }
    const RParticle = rOuter[L - 1];
    const rxnTemp = Number(payload.reaction_temp_c ?? 70.0);
    const tMon = Number(payload.t_monomer_c ?? -106.0);
    const useFox = Boolean(payload.use_fox_tg);
    const startWpT = Math.max(0.0, Number(payload.start_wp_time ?? 0.0));
    const endWpT = Math.max(1e-6, Number(payload.end_wp_time ?? 1800.0));
    const mw = Math.max(1.0, Number(payload.mw ?? 142.2));
    const kpA = Math.max(1.0, Number(payload.kp_A ?? 2.673e6));
    const kpEa = Math.max(0.0, Number(payload.kp_Ea ?? 22.36e3));

    const N = Math.min(50000, Math.max(1, Math.round(Number(payload.n_radicals ?? 500))));
    const rRad = Math.min(0.45 * RParticle, Math.max(0.0, Number(payload.radical_radius_nm ?? 0.75)));
    const zmerInit = Math.max(1, Math.round(Number(payload.zmer_init ?? 4)));
    const nProp = Math.max(1, Math.round(Number(payload.n_prop_steps ?? 20)));
    const propMode = payload.prop_mode || "local";
    const tauMode = payload.tau_mode || "fixed_steps";
    const wallCollide = payload.wall_collide || "random";
    const eachStep = payload.each_step || "random";
    const initMode = payload.init_mode || "surface_random";
    const customInitR = Number(payload.custom_init_radius_nm ?? 0.0);

    const layerDMonInit = Array.from({ length: L }, (_, k) => {
      const effTg = useFox ? foxTgCelsius(layerWpInit[k], layerTg[k], tMon) : layerTg[k];
      return Math.pow(10.0, log10DMonomer(layerWpInit[k], rxnTemp - effTg, 14.0));
    });
    const layerDRadInit = Array.from({ length: L }, (_, k) => {
      const effTg = useFox ? foxTgCelsius(layerWpInit[k], layerTg[k], tMon) : layerTg[k];
      return radicalDiffusionNm2s(layerWpInit[k], rxnTemp - effTg, zmerInit);
    });

    // Reference propagation schedule
    const globalPropSchedule = [];
    let tSched = 0.0;
    for (let k = 0; k < nProp; k++) {
      const wp = wpPiecewiseLinear(layerWpInit[L - 1], layerWpEnd[L - 1], startWpT, endWpT, tSched);
      const dtp = propagationIntervalSec(wp, rxnTemp, mw, kpA, kpEa);
      if (!Number.isFinite(dtp) || dtp > 1e9) break;
      tSched += dtp;
      globalPropSchedule.push(tSched);
    }
    if (tSched <= 0.0) {
      const minWp = Math.min(...layerWpInit);
      const dtp = propagationIntervalSec(Math.min(0.999, minWp), rxnTemp, mw, kpA, kpEa);
      tSched = dtp * nProp;
      for (let k = 1; k <= nProp; k++) globalPropSchedule.push(dtp * k);
    }
    const TTotal = tSched;

    const allowStepOverride = Boolean(payload.allow_step_override);
    const dMax = Math.max(...layerDRadInit);
    let requestedSteps;
    if (tauMode === "adaptive_step") {
      const tauEst = minTimeForStepsize(Math.max(0.1, Number(payload.max_step_nm ?? 30.0)), dMax, Number(payload.step_confidence ?? 0.90));
      const rawReq = Number.isFinite(tauEst) && tauEst > 0 ? Math.ceil(TTotal / tauEst) : DEFAULT_STEP_CAP;
      requestedSteps = Math.min(HARD_STEP_CEILING, Math.max(10, rawReq));
    } else {
      requestedSteps = Math.min(HARD_STEP_CEILING, Math.max(10, Math.round(Number(payload.n_time_steps ?? 1000))));
    }
    const stepsWereClamped = !allowStepOverride && requestedSteps > DEFAULT_STEP_CAP;
    const nSteps = stepsWereClamped ? DEFAULT_STEP_CAP : requestedSteps;
    const tau = TTotal / nSteps;
    const rmsStepInitNm = Math.sqrt(6.0 * dMax * tau);

    const maxFrames = Math.min(nSteps + 1, Math.max(10, Math.round(Number(payload.max_recorded_frames ?? 150))));
    const frameStepSet = new Set();
    for (let i = 0; i < maxFrames; i++) {
      frameStepSet.add(Math.round((i * nSteps) / (maxFrames - 1)));
    }
    const frameStepIndices = Array.from(frameStepSet).sort((a, b) => a - b);
    const nFrames = frameStepIndices.length;
    const frameTimes = frameStepIndices.map((idx) => idx * tau);

    const nSample = Math.min(N, Math.max(0, Math.round(Number(payload.max_recorded_trajectories ?? 60))));
    const trajectories = Array.from({ length: nSample }, () => new Array(nFrames));

    const finalMinDepth = new Array(N);
    const finalRadius = new Array(N);
    const finalMinLayer = new Array(N);
    const finalZmer = new Array(N);
    const deepestLayerCounts = new Array(L).fill(0);

    const radFrameMinDepth = Array.from({ length: nFrames }, () => new Float64Array(N));
    const frameZmerSum = new Float64Array(nFrames);

    const nBins = Math.max(1, Math.ceil(RParticle));
    const radialBinCenters = Array.from({ length: nBins }, (_, b) => b + 0.5);
    const totalDwellLayer = new Float64Array(L);
    const totalDwellBin = new Float64Array(nBins);
    const velSqSum = new Float64Array(L);
    const velCnt = new Float64Array(L);

    const RWall = Math.max(1e-9, RParticle - rRad);
    const RInitSurf = Math.max(0.0, RParticle - rRad * (1.0 + 1e-9));
    const baseSeed = Number(payload.seed) > 0 ? Number(payload.seed) : ((Date.now() & 0x7fffffff) || 42);

    function layerWpAndD(lIdx, t, z) {
      const wp = wpPiecewiseLinear(layerWpInit[lIdx], layerWpEnd[lIdx], startWpT, endWpT, t);
      const effTg = useFox ? foxTgCelsius(wp, layerTg[lIdx], tMon) : layerTg[lIdx];
      return [wp, radicalDiffusionNm2s(wp, rxnTemp - effTg, z)];
    }

    function randomUnit(rng) {
      const phi = 2.0 * Math.PI * rng.uniform();
      const cosT = 2.0 * rng.uniform() - 1.0;
      const sinT = Math.sqrt(Math.max(0.0, 1.0 - cosT * cosT));
      return [sinT * Math.cos(phi), sinT * Math.sin(phi), cosT];
    }

    const state = { px: 0, py: 0, pz: 0, vx: 0, vy: 0, vz: 0, lIdx: 0, sig: 0 };

    function advanceMultilayer(zmer, tCur, dt, rng) {
      let tempDt = dt;
      let minD = Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz);
      let postTrans = false;
      let guard = 0;

      while (tempDt > 1e-18 && guard < 256) {
        guard++;
        let bestT = 1.0, bestM = -1, secT = 1.0, secM = -1;
        for (let m = 1; m < L; m++) {
          const [t1, t2] = sphereIntersections(state.px, state.py, state.pz, state.vx, state.vy, state.vz, tempDt, rInner[m]);
          if (t1 < bestT) { secT = bestT; secM = bestM; bestT = t1; bestM = m; }
          else if (t1 < secT) { secT = t1; secM = m; }
          if (t2 < bestT) { secT = bestT; secM = bestM; bestT = t2; bestM = m; }
          else if (t2 < secT) { secT = t2; secM = m; }
        }

        let transT = postTrans ? secT : bestT;
        const hitM = postTrans ? secM : bestM;

        if (transT === 0.0 && hitM > 0 && !postTrans) {
          const inward = (-state.px * state.vx - state.py * state.vy - state.pz * state.vz) > 0.0;
          const newL = Math.max(0, hitM - (inward ? 1 : 0));
          if (newL !== state.lIdx) {
            state.lIdx = newL;
            const [, dNew] = layerWpAndD(state.lIdx, tCur, zmer);
            const newSig = Math.sqrt(2.0 * dNew / tau);
            if (state.sig > 0.0) {
              const sc = newSig / state.sig;
              state.vx *= sc; state.vy *= sc; state.vz *= sc;
            }
            state.sig = newSig;
          }
          postTrans = true;
          continue;
        } else if (transT < 1.0 && hitM > 0) {
          const ex = state.px + state.vx * (transT * tempDt);
          const ey = state.py + state.vy * (transT * tempDt);
          const ez = state.pz + state.vz * (transT * tempDt);
          if (Math.sqrt(ex * ex + ey * ey + ez * ez) > RWall + 1e-9) {
            transT = 1.0;
          }
        }

        if (transT < 1.0 && hitM > 0) {
          let dtSeg = transT * tempDt;
          let nx = state.px + state.vx * dtSeg;
          let ny = state.py + state.vy * dtSeg;
          let nz = state.pz + state.vz * dtSeg;
          if (nx === state.px && ny === state.py && nz === state.pz && transT < 1e-10) {
            const vn = Math.sqrt(state.vx * state.vx + state.vy * state.vy + state.vz * state.vz);
            dtSeg = Math.min(vn > 0 ? 1.0 / (vn * 1e8) : tempDt * 1e-10, tempDt * 1e-10);
            nx = state.px + state.vx * dtSeg;
            ny = state.py + state.vy * dtSeg;
            nz = state.pz + state.vz * dtSeg;
          }
          const dSeg = closestDistToOrigin(state.px, state.py, state.pz, nx, ny, nz);
          if (dSeg < minD) minD = dSeg;
          totalDwellLayer[state.lIdx] += dtSeg;
          const rMid = 0.5 * (Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz) + Math.sqrt(nx * nx + ny * ny + nz * nz));
          totalDwellBin[Math.min(nBins - 1, Math.max(0, Math.floor(rMid)))] += dtSeg;

          state.px = nx; state.py = ny; state.pz = nz;
          tempDt -= dtSeg;
          tCur += dtSeg;

          const inward = (-state.px * state.vx - state.py * state.vy - state.pz * state.vz) > 0.0;
          const newL = Math.max(0, hitM - (inward ? 1 : 0));
          if (newL !== state.lIdx) {
            state.lIdx = newL;
            const [, dNew] = layerWpAndD(state.lIdx, tCur, zmer);
            const newSig = Math.sqrt(2.0 * dNew / tau);
            if (state.sig > 0.0) {
              const sc = newSig / state.sig;
              state.vx *= sc; state.vy *= sc; state.vz *= sc;
            }
            state.sig = newSig;
          }
          postTrans = false;
        } else {
          const tx = state.px + state.vx * tempDt;
          const ty = state.py + state.vy * tempDt;
          const tz = state.pz + state.vz * tempDt;
          let tWall = 1.0;
          if (Math.sqrt(tx * tx + ty * ty + tz * tz) >= RWall) {
            tWall = sphereIntersections(state.px, state.py, state.pz, state.vx, state.vy, state.vz, tempDt, RWall)[0];
          }
          const dtSeg = tWall * tempDt;
          let nx = state.px + state.vx * dtSeg;
          let ny = state.py + state.vy * dtSeg;
          let nz = state.pz + state.vz * dtSeg;
          const rn = Math.sqrt(nx * nx + ny * ny + nz * nz);
          if (rn > RWall) {
            const cl = (RWall * (1.0 - 1e-12)) / rn;
            nx *= cl; ny *= cl; nz *= cl;
          }
          const dSeg = closestDistToOrigin(state.px, state.py, state.pz, nx, ny, nz);
          if (dSeg < minD) minD = dSeg;
          totalDwellLayer[state.lIdx] += dtSeg;
          const rMid = 0.5 * (Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz) + Math.sqrt(nx * nx + ny * ny + nz * nz));
          totalDwellBin[Math.min(nBins - 1, Math.max(0, Math.floor(rMid)))] += dtSeg;

          state.px = nx; state.py = ny; state.pz = nz;
          tempDt -= dtSeg;
          tCur += dtSeg;

          if (tWall < 1.0) {
            const rp = Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz) || 1.0;
            const nix = -state.px / rp, niy = -state.py / rp, niz = -state.pz / rp;
            if (wallCollide === "reflect") {
              const dp = nix * state.vx + niy * state.vy + niz * state.vz;
              state.vx -= 2.0 * dp * nix;
              state.vy -= 2.0 * dp * niy;
              state.vz -= 2.0 * dp * niz;
            } else if (wallCollide === "rand_dir") {
              const mag = state.sig * Math.sqrt(3.0);
              for (let k = 0; k < 32; k++) {
                const [ux, uy, uz] = randomUnit(rng);
                if (ux * nix + uy * niy + uz * niz > 0.0) {
                  state.vx = mag * ux; state.vy = mag * uy; state.vz = mag * uz;
                  break;
                }
              }
              const dp = nix * state.vx + niy * state.vy + niz * state.vz;
              if (dp <= 0.0) {
                state.vx -= 2.0 * dp * nix; state.vy -= 2.0 * dp * niy; state.vz -= 2.0 * dp * niz;
              }
            } else {
              for (let k = 0; k < 64; k++) {
                const cx = state.sig * rng.randn(), cy = state.sig * rng.randn(), cz = state.sig * rng.randn();
                if (cx * nix + cy * niy + cz * niz > 0.0) {
                  state.vx = cx; state.vy = cy; state.vz = cz;
                  break;
                }
              }
              const dp = nix * state.vx + niy * state.vy + niz * state.vz;
              if (dp <= 0.0) {
                state.vx -= 2.0 * dp * nix; state.vy -= 2.0 * dp * niy; state.vz -= 2.0 * dp * niz;
              }
            }
          }
          postTrans = false;
          if (dtSeg <= 0.0 && tWall === 0.0) {
            state.px *= (1.0 - 1e-11); state.py *= (1.0 - 1e-11); state.pz *= (1.0 - 1e-11);
          }
        }
      }
      return minD;
    }

    for (let j = 0; j < N; j++) {
      const rng = createRng(baseSeed + Math.imul(j + 1, 2654435761));
      if (initMode === "surface_point") {
        state.px = -RInitSurf; state.py = 0.0; state.pz = 0.0;
      } else if (initMode === "uniform_volume") {
        const r0 = RInitSurf * Math.cbrt(rng.uniform());
        const [ux, uy, uz] = randomUnit(rng);
        state.px = r0 * ux; state.py = r0 * uy; state.pz = r0 * uz;
      } else if (initMode === "custom_radius") {
        const r0 = Math.min(RInitSurf, Math.max(0.0, customInitR));
        const [ux, uy, uz] = randomUnit(rng);
        state.px = r0 * ux; state.py = r0 * uy; state.pz = r0 * uz;
      } else {
        const [ux, uy, uz] = randomUnit(rng);
        state.px = RInitSurf * ux; state.py = RInitSurf * uy; state.pz = RInitSurf * uz;
      }

      let minDepth = Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz);
      state.lIdx = locateLayer(rInner, minDepth);
      let zmer = zmerInit;
      const [, d0] = layerWpAndD(state.lIdx, 0.0, zmer);
      state.sig = Math.sqrt(2.0 * d0 / tau);
      state.vx = state.sig * rng.randn();
      state.vy = state.sig * rng.randn();
      state.vz = state.sig * rng.randn();

      let nextPropIdx = 0;
      let propHazard = 0.0;
      let framePtr = 0;

      if (frameStepIndices[0] === 0) {
        radFrameMinDepth[0][j] = minDepth;
        frameZmerSum[0] += zmer;
        if (j < nSample) {
          trajectories[j][0] = [+state.px.toFixed(3), +state.py.toFixed(3), +state.pz.toFixed(3), zmer];
        }
        framePtr = 1;
      }

      for (let step = 1; step <= nSteps; step++) {
        const tStart = (step - 1) * tau;
        const [, dCur] = layerWpAndD(state.lIdx, tStart, zmer);
        state.sig = Math.sqrt(2.0 * dCur / tau);
        if (eachStep === "random") {
          state.vx = state.sig * rng.randn();
          state.vy = state.sig * rng.randn();
          state.vz = state.sig * rng.randn();
        } else if (eachStep === "rand_dir") {
          const mag = state.sig * Math.sqrt(3.0);
          const [ux, uy, uz] = randomUnit(rng);
          state.vx = mag * ux; state.vy = mag * uy; state.vz = mag * uz;
        } else {
          const vn = Math.sqrt(state.vx * state.vx + state.vy * state.vy + state.vz * state.vz);
          const mag = state.sig * Math.sqrt(3.0);
          if (vn > 0) {
            const sc = mag / vn;
            state.vx *= sc; state.vy *= sc; state.vz *= sc;
          }
        }

        if (zmer === zmerInit) {
          velSqSum[state.lIdx] += state.vx * state.vx + state.vy * state.vy + state.vz * state.vz;
          velCnt[state.lIdx] += 1;
        }

        if (propMode === "global") {
          let tCur = tStart;
          let remTau = tau;
          while (nextPropIdx < globalPropSchedule.length && globalPropSchedule[nextPropIdx] <= tCur + remTau + 1e-11 * tau) {
            const dtPre = Math.max(0.0, globalPropSchedule[nextPropIdx] - tCur);
            if (dtPre > 0.0) {
              const segM = advanceMultilayer(zmer, tCur, dtPre, rng);
              if (segM < minDepth) minDepth = segM;
              tCur += dtPre;
              remTau -= dtPre;
            }
            zmer += 1;
            nextPropIdx += 1;
            const [, dNew] = layerWpAndD(state.lIdx, tCur, zmer);
            const newSig = Math.sqrt(2.0 * dNew / tau);
            if (state.sig > 0.0) {
              const sc = newSig / state.sig;
              state.vx *= sc; state.vy *= sc; state.vz *= sc;
            }
            state.sig = newSig;
          }
          if (remTau > 0.0) {
            const segM = advanceMultilayer(zmer, tCur, remTau, rng);
            if (segM < minDepth) minDepth = segM;
          }
        } else {
          let tCur = tStart;
          let remTau = tau;
          while (remTau > 1e-18) {
            const [wpLoc] = layerWpAndD(state.lIdx, tCur, zmer);
            const dtPropLoc = propagationIntervalSec(wpLoc, rxnTemp, mw, kpA, kpEa);
            const dtToProp = Number.isFinite(dtPropLoc) ? (1.0 - propHazard) * dtPropLoc : Infinity;
            if (dtToProp <= remTau + 1e-11 * tau && (zmer - zmerInit) < nProp) {
              const dtPre = Math.min(remTau, Math.max(0.0, dtToProp));
              if (dtPre > 0.0) {
                const segM = advanceMultilayer(zmer, tCur, dtPre, rng);
                if (segM < minDepth) minDepth = segM;
                tCur += dtPre;
                remTau -= dtPre;
              }
              zmer += 1;
              propHazard = 0.0;
              const [, dNew] = layerWpAndD(state.lIdx, tCur, zmer);
              const newSig = Math.sqrt(2.0 * dNew / tau);
              if (state.sig > 0.0) {
                const sc = newSig / state.sig;
                state.vx *= sc; state.vy *= sc; state.vz *= sc;
              }
              state.sig = newSig;
            } else {
              if (Number.isFinite(dtPropLoc) && dtPropLoc > 0.0) {
                propHazard += remTau / dtPropLoc;
              }
              const segM = advanceMultilayer(zmer, tCur, remTau, rng);
              if (segM < minDepth) minDepth = segM;
              remTau = 0.0;
            }
          }
        }

        if (framePtr < nFrames && step === frameStepIndices[framePtr]) {
          radFrameMinDepth[framePtr][j] = minDepth;
          frameZmerSum[framePtr] += zmer;
          if (j < nSample) {
            trajectories[j][framePtr] = [+state.px.toFixed(3), +state.py.toFixed(3), +state.pz.toFixed(3), zmer];
          }
          framePtr++;
        }
      }

      const rFin = Math.sqrt(state.px * state.px + state.py * state.py + state.pz * state.pz);
      const minL1 = locateLayer(rInner, minDepth) + 1;
      finalMinDepth[j] = +minDepth.toFixed(4);
      finalRadius[j] = +rFin.toFixed(4);
      finalMinLayer[j] = minL1;
      finalZmer[j] = zmer;
      deepestLayerCounts[minL1 - 1]++;
    }

    const qs = [0.05, 0.25, 0.50, 0.75, 0.95];
    const frameDepthQuantiles = qs.map(() => new Array(nFrames));
    const frameLayerReachFrac = Array.from({ length: L }, () => new Array(nFrames));
    const sortedBuf = new Float64Array(N);

    for (let f = 0; f < nFrames; f++) {
      sortedBuf.set(radFrameMinDepth[f]);
      sortedBuf.sort();
      for (let qi = 0; qi < qs.length; qi++) {
        const pos = qs[qi] * (N - 1);
        const lo = Math.floor(pos), hi = Math.ceil(pos);
        frameDepthQuantiles[qi][f] = sortedBuf[lo] + (sortedBuf[hi] - sortedBuf[lo]) * (pos - lo);
      }
      for (let l = 0; l < L; l++) {
        const rLim = rOuter[l];
        let cnt = 0;
        while (cnt < N && sortedBuf[cnt] <= rLim) cnt++;
        frameLayerReachFrac[l][f] = cnt / N;
      }
    }

    const elapsedMs = +(performance.now() - t0).toFixed(2);

    return {
      engine: "browser-js",
      julia_version: null,
      elapsed_ms: elapsedMs,
      threads_used: 1,
      particle_radius_nm: RParticle,
      total_time_sec: TTotal,
      tau_sec: tau,
      n_steps: nSteps,
      requested_n_steps: requestedSteps,
      steps_were_clamped: stepsWereClamped,
      step_cap: DEFAULT_STEP_CAP,
      rms_step_init_nm: rmsStepInitNm,
      layer_r_inner: Array.from(rInner),
      layer_r_outer: Array.from(rOuter),
      layer_tg: Array.from(layerTg),
      layer_wp_init: Array.from(layerWpInit),
      layer_wp_end: Array.from(layerWpEnd),
      layer_d_mon_init: layerDMonInit,
      layer_d_rad_init: layerDRadInit,
      final_min_depth: finalMinDepth,
      final_radius: finalRadius,
      final_min_layer: finalMinLayer,
      final_zmer: finalZmer,
      deepest_layer_counts: deepestLayerCounts,
      layer_dwell_sec: Array.from(totalDwellLayer, (x) => x / N),
      radial_bin_centers: radialBinCenters,
      radial_dwell_sec: Array.from(totalDwellBin, (x) => x / N),
      frame_times: frameTimes,
      frame_zmer_mean: Array.from(frameZmerSum, (x) => x / N),
      frame_depth_quantiles: frameDepthQuantiles,
      frame_layer_reach_frac: frameLayerReachFrac,
      layer_rms_vel_sim: Array.from({ length: L }, (_, l) => velCnt[l] > 0 ? Math.sqrt(velSqSum[l] / velCnt[l]) : 0.0),
      layer_rms_vel_theo: layerDRadInit.map((d) => Math.sqrt(6.0 * d / tau)),
      trajectories
    };
  }

  global.BrowserSimEngine = {
    DEFAULT_STEP_CAP,
    log10DMonomer,
    foxTgCelsius,
    radicalDiffusionNm2s,
    propagationIntervalSec,
    wpPiecewiseLinear,
    estimateStepPlan,
    runSimulationJS
  };
})(window);
