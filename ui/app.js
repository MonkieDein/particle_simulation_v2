// ============================================================================
// Multi-Layer Particle Radical Diffusion Simulator — Frontend Application
// Connects to Julia Multi-Threaded Server (ui/server.jl) with automatic
// seamless fallback to BrowserSimEngine (ui/sim_fallback.js).
// ============================================================================

(function () {
  "use strict";

  // --- Scientific Presets from the Repository ---
  const PRESETS = {
    paper_10layer_mix: {
      layers: [
        { r_outer: 51.00, tg: 25.4,  wp_init: 0.80, wp_end: 1.0, name: "Core" },
        { r_outer: 57.19, tg: 25.4,  wp_init: 0.80, wp_end: 1.0, name: "Shell 1" },
        { r_outer: 62.11, tg: 45.1,  wp_init: 0.80, wp_end: 1.0, name: "Shell 2" },
        { r_outer: 66.21, tg: 102.1, wp_init: 0.80, wp_end: 1.0, name: "Shell 3" },
        { r_outer: 69.76, tg: 25.4,  wp_init: 0.80, wp_end: 1.0, name: "Shell 4" },
        { r_outer: 72.89, tg: 45.1,  wp_init: 0.80, wp_end: 1.0, name: "Shell 5" },
        { r_outer: 75.72, tg: 102.1, wp_init: 0.80, wp_end: 1.0, name: "Shell 6" },
        { r_outer: 78.31, tg: 25.4,  wp_init: 0.80, wp_end: 1.0, name: "Shell 7" },
        { r_outer: 80.68, tg: 45.1,  wp_init: 0.80, wp_end: 1.0, name: "Shell 8" },
        { r_outer: 82.88, tg: 102.1, wp_init: 0.80, wp_end: 1.0, name: "Shell 9" }
      ],
      reaction_temp_c: 70.0, start_wp_time: 0.0, end_wp_time: 1800.0,
      n_radicals: 1000, radical_radius_nm: 0.75, zmer_init: 4, n_prop_steps: 40,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 1000,
      init_mode: "surface_random", wall_collide: "random", each_step: "random", use_fox_tg: false
    },
    paper_2layer_barrier: {
      layers: [
        { r_outer: 51.00, tg: 25.4,  wp_init: 0.783, wp_end: 1.0, name: "Core" },
        { r_outer: 62.11, tg: 102.1, wp_init: 0.887, wp_end: 1.0, name: "Glassy Shell" }
      ],
      reaction_temp_c: 70.0, start_wp_time: 0.0, end_wp_time: 1800.0,
      n_radicals: 1000, radical_radius_nm: 0.75, zmer_init: 4, n_prop_steps: 80,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 1000,
      init_mode: "surface_random", wall_collide: "random", each_step: "random", use_fox_tg: false
    },
    wall_exp_mid_glassy: {
      layers: [
        { r_outer: 64.70, tg: 25.4,  wp_init: 0.767, wp_end: 1.0, name: "Core" },
        { r_outer: 67.70, tg: 25.4,  wp_init: 0.812, wp_end: 1.0, name: "Shell 1" },
        { r_outer: 71.85, tg: 25.4,  wp_init: 0.841, wp_end: 1.0, name: "Shell 2" },
        { r_outer: 75.20, tg: 102.1, wp_init: 0.880, wp_end: 1.0, name: "Glassy Wall" },
        { r_outer: 77.50, tg: 25.4,  wp_init: 0.841, wp_end: 1.0, name: "Shell 4" },
        { r_outer: 79.70, tg: 25.4,  wp_init: 0.812, wp_end: 1.0, name: "Outer Shell" }
      ],
      reaction_temp_c: 80.0, start_wp_time: 0.0, end_wp_time: 1800.0,
      n_radicals: 1000, radical_radius_nm: 0.50, zmer_init: 4, n_prop_steps: 60,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 1000,
      init_mode: "surface_random", wall_collide: "random", each_step: "random", use_fox_tg: false
    },
    gradient_wp_tg: {
      layers: [
        { r_outer: 35.0, tg: 95.0, wp_init: 0.92, wp_end: 1.0, name: "Dense Core" },
        { r_outer: 50.0, tg: 72.0, wp_init: 0.88, wp_end: 1.0, name: "Inner Mid" },
        { r_outer: 62.0, tg: 50.0, wp_init: 0.83, wp_end: 1.0, name: "Transition" },
        { r_outer: 72.0, tg: 32.0, wp_init: 0.78, wp_end: 1.0, name: "Swollen Mid" },
        { r_outer: 80.0, tg: 18.0, wp_init: 0.72, wp_end: 0.98, name: "Monomer Shell" }
      ],
      reaction_temp_c: 70.0, start_wp_time: 0.0, end_wp_time: 900.0,
      n_radicals: 1000, radical_radius_nm: 0.75, zmer_init: 3, n_prop_steps: 45,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 1000,
      init_mode: "surface_random", wall_collide: "random", each_step: "random", use_fox_tg: true
    },
    single_entry_plume: {
      layers: [
        { r_outer: 40.0, tg: 25.0, wp_init: 0.80, wp_end: 1.0, name: "Core" },
        { r_outer: 52.0, tg: 45.0, wp_init: 0.82, wp_end: 1.0, name: "Shell 1" },
        { r_outer: 61.0, tg: 85.0, wp_init: 0.85, wp_end: 1.0, name: "Semi-Glassy" },
        { r_outer: 70.0, tg: 30.0, wp_init: 0.78, wp_end: 1.0, name: "Entry Shell" }
      ],
      reaction_temp_c: 70.0, start_wp_time: 0.0, end_wp_time: 1200.0,
      n_radicals: 400, radical_radius_nm: 0.75, zmer_init: 4, n_prop_steps: 20,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 800,
      init_mode: "surface_point", wall_collide: "reflect", each_step: "random", use_fox_tg: false
    },
    uniform_baseline: {
      layers: [
        { r_outer: 75.0, tg: 35.0, wp_init: 0.80, wp_end: 1.0, name: "Homogeneous" }
      ],
      reaction_temp_c: 70.0, start_wp_time: 0.0, end_wp_time: 1800.0,
      n_radicals: 1000, radical_radius_nm: 0.75, zmer_init: 4, n_prop_steps: 40,
      prop_mode: "local", tau_mode: "fixed_steps", n_time_steps: 1000,
      init_mode: "surface_random", wall_collide: "random", each_step: "random", use_fox_tg: false
    }
  };

  const BUILT_IN_TITLES = {
    paper_10layer_mix: "Paper: 10-Layer Alternating Tg (82.88 nm)",
    paper_2layer_barrier: "Paper: Core + High-Tg Glassy Shell",
    wall_exp_mid_glassy: "Wall Study: Mid-Shell Glassy Barrier (6 Layers)",
    gradient_wp_tg: "Multi-Layer Per-Layer Wp & Tg Gradient",
    single_entry_plume: "3D Plume: Single Surface Entry Point (-R,0,0)",
    uniform_baseline: "Baseline: 1-Layer Homogeneous Particle"
  };

  const LOCAL_STORAGE_KEY = "particleSim_customPresets_v1";

  // --- Application State ---
  const appState = {
    layers: JSON.parse(JSON.stringify(PRESETS.paper_10layer_mix.layers)),
    activePresetId: "builtin:paper_10layer_mix",
    activePresetName: BUILT_IN_TITLES.paper_10layer_mix,
    isConfigModified: false,
    customPresets: [], // [{ id, name, config }]
    juliaBackendUrl: null,
    juliaInfo: null,
    lastResult: null,
    viewMode: "3d",         // "3d" | "2d"
    colorMode: "tg",        // "tg" | "diff"
    profileMetric: "logD",  // "logD" | "tg" | "wp"
    depthChartMode: "hist", // "hist" | "time" | "layers"
    diagChartMode: "dwell_layer", // "dwell_layer" | "dwell_dist" | "velocity"
    camera: { yaw: 0.55, pitch: 0.32, zoom: 1.0, dragging: false, lastX: 0, lastY: 0 },
    playback: { playing: true, frameIdx: 0, floatFrame: 0, lastTick: 0 }
  };

  const $ = (id) => document.getElementById(id);
  function numOr(raw, fallback) {
    if (raw === "" || raw === null || raw === undefined) return fallback;
    const v = Number(raw);
    return Number.isFinite(v) ? v : fallback;
  }

  // --- Color Utilities ---
  function colorForLayer(layer, idx, totalLayers, rxnTemp, zmerInit, useFox, tMon, mode) {
    const effTg = useFox
      ? window.BrowserSimEngine.foxTgCelsius(layer.wp_init, layer.tg, tMon)
      : layer.tg;
    if (mode === "diff") {
      const d = window.BrowserSimEngine.radicalDiffusionNm2s(layer.wp_init, rxnTemp - effTg, zmerInit);
      const logd = Math.log10(Math.max(d, 1e-4));
      // Map log10(D) from [1..8] -> rose/amber (slow) to cyan/emerald (fast)
      const t = Math.min(1, Math.max(0, (logd - 1.5) / 6.2));
      const hue = 350 + t * (185 - 350); // 350 (red-rose) -> 185 (cyan)
      return `hsl(${((hue % 360) + 360) % 360}, 82%, 56%)`;
    }
    // Mode "tg": compare effTg against rxnTemp
    const delta = effTg - rxnTemp; // > 0 glassy, < 0 rubbery
    if (delta > 15) return "#f43f5e";       // Strong Glassy (rose-red)
    if (delta > 0) return "#f59e0b";        // Mild Glassy (amber)
    if (delta > -28) return "#38bdf8";      // Intermediate Rubbery (sky cyan)
    return "#10b981";                       // Soft Rubbery (emerald)
  }

  function paletteColor(i, n) {
    const hue = 195 + (i / Math.max(1, n - 1)) * 145;
    return `hsl(${hue % 360}, 80%, 58%)`;
  }

  function formatSci(val) {
    if (!Number.isFinite(val)) return "∞";
    if (val === 0) return "0";
    const abs = Math.abs(val);
    if (abs >= 0.01 && abs < 1000) return val.toPrecision(3);
    return val.toExponential(2);
  }

  function formatTime(sec) {
    if (!Number.isFinite(sec)) return "—";
    if (sec >= 1.0) return `${sec.toFixed(3)} s`;
    if (sec >= 1e-3) return `${(sec * 1e3).toFixed(3)} ms`;
    return `${(sec * 1e6).toFixed(2)} µs`;
  }

  function showToast(msg) {
    const el = $("toast");
    el.textContent = msg;
    el.classList.remove("hidden");
    clearTimeout(showToast._timer);
    showToast._timer = setTimeout(() => el.classList.add("hidden"), 3200);
  }

  const GITHUB_REPO_URL = "https://github.com/MonkieDein/particle_simulation_v2";

  function isLocalHost() {
    const h = window.location.hostname;
    return !h || h === "localhost" || h === "127.0.0.1" || h === "[::1]";
  }

  // --- Backend Detection ---
  async function detectJuliaBackend() {
    // On hosted static deployments (e.g. GitHub Pages), boot straight into Browser JS with no probe delay
    if (!isLocalHost()) {
      appState.juliaBackendUrl = null;
      appState.juliaInfo = null;
      updateEngineBadge();
      return false;
    }

    const candidates = [];
    if (window.location.protocol.startsWith("http")) {
      candidates.push(window.location.origin);
    }
    for (const url of ["http://127.0.0.1:8088", "http://127.0.0.1:8089", "http://127.0.0.1:8090"]) {
      if (!candidates.includes(url)) candidates.push(url);
    }

    for (const base of candidates) {
      try {
        const ctrl = new AbortController();
        const tid = setTimeout(() => ctrl.abort(), 1400);
        const res = await fetch(`${base}/api/status`, { signal: ctrl.signal });
        clearTimeout(tid);
        if (res.ok) {
          const data = await res.json();
          if (data && data.engine === "julia") {
            appState.juliaBackendUrl = base;
            appState.juliaInfo = data;
            updateEngineBadge();
            return true;
          }
        }
      } catch (_) {
        // Ignore unreachable candidate
      }
    }
    appState.juliaBackendUrl = null;
    appState.juliaInfo = null;
    updateEngineBadge();
    return false;
  }

  function updateEngineBadge() {
    const badge = $("engineBadge");
    const txt = $("engineStatusText");
    const mode = $("engineSelect").value;
    badge.classList.remove("julia", "js");
    if (mode !== "browser" && appState.juliaInfo) {
      badge.classList.add("julia");
      txt.textContent = `Julia v${appState.juliaInfo.julia_version} • ${appState.juliaInfo.threads} Thread(s)`;
    } else {
      badge.classList.add("js");
      if (appState.juliaInfo) {
        txt.textContent = "Browser JS Engine (Comparison Mode)";
      } else if (!isLocalHost()) {
        txt.textContent = "Browser JS Engine (Web Demo)";
      } else {
        txt.textContent = "Browser JS Engine (Standalone)";
      }
    }
  }

  // --- Read Current Form Configuration ---
  function readConfigPayload() {
    // Ensure strictly ascending outer radii
    let prev = 0.0;
    const cleanLayers = appState.layers.map((l, idx) => {
      const rIn = prev;
      const rOut = Math.max(rIn + 0.1, numOr(l.r_outer, rIn + 5.0));
      prev = rOut;
      return {
        r_inner: +rIn.toFixed(4),
        r_outer: +rOut.toFixed(4),
        tg: numOr(l.tg, 25.4),
        wp_init: Math.min(0.9999, Math.max(0.0, numOr(l.wp_init, 0.8))),
        wp_end: Math.min(1.0, Math.max(0.0, numOr(l.wp_end, 1.0))),
        name: l.name || (idx === 0 ? "Core" : `Shell ${idx}`)
      };
    });

    return {
      layers: cleanLayers,
      reaction_temp_c: numOr($("inpRxnTemp").value, 70.0),
      t_monomer_c: numOr($("inpTMonomer").value, -106.0),
      use_fox_tg: $("inpUseFoxTg").checked,
      start_wp_time: Math.max(0, numOr($("inpStartWpTime").value, 0.0)),
      end_wp_time: Math.max(1e-5, numOr($("inpEndWpTime").value, 1800.0)),
      mw: Math.max(10, numOr($("inpMw").value, 142.2)),
      kp_A: Math.max(1, numOr($("inpKpA").value, 2.673e6)),
      kp_Ea: Math.max(0, numOr($("inpKpEa").value, 22360.0)),
      n_radicals: Math.min(50000, Math.max(1, Math.round(numOr($("inpNRadicals").value, 500)))),
      radical_radius_nm: Math.max(0, numOr($("inpRadRadius").value, 0.75)),
      zmer_init: Math.max(1, Math.round(numOr($("inpZmerInit").value, 4))),
      n_prop_steps: Math.max(1, Math.round(numOr($("inpNProp").value, 25))),
      prop_mode: $("inpPropMode").value,
      tau_mode: $("inpTauMode").value,
      n_time_steps: Math.max(10, Math.round(numOr($("inpNSteps").value, 1000))),
      max_step_nm: Math.max(0.1, numOr($("inpMaxStepNm").value, 30.0)),
      step_confidence: 0.90,
      allow_step_override: false,
      init_mode: $("inpInitMode").value,
      custom_init_radius_nm: Math.max(0, numOr($("inpCustomInitR").value, 0.0)),
      wall_collide: $("inpWallCollide").value,
      each_step: $("inpEachStep").value,
      seed: Math.max(0, Math.round(numOr($("inpSeed").value, 0))),
      max_recorded_trajectories: 65,
      max_recorded_frames: 150,
      use_multithreading: true
    };
  }

  function summarizeConfig(cfg) {
    const L = (cfg.layers || []).length;
    const Rp = L > 0 ? Number(cfg.layers[L - 1].r_outer).toFixed(2) : "0";
    const tgs = (cfg.layers || []).map((l) => Number(l.tg));
    const minTg = L > 0 ? Math.min(...tgs).toFixed(1) : "—";
    const maxTg = L > 0 ? Math.max(...tgs).toFixed(1) : "—";
    const tgSpan = minTg === maxTg ? `${minTg}°C` : `${minTg}–${maxTg}°C`;
    const rxnT = Number(cfg.reaction_temp_c ?? 70).toFixed(0);
    const N = cfg.n_radicals ?? 1000;
    const z0 = cfg.zmer_init ?? 4;
    const np = cfg.n_prop_steps ?? 25;
    return `${L}L (R=${Rp}nm) • Tg:${tgSpan} • T=${rxnT}°C • N=${N} • z₀=${z0}(+${np})`;
  }

  function updateCurrentConfigCard() {
    const cfg = readConfigPayload();
    $("currentConfigName").textContent = appState.activePresetName || "Custom Configuration";
    $("currentConfigSpecs").textContent = summarizeConfig(cfg);
    const pill = $("currentConfigStatePill");
    if (appState.isConfigModified) {
      pill.className = "modified-pill";
      pill.textContent = "Modified";
    } else {
      pill.className = "active-pill";
      pill.textContent = "Saved / Active";
    }
  }

  function markConfigModified() {
    appState.isConfigModified = true;
    updateCurrentConfigCard();
  }

  function loadCustomPresetsFromLocal() {
    try {
      const raw = window.localStorage.getItem(LOCAL_STORAGE_KEY);
      if (!raw) return [];
      const arr = JSON.parse(raw);
      return Array.isArray(arr) ? arr.filter((x) => x && x.id && x.name && x.config) : [];
    } catch (_) {
      return [];
    }
  }

  async function syncCustomPresetsWithBackend() {
    const localList = loadCustomPresetsFromLocal();
    let merged = localList;
    if (appState.juliaBackendUrl) {
      try {
        const res = await fetch(`${appState.juliaBackendUrl}/api/presets`);
        if (res.ok) {
          const data = await res.json();
          if (data.ok && Array.isArray(data.presets)) {
            const byId = new Map();
            for (const p of data.presets) {
              if (p && p.id && p.name && p.config) byId.set(p.id, p);
            }
            for (const p of localList) {
              if (!byId.has(p.id)) byId.set(p.id, p);
            }
            merged = Array.from(byId.values());
          }
        }
      } catch (_) {}
    }
    appState.customPresets = merged;
    await persistCustomPresets();
    renderPresetSection();
  }

  async function persistCustomPresets() {
    try {
      window.localStorage.setItem(LOCAL_STORAGE_KEY, JSON.stringify(appState.customPresets));
    } catch (_) {}
    if (appState.juliaBackendUrl) {
      try {
        await fetch(`${appState.juliaBackendUrl}/api/presets`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ presets: appState.customPresets })
        });
      } catch (_) {}
    }
  }

  function applyConfigObject(cfg, presetId, presetName, shouldRun = true) {
    if (!cfg || !Array.isArray(cfg.layers) || cfg.layers.length === 0) return;
    appState.layers = JSON.parse(JSON.stringify(cfg.layers));
    if (cfg.reaction_temp_c !== undefined) $("inpRxnTemp").value = cfg.reaction_temp_c;
    if (cfg.t_monomer_c !== undefined) $("inpTMonomer").value = cfg.t_monomer_c;
    if (cfg.use_fox_tg !== undefined) $("inpUseFoxTg").checked = Boolean(cfg.use_fox_tg);
    if (cfg.start_wp_time !== undefined) $("inpStartWpTime").value = cfg.start_wp_time;
    if (cfg.end_wp_time !== undefined) $("inpEndWpTime").value = cfg.end_wp_time;
    if (cfg.mw !== undefined) $("inpMw").value = cfg.mw;
    if (cfg.kp_A !== undefined) $("inpKpA").value = cfg.kp_A;
    if (cfg.kp_Ea !== undefined) $("inpKpEa").value = cfg.kp_Ea;
    if (cfg.n_radicals !== undefined) $("inpNRadicals").value = cfg.n_radicals;
    if (cfg.radical_radius_nm !== undefined) $("inpRadRadius").value = cfg.radical_radius_nm;
    if (cfg.zmer_init !== undefined) $("inpZmerInit").value = cfg.zmer_init;
    if (cfg.n_prop_steps !== undefined) $("inpNProp").value = cfg.n_prop_steps;
    if (cfg.prop_mode) $("inpPropMode").value = cfg.prop_mode;
    if (cfg.tau_mode) $("inpTauMode").value = cfg.tau_mode;
    if (cfg.n_time_steps !== undefined) $("inpNSteps").value = cfg.n_time_steps;
    if (cfg.max_step_nm !== undefined) $("inpMaxStepNm").value = cfg.max_step_nm;
    if (cfg.init_mode) $("inpInitMode").value = cfg.init_mode;
    if (cfg.custom_init_radius_nm !== undefined) $("inpCustomInitR").value = cfg.custom_init_radius_nm;
    if (cfg.wall_collide) $("inpWallCollide").value = cfg.wall_collide;
    if (cfg.each_step) $("inpEachStep").value = cfg.each_step;
    if (cfg.seed !== undefined) $("inpSeed").value = cfg.seed;

    appState.activePresetId = presetId;
    appState.activePresetName = presetName;
    appState.isConfigModified = false;

    syncConditionalFields();
    renderLayerTable();
    renderPresetSection();
    refreshLivePreviews();
    if (shouldRun) runSimulation();
  }

  function applyPreset(presetId) {
    if (presetId.startsWith("custom:")) {
      const cid = presetId.slice("custom:".length);
      const found = appState.customPresets.find((p) => p.id === cid);
      if (found) applyConfigObject(found.config, presetId, found.name, true);
      return;
    }
    const rawKey = presetId.startsWith("builtin:") ? presetId.slice("builtin:".length) : presetId;
    const p = PRESETS[rawKey];
    if (!p) return;
    applyConfigObject(p, `builtin:${rawKey}`, BUILT_IN_TITLES[rawKey] || rawKey, true);
  }

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function renderPresetSection() {
    updateCurrentConfigCard();

    const listEl = $("presetListContainer");
    listEl.innerHTML = "";

    const builtinKeys = Object.keys(PRESETS);
    const nCustom = appState.customPresets.length;
    $("presetCountLabel").textContent = nCustom > 0
      ? `${nCustom} Saved • ${builtinKeys.length} Built-in`
      : `${builtinKeys.length} Built-in`;

    // 1. Render User-Saved Configs first
    appState.customPresets.forEach((item) => {
      const pid = `custom:${item.id}`;
      const isAct = appState.activePresetId === pid;
      const row = document.createElement("div");
      row.className = `preset-item${isAct ? " active" : ""}`;
      row.innerHTML = `
        <div class="preset-item-info">
          <div class="preset-item-title-row">
            <span class="preset-tag custom">Saved</span>
            <span class="preset-item-name" title="${escapeHtml(item.name)}">${escapeHtml(item.name)}</span>
          </div>
          <div class="preset-item-meta">${escapeHtml(summarizeConfig(item.config))}</div>
        </div>
        <div class="preset-item-actions">
          <button class="icon-btn upd-preset-btn" data-id="${escapeHtml(item.id)}" title="Overwrite '${escapeHtml(item.name)}' with current UI config">↻</button>
          <button class="icon-btn del del-preset-btn" data-id="${escapeHtml(item.id)}" title="Delete saved config">×</button>
        </div>
      `;
      row.addEventListener("click", (e) => {
        if (e.target.closest("button")) return;
        applyPreset(pid);
        showToast(`Loaded saved config: ${item.name}`);
      });
      listEl.appendChild(row);
    });

    // 2. Render Built-in Presets
    builtinKeys.forEach((key) => {
      const pid = `builtin:${key}`;
      const title = BUILT_IN_TITLES[key] || key;
      const isAct = appState.activePresetId === pid;
      const row = document.createElement("div");
      row.className = `preset-item${isAct ? " active" : ""}`;
      row.innerHTML = `
        <div class="preset-item-info">
          <div class="preset-item-title-row">
            <span class="preset-tag builtin">Preset</span>
            <span class="preset-item-name" title="${escapeHtml(title)}">${escapeHtml(title)}</span>
          </div>
          <div class="preset-item-meta">${escapeHtml(summarizeConfig(PRESETS[key]))}</div>
        </div>
      `;
      row.addEventListener("click", () => {
        applyPreset(pid);
        showToast(`Loaded preset: ${title}`);
      });
      listEl.appendChild(row);
    });

    // Wire update & delete buttons for user-saved configs
    listEl.querySelectorAll(".upd-preset-btn").forEach((btn) => {
      btn.addEventListener("click", async (e) => {
        e.stopPropagation();
        const cid = btn.dataset.id;
        const target = appState.customPresets.find((p) => p.id === cid);
        if (!target) return;
        target.config = readConfigPayload();
        appState.activePresetId = `custom:${target.id}`;
        appState.activePresetName = target.name;
        appState.isConfigModified = false;
        await persistCustomPresets();
        renderPresetSection();
        showToast(`Updated saved config: "${target.name}"`);
      });
    });

    listEl.querySelectorAll(".del-preset-btn").forEach((btn) => {
      btn.addEventListener("click", async (e) => {
        e.stopPropagation();
        const cid = btn.dataset.id;
        const idx = appState.customPresets.findIndex((p) => p.id === cid);
        if (idx < 0) return;
        const removed = appState.customPresets.splice(idx, 1)[0];
        if (appState.activePresetId === `custom:${cid}`) {
          appState.isConfigModified = true;
        }
        await persistCustomPresets();
        renderPresetSection();
        showToast(`Deleted config: "${removed.name}"`);
      });
    });

    // Keep top header dropdown synchronized as well
    const sel = $("presetSelect");
    if (sel) {
      sel.innerHTML = `<option value="">Quick Switch Config...</option>`;
      if (appState.customPresets.length > 0) {
        const grpCustom = document.createElement("optgroup");
        grpCustom.label = "My Saved Configs";
        appState.customPresets.forEach((p) => {
          const opt = document.createElement("option");
          opt.value = `custom:${p.id}`;
          opt.textContent = p.name;
          grpCustom.appendChild(opt);
        });
        sel.appendChild(grpCustom);
      }
      const grpBuilt = document.createElement("optgroup");
      grpBuilt.label = "Built-in Presets";
      builtinKeys.forEach((k) => {
        const opt = document.createElement("option");
        opt.value = `builtin:${k}`;
        opt.textContent = BUILT_IN_TITLES[k] || k;
        grpBuilt.appendChild(opt);
      });
      sel.appendChild(grpBuilt);
    }
  }

  async function saveCurrentAsCustomPreset() {
    const inp = $("inpNewPresetName");
    const name = inp.value.trim();
    if (!name) {
      inp.focus();
      showToast("Please type a configuration name first");
      return;
    }
    const cfg = readConfigPayload();
    const existing = appState.customPresets.find((p) => p.name.toLowerCase() === name.toLowerCase());
    let savedId;
    if (existing) {
      existing.name = name;
      existing.config = cfg;
      savedId = existing.id;
    } else {
      savedId = "cfg_" + Date.now().toString(36) + "_" + Math.random().toString(36).slice(2, 6);
      appState.customPresets.unshift({
        id: savedId,
        name,
        config: cfg
      });
    }
    inp.value = "";
    appState.activePresetId = `custom:${savedId}`;
    appState.activePresetName = name;
    appState.isConfigModified = false;
    await persistCustomPresets();
    renderPresetSection();
    showToast(existing ? `Updated config "${name}"` : `Saved new config "${name}"`);
  }

  // --- Layer Table Rendering & Manipulation ---
  function enforceMonotonicRadii(changedIdx) {
    for (let i = 0; i < appState.layers.length; i++) {
      const minAllowed = i === 0 ? 0.5 : +(appState.layers[i - 1].r_outer + 0.2).toFixed(2);
      if (appState.layers[i].r_outer < minAllowed) {
        appState.layers[i].r_outer = minAllowed;
      }
    }
  }

  function renderLayerTable() {
    enforceMonotonicRadii();
    const tbody = $("layerTableBody");
    tbody.innerHTML = "";

    const rxnTemp = numOr($("inpRxnTemp").value, 70.0);
    const zmerInit = Math.max(1, Math.round(numOr($("inpZmerInit").value, 4)));
    const useFox = $("inpUseFoxTg").checked;
    const tMon = numOr($("inpTMonomer").value, -106.0);
    const L = appState.layers.length;

    appState.layers.forEach((layer, idx) => {
      const rIn = idx === 0 ? 0.0 : appState.layers[idx - 1].r_outer;
      const effTg = useFox
        ? window.BrowserSimEngine.foxTgCelsius(layer.wp_init, layer.tg, tMon)
        : layer.tg;
      const dRad = window.BrowserSimEngine.radicalDiffusionNm2s(layer.wp_init, rxnTemp - effTg, zmerInit);
      const isGlassy = effTg > rxnTemp;
      const col = colorForLayer(layer, idx, L, rxnTemp, zmerInit, useFox, tMon, appState.colorMode);

      const tr = document.createElement("tr");
      tr.innerHTML = `
        <td>
          <span class="layer-badge">
            <span class="swatch" style="background:${col}"></span>
            L${idx + 1}
          </span>
          <span class="r-in-label">${idx === 0 ? "Core" : `Shell ${idx}`}</span>
        </td>
        <td>
          <span class="r-in-label">${rIn.toFixed(2)} →</span>
          <input type="number" step="0.5" min="${(rIn + 0.1).toFixed(2)}" value="${layer.r_outer}" data-idx="${idx}" data-field="r_outer" />
        </td>
        <td>
          <input type="number" step="0.5" value="${layer.tg}" data-idx="${idx}" data-field="tg" />
        </td>
        <td>
          <input type="number" step="0.005" min="0" max="0.999" value="${layer.wp_init}" data-idx="${idx}" data-field="wp_init" />
        </td>
        <td>
          <input type="number" step="0.01" min="0" max="1" value="${layer.wp_end ?? 1.0}" data-idx="${idx}" data-field="wp_end" />
        </td>
        <td>
          <div class="d-preview">${formatSci(dRad)}</div>
          <span class="state-pill ${isGlassy ? "glassy" : "rubbery"}">${isGlassy ? "Glassy" : "Rubbery"}</span>
        </td>
        <td>
          <div class="row-actions">
            <button class="icon-btn split-btn" data-idx="${idx}" title="Split this layer into two shells">÷</button>
            <button class="icon-btn del del-btn" data-idx="${idx}" title="Remove layer" ${L <= 1 ? "disabled" : ""}>×</button>
          </div>
        </td>
      `;
      tbody.appendChild(tr);
    });

    tbody.querySelectorAll("input").forEach((inp) => {
      inp.addEventListener("change", (e) => {
        const idx = Number(e.target.dataset.idx);
        const field = e.target.dataset.field;
        let val = Number(e.target.value);
        if (!Number.isFinite(val)) return;
        if (field === "wp_init") val = Math.min(0.9999, Math.max(0.0, val));
        if (field === "wp_end") val = Math.min(1.0, Math.max(0.0, val));
        appState.layers[idx][field] = val;
        markConfigModified();
        renderLayerTable();
        refreshLivePreviews();
      });
    });

    tbody.querySelectorAll(".split-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const idx = Number(btn.dataset.idx);
        const rIn = idx === 0 ? 0.0 : appState.layers[idx - 1].r_outer;
        const rOut = appState.layers[idx].r_outer;
        if (rOut - rIn < 0.5) return;
        const rMid = +((rIn + rOut) * 0.5).toFixed(2);
        const clone = JSON.parse(JSON.stringify(appState.layers[idx]));
        appState.layers[idx].r_outer = rMid;
        appState.layers.splice(idx + 1, 0, clone);
        markConfigModified();
        renderLayerTable();
        refreshLivePreviews();
      });
    });

    tbody.querySelectorAll(".del-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        if (appState.layers.length <= 1) return;
        const idx = Number(btn.dataset.idx);
        appState.layers.splice(idx, 1);
        markConfigModified();
        renderLayerTable();
        refreshLivePreviews();
      });
    });

    const Rp = appState.layers[appState.layers.length - 1].r_outer;
    $("layerSummaryLabel").textContent = `${L} layer${L > 1 ? "s" : ""} • R = ${Rp.toFixed(2)} nm`;
    $("kpiArch").textContent = `${Rp.toFixed(2)} nm`;
    $("kpiArchSub").textContent = `${L} Concentric Layer${L > 1 ? "s" : ""}`;
  }

  function refreshLivePreviews() {
    drawProfileCanvas();
    drawParticleCanvas();
    updateStepResolutionHint();
  }

  function formatDurationHuman(sec) {
    if (!Number.isFinite(sec) || sec <= 0) return "< 0.1 s";
    if (sec < 0.1) return "< 0.1 s";
    if (sec < 10) return `~${sec.toFixed(1)} s`;
    if (sec < 90) return `~${Math.round(sec)} s`;
    if (sec < 3600) return `~${(sec / 60).toFixed(1)} min`;
    return `~${(sec / 3600).toFixed(1)} hr`;
  }

  function estimateRuntimeSeconds(nRadicals, nSteps, nLayers, useJulia, juliaThreads) {
    // Calibrated to measured benchmarks on 6- and 10-layer particles (N=10,000, N_steps=1,000..100,000)
    const layerFactor = 0.40 + 0.06 * Math.max(1, nLayers);
    const totalRadSteps = Math.max(1, nRadicals) * Math.max(1, nSteps);
    if (useJulia) {
      const threads = Math.max(1, juliaThreads || 4);
      // ~1.7e-8 s per radical-step on 16 threads for 10 layers (layerFactor = 1.0)
      const secPerRadStep16T = nSteps >= 20000 ? 1.75e-8 : 3.2e-8;
      return 0.025 + totalRadSteps * secPerRadStep16T * layerFactor * (16 / threads);
    }
    // Single-threaded Browser JS (~9.3e-7 s per radical-step for 10 layers)
    return 0.015 + totalRadSteps * 9.3e-7 * layerFactor;
  }

  function updateStepResolutionHint() {
    const el = $("stepResolutionHint");
    if (!el || !window.BrowserSimEngine || !window.BrowserSimEngine.estimateStepPlan) return;
    const payload = readConfigPayload();
    const plan = window.BrowserSimEngine.estimateStepPlan(payload);
    const useJulia = $("engineSelect").value !== "browser" && Boolean(appState.juliaBackendUrl);
    const threads = appState.juliaInfo ? appState.juliaInfo.threads : 1;
    const etaStr = formatDurationHuman(estimateRuntimeSeconds(payload.n_radicals, plan.requestedSteps, payload.layers.length, useJulia, threads));

    const stepsTxt = plan.requestedSteps.toLocaleString();
    const rmsTxt = plan.rmsStepRequestedNm >= 100
      ? plan.rmsStepRequestedNm.toFixed(0)
      : plan.rmsStepRequestedNm.toFixed(1);

    if (plan.exceedsCap) {
      el.className = "step-hint warn";
      el.innerHTML = `<strong>${stepsTxt} steps</strong> (init RMS step ℓ₀ ≈ <strong>${rmsTxt} nm</strong>) exceeds the default <strong>${plan.stepCap.toLocaleString()}</strong> cap — est. <strong>${etaStr}</strong>. Pressing Run will prompt you to override or run capped.`;
    } else if (plan.rmsStepRequestedNm > 25) {
      el.className = "step-hint warn";
      el.innerHTML = `<strong>${stepsTxt} steps</strong> • init RMS step ℓ₀ ≈ <strong>${rmsTxt} nm</strong> (est. ${etaStr}). Coarse step: <code>final_r</code> &amp; dwell converge fast, but <code>minDepth</code> may be overestimated — raise steps or use <b>Adaptive Max Step</b> for tighter core accuracy.`;
    } else {
      el.className = "step-hint";
      el.innerHTML = `<strong>${stepsTxt} steps</strong> • init RMS step ℓ₀ ≈ <strong>${rmsTxt} nm</strong> (90% ≤ ${plan.maxStepRequestedNm.toFixed(1)} nm) • est. <strong>${etaStr}</strong>`;
    }
  }

  function promptStepCapOverride(plan, payload) {
    return new Promise((resolve) => {
      const modal = $("stepCapModal");
      const useJulia = $("engineSelect").value !== "browser" && Boolean(appState.juliaBackendUrl);
      const threads = appState.juliaInfo ? appState.juliaInfo.threads : 1;
      const nL = payload.layers.length;

      const etaFullSec = estimateRuntimeSeconds(payload.n_radicals, plan.requestedSteps, nL, useJulia, threads);
      const etaCapSec = estimateRuntimeSeconds(payload.n_radicals, plan.cappedSteps, nL, useJulia, threads);
      const engineName = useJulia
        ? `Julia v${appState.juliaInfo.julia_version} (${threads} threads)`
        : "Browser JS (1 thread)";

      const modeReason = payload.tau_mode === "adaptive_step"
        ? `Adaptive Max Step Size (${payload.max_step_nm} nm)`
        : `Fixed Step Count`;

      $("stepCapModalDesc").innerHTML =
        `Your <b>${modeReason}</b> configuration requires <b>${plan.requestedSteps.toLocaleString()} steps</b> across ` +
        `<b>${payload.n_radicals.toLocaleString()} radicals</b>, which exceeds the default <b>${plan.stepCap.toLocaleString()}-step</b> safety cap. ` +
        `Choose whether to run at full resolution or clamp to the default cap on <b>${engineName}</b>:`;

      $("capFullSteps").textContent = `${plan.requestedSteps.toLocaleString()} steps`;
      $("capFullRes").textContent = `Init RMS step ℓ₀ ≈ ${plan.rmsStepRequestedNm.toFixed(2)} nm (90% ≤ ${plan.maxStepRequestedNm.toFixed(1)} nm)`;
      $("capFullEta").textContent = `Est. time: ${formatDurationHuman(etaFullSec)}`;

      $("capCappedSteps").textContent = `${plan.cappedSteps.toLocaleString()} steps`;
      $("capCappedRes").textContent = `Init RMS step ℓ₀ ≈ ${plan.rmsStepCappedNm.toFixed(2)} nm (90% ≤ ${plan.maxStepCappedNm.toFixed(1)} nm)`;
      $("capCappedEta").textContent = `Est. time: ${formatDurationHuman(etaCapSec)}`;

      $("btnCapOverride").textContent = `Override & Run Full (${plan.requestedSteps.toLocaleString()})`;
      $("btnCapRunCapped").textContent = `Run Capped (${plan.cappedSteps.toLocaleString()})`;

      const noteEl = $("stepCapModalNote");
      if (!useJulia) {
        noteEl.className = "modal-note js-warn";
        noteEl.innerHTML =
          `<b>Browser JS warning:</b> Browser JavaScript runs synchronously on 1 UI thread, so runs over ~10 seconds will temporarily pause page interactions. ` +
          `For large high-resolution runs, use the local multi-threaded Julia engine (~20× faster) from ` +
          `<a class="perf-github-link" href="${GITHUB_REPO_URL}" target="_blank" rel="noopener noreferrer">GitHub ↗</a>.`;
      } else {
        noteEl.className = "modal-note";
        noteEl.innerHTML =
          `<b>Accuracy note:</b> Smaller step lengths (ℓ₀) reduce straight-chord <code>minDepth</code> overestimation near the particle core. ` +
          `Memory stays constant because outputs downsample to 150 frames; the Julia backend runs in the background without freezing your browser.`;
      }

      function cleanup(choice) {
        modal.classList.add("hidden");
        $("btnCapOverride").removeEventListener("click", onOverride);
        $("btnCapRunCapped").removeEventListener("click", onCapped);
        $("btnCapCancel").removeEventListener("click", onCancel);
        $("btnCapClose").removeEventListener("click", onCancel);
        modal.removeEventListener("click", onBackdrop);
        window.removeEventListener("keydown", onKey);
        resolve(choice);
      }
      const onOverride = () => cleanup("override");
      const onCapped = () => cleanup("capped");
      const onCancel = () => cleanup("cancel");
      const onBackdrop = (e) => { if (e.target === modal) cleanup("cancel"); };
      const onKey = (e) => { if (e.key === "Escape") cleanup("cancel"); };

      $("btnCapOverride").addEventListener("click", onOverride);
      $("btnCapRunCapped").addEventListener("click", onCapped);
      $("btnCapCancel").addEventListener("click", onCancel);
      $("btnCapClose").addEventListener("click", onCancel);
      modal.addEventListener("click", onBackdrop);
      window.addEventListener("keydown", onKey);
      modal.classList.remove("hidden");
    });
  }

  // --- High-DPI Canvas Helper ---
  function prepareCanvas(canvas) {
    const rect = canvas.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    const w = Math.max(10, Math.floor(rect.width));
    const h = Math.max(10, Math.floor(rect.height));
    if (canvas.width !== Math.floor(w * dpr) || canvas.height !== Math.floor(h * dpr)) {
      canvas.width = Math.floor(w * dpr);
      canvas.height = Math.floor(h * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  // ============================================================================
  // Panel 1: 3D Orbit & 2D Slice Multi-Layer Particle & Radical Renderer
  // ============================================================================
  function drawParticleCanvas() {
    const canvas = $("particleCanvas");
    const { ctx, w, h } = prepareCanvas(canvas);
    ctx.clearRect(0, 0, w, h);

    const rxnTemp = numOr($("inpRxnTemp").value, 70.0);
    const zmerInit = Math.max(1, Math.round(numOr($("inpZmerInit").value, 4)));
    const useFox = $("inpUseFoxTg").checked;
    const tMon = numOr($("inpTMonomer").value, -106.0);
    const layers = appState.layers;
    const L = layers.length;
    const Rp = layers[L - 1].r_outer || 1.0;

    const cx = w * 0.5;
    const cy = h * 0.5;
    const baseScale = (Math.min(w, h) * 0.41 * appState.camera.zoom) / Rp;

    const res = appState.lastResult;
    const fIdx = res ? Math.min(res.frame_times.length - 1, Math.max(0, appState.playback.frameIdx)) : 0;

    if (appState.viewMode === "2d") {
      // Draw concentric filled shells from outer to inner
      for (let i = L - 1; i >= 0; i--) {
        const rPx = layers[i].r_outer * baseScale;
        const col = colorForLayer(layers[i], i, L, rxnTemp, zmerInit, useFox, tMon, appState.colorMode);
        ctx.beginPath();
        ctx.arc(cx, cy, rPx, 0, Math.PI * 2);
        ctx.fillStyle = col;
        ctx.globalAlpha = 0.20;
        ctx.fill();
        ctx.globalAlpha = 0.75;
        ctx.lineWidth = 1.3;
        ctx.strokeStyle = col;
        ctx.stroke();
      }
      ctx.globalAlpha = 1.0;

      // Axis crosshair & radial scale ticks
      ctx.strokeStyle = "rgba(148, 163, 184, 0.22)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(cx - Rp * baseScale - 10, cy);
      ctx.lineTo(cx + Rp * baseScale + 10, cy);
      ctx.moveTo(cx, cy - Rp * baseScale - 10);
      ctx.lineTo(cx, cy + Rp * baseScale + 10);
      ctx.stroke();

      ctx.fillStyle = "rgba(226, 232, 240, 0.7)";
      ctx.font = "10.5px monospace";
      for (let i = 0; i < L; i++) {
        const rPx = layers[i].r_outer * baseScale;
        if (i === L - 1 || rPx - (i > 0 ? layers[i - 1].r_outer * baseScale : 0) > 22) {
          ctx.fillText(`${layers[i].r_outer.toFixed(0)}nm`, cx + rPx - 26, cy - 4);
        }
      }

      // Draw projected 2D trajectories (radial magnitude preserved via equatorial projection)
      if (res && res.trajectories && res.trajectories.length > 0) {
        const showTrails = $("chkTrails").checked;
        const trailLen = 14;
        for (let j = 0; j < res.trajectories.length; j++) {
          const tr = res.trajectories[j];
          if (!tr[fIdx]) continue;
          if (showTrails && fIdx > 0) {
            ctx.beginPath();
            const startF = Math.max(0, fIdx - trailLen);
            for (let f = startF; f <= fIdx; f++) {
              const [x, y, z] = tr[f];
              const r3 = Math.sqrt(x * x + y * y + z * z);
              const theta = Math.atan2(y, x);
              const px = cx + r3 * Math.cos(theta) * baseScale;
              const py = cy + r3 * Math.sin(theta) * baseScale;
              if (f === startF) ctx.moveTo(px, py);
              else ctx.lineTo(px, py);
            }
            ctx.strokeStyle = "rgba(248, 250, 252, 0.28)";
            ctx.lineWidth = 1.1;
            ctx.stroke();
          }
          const [x, y, z] = tr[fIdx];
          const r3 = Math.sqrt(x * x + y * y + z * z);
          const theta = Math.atan2(y, x);
          const px = cx + r3 * Math.cos(theta) * baseScale;
          const py = cy + r3 * Math.sin(theta) * baseScale;
          ctx.beginPath();
          ctx.arc(px, py, 3.3, 0, Math.PI * 2);
          ctx.fillStyle = "#f8fafc";
          ctx.fill();
          ctx.strokeStyle = "#0ea5e9";
          ctx.lineWidth = 1.2;
          ctx.stroke();
        }
      }
    } else {
      // --- 3D Perspective Orbit Projection ---
      const cosY = Math.cos(appState.camera.yaw), sinY = Math.sin(appState.camera.yaw);
      const cosP = Math.cos(appState.camera.pitch), sinP = Math.sin(appState.camera.pitch);
      const camDist = Rp * 3.6;

      function project3D(x, y, z) {
        const x1 = x * cosY - z * sinY;
        const z1 = x * sinY + z * cosY;
        const y2 = y * cosP - z1 * sinP;
        const z2 = y * sinP + z1 * cosP;
        const persp = camDist / Math.max(1.0, camDist - z2);
        return {
          sx: cx + x1 * baseScale * persp,
          sy: cy - y2 * baseScale * persp,
          depth: z2,
          persp
        };
      }

      // Subtle outer sphere shading glow
      const outerRpx = Rp * baseScale;
      const grad = ctx.createRadialGradient(cx - outerRpx * 0.28, cy - outerRpx * 0.28, outerRpx * 0.05, cx, cy, outerRpx * 1.05);
      grad.addColorStop(0, "rgba(56, 189, 248, 0.13)");
      grad.addColorStop(0.7, "rgba(30, 58, 138, 0.09)");
      grad.addColorStop(1, "rgba(15, 23, 42, 0.02)");
      ctx.beginPath();
      ctx.arc(cx, cy, outerRpx, 0, Math.PI * 2);
      ctx.fillStyle = grad;
      ctx.fill();

      // Draw 3D wireframe latitude/meridian rings for each concentric shell
      const ringSegs = 64;
      for (let i = 0; i < L; i++) {
        const R = layers[i].r_outer;
        const col = colorForLayer(layers[i], i, L, rxnTemp, zmerInit, useFox, tMon, appState.colorMode);
        ctx.strokeStyle = col;
        ctx.lineWidth = i === L - 1 ? 1.6 : 1.05;

        // Equatorial ring (y = 0)
        ctx.globalAlpha = i === L - 1 ? 0.72 : 0.45;
        ctx.beginPath();
        for (let s = 0; s <= ringSegs; s++) {
          const a = (s / ringSegs) * Math.PI * 2;
          const pt = project3D(R * Math.cos(a), 0, R * Math.sin(a));
          if (s === 0) ctx.moveTo(pt.sx, pt.sy);
          else ctx.lineTo(pt.sx, pt.sy);
        }
        ctx.stroke();

        // Meridian ring (z = 0)
        ctx.globalAlpha = i === L - 1 ? 0.50 : 0.26;
        ctx.beginPath();
        for (let s = 0; s <= ringSegs; s++) {
          const a = (s / ringSegs) * Math.PI * 2;
          const pt = project3D(R * Math.cos(a), R * Math.sin(a), 0);
          if (s === 0) ctx.moveTo(pt.sx, pt.sy);
          else ctx.lineTo(pt.sx, pt.sy);
        }
        ctx.stroke();
      }
      ctx.globalAlpha = 1.0;

      // Render 3D depth-sorted radicals & trails
      if (res && res.trajectories && res.trajectories.length > 0) {
        const showTrails = $("chkTrails").checked;
        const trailLen = 14;
        const items = [];

        for (let j = 0; j < res.trajectories.length; j++) {
          const tr = res.trajectories[j];
          if (!tr[fIdx]) continue;
          const [x, y, z, zm] = tr[fIdx];
          const pProj = project3D(x, y, z);
          const rCur = Math.sqrt(x * x + y * y + z * z);
          let lIdx = 0;
          for (let k = 1; k < L; k++) {
            if (rCur >= layers[k - 1].r_outer) lIdx = k;
          }
          items.push({ j, tr, pProj, lIdx, zm });
        }

        // Painter's algorithm back-to-front
        items.sort((a, b) => a.pProj.depth - b.pProj.depth);

        for (const item of items) {
          const col = colorForLayer(layers[item.lIdx], item.lIdx, L, rxnTemp, zmerInit, useFox, tMon, appState.colorMode);
          if (showTrails && fIdx > 0) {
            const startF = Math.max(0, fIdx - trailLen);
            ctx.beginPath();
            for (let f = startF; f <= fIdx; f++) {
              const [tx, ty, tz] = item.tr[f];
              const tp = project3D(tx, ty, tz);
              if (f === startF) ctx.moveTo(tp.sx, tp.sy);
              else ctx.lineTo(tp.sx, tp.sy);
            }
            ctx.strokeStyle = col;
            ctx.globalAlpha = 0.42;
            ctx.lineWidth = 1.3;
            ctx.stroke();
            ctx.globalAlpha = 1.0;
          }

          const radPx = Math.max(2.2, 3.6 * item.pProj.persp);
          ctx.beginPath();
          ctx.arc(item.pProj.sx, item.pProj.sy, radPx, 0, Math.PI * 2);
          ctx.fillStyle = "#ffffff";
          ctx.fill();
          ctx.lineWidth = 1.6;
          ctx.strokeStyle = col;
          ctx.stroke();
        }
      }
    }

    // Legend overlay top-left
    ctx.font = "11px sans-serif";
    const legendItems = appState.colorMode === "tg"
      ? [
          { c: "#10b981", t: "Soft Rubbery (Tg ≪ T)" },
          { c: "#38bdf8", t: "Rubbery (Tg ≤ T)" },
          { c: "#f59e0b", t: "Mild Glassy (Tg > T)" },
          { c: "#f43f5e", t: "Glassy Barrier (Tg ≫ T)" }
        ]
      : [
          { c: "hsl(185,82%,56%)", t: "Fast Diffusion (≥10⁷ nm²/s)" },
          { c: "hsl(265,82%,56%)", t: "Moderate Diffusion" },
          { c: "hsl(350,82%,56%)", t: "Glassy Cliff (≤10² nm²/s)" }
        ];
    legendItems.forEach((it, idx) => {
      const ly = 16 + idx * 17;
      ctx.fillStyle = it.c;
      ctx.fillRect(12, ly - 8, 9, 9);
      ctx.fillStyle = "rgba(226, 232, 240, 0.85)";
      ctx.fillText(it.t, 26, ly);
    });
  }

  // ============================================================================
  // Panel 2: Live Radial Profile Chart (log10 D_rad, Tg, Wp vs r)
  // ============================================================================
  function drawProfileCanvas() {
    const canvas = $("profileCanvas");
    const { ctx, w, h } = prepareCanvas(canvas);
    ctx.clearRect(0, 0, w, h);

    const pad = { l: 52, r: 18, t: 18, b: 36 };
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;
    if (pw <= 10 || ph <= 10) return;

    const layers = appState.layers;
    const L = layers.length;
    const Rp = layers[L - 1].r_outer || 1.0;
    const rxnTemp = numOr($("inpRxnTemp").value, 70.0);
    const z0 = Math.max(1, Math.round(numOr($("inpZmerInit").value, 4)));
    const nProp = Math.max(1, Math.round(numOr($("inpNProp").value, 25)));
    const useFox = $("inpUseFoxTg").checked;
    const tMon = numOr($("inpTMonomer").value, -106.0);
    const metric = appState.profileMetric;

    const valsInit = [];
    const valsEnd = [];
    const dInits = [];

    for (let i = 0; i < L; i++) {
      const l = layers[i];
      const effTg0 = useFox ? window.BrowserSimEngine.foxTgCelsius(l.wp_init, l.tg, tMon) : l.tg;
      const d0 = window.BrowserSimEngine.radicalDiffusionNm2s(l.wp_init, rxnTemp - effTg0, z0);
      dInits.push(d0);

      const wpMidEnd = Math.min(0.995, 0.5 * (l.wp_init + (l.wp_end ?? 1.0)));
      const effTg1 = useFox ? window.BrowserSimEngine.foxTgCelsius(wpMidEnd, l.tg, tMon) : l.tg;
      const d1 = window.BrowserSimEngine.radicalDiffusionNm2s(wpMidEnd, rxnTemp - effTg1, z0 + nProp);

      if (metric === "logD") {
        valsInit.push(Math.log10(Math.max(d0, 1e-6)));
        valsEnd.push(Math.log10(Math.max(d1, 1e-6)));
      } else if (metric === "tg") {
        valsInit.push(effTg0);
        valsEnd.push(effTg1);
      } else {
        valsInit.push(l.wp_init);
        valsEnd.push(l.wp_end ?? 1.0);
      }
    }

    const dMax = Math.max(...dInits), dMin = Math.max(1e-12, Math.min(...dInits));
    $("cliffRatioLabel").textContent = `Init Max/Min D ratio: ${formatSci(dMax / dMin)}×`;

    const allV = valsInit.concat(valsEnd);
    if (metric === "tg") allV.push(rxnTemp);
    let yMin = Math.min(...allV);
    let yMax = Math.max(...allV);
    const span = Math.max(1e-3, yMax - yMin);
    yMin -= span * 0.12;
    yMax += span * 0.14;

    const xToPx = (r) => pad.l + (r / Rp) * pw;
    const yToPx = (v) => pad.t + ph - ((v - yMin) / (yMax - yMin)) * ph;

    // Shaded layer bands
    for (let i = 0; i < L; i++) {
      const r0 = i === 0 ? 0 : layers[i - 1].r_outer;
      const r1 = layers[i].r_outer;
      const x0 = xToPx(r0), x1 = xToPx(r1);
      const col = colorForLayer(layers[i], i, L, rxnTemp, z0, useFox, tMon, "tg");
      ctx.fillStyle = col;
      ctx.globalAlpha = i % 2 === 0 ? 0.08 : 0.14;
      ctx.fillRect(x0, pad.t, x1 - x0, ph);
      ctx.globalAlpha = 0.25;
      ctx.strokeStyle = "#475569";
      ctx.beginPath();
      ctx.moveTo(x1, pad.t);
      ctx.lineTo(x1, pad.t + ph);
      ctx.stroke();
    }
    ctx.globalAlpha = 1.0;

    // Grid & axes
    drawAxesAndGrid(ctx, pad, pw, ph, 0, Rp, yMin, yMax, "Radius r from Center (nm)",
      metric === "logD" ? "log₁₀ D_rad (nm²/s)" : (metric === "tg" ? "Effective Tg (°C)" : "Polymer Weight Fraction Wp"));

    // Reference reaction temperature line if viewing Tg
    if (metric === "tg") {
      const yRxn = yToPx(rxnTemp);
      ctx.save();
      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = "#10b981";
      ctx.lineWidth = 1.3;
      ctx.beginPath();
      ctx.moveTo(pad.l, yRxn);
      ctx.lineTo(pad.l + pw, yRxn);
      ctx.stroke();
      ctx.fillStyle = "#6ee7b7";
      ctx.font = "11px sans-serif";
      ctx.fillText(`T_rxn = ${rxnTemp}°C`, pad.l + 8, yRxn - 5);
      ctx.restore();
    }

    // Draw step-profile helper
    function drawStepCurve(vals, color, dashed) {
      ctx.save();
      if (dashed) ctx.setLineDash([5, 4]);
      ctx.strokeStyle = color;
      ctx.lineWidth = 2.3;
      ctx.beginPath();
      for (let i = 0; i < L; i++) {
        const r0 = i === 0 ? 0 : layers[i - 1].r_outer;
        const r1 = layers[i].r_outer;
        const x0 = xToPx(r0), x1 = xToPx(r1);
        const y = yToPx(vals[i]);
        if (i === 0) ctx.moveTo(x0, y);
        else ctx.lineTo(x0, y);
        ctx.lineTo(x1, y);
      }
      ctx.stroke();
      ctx.restore();
    }

    drawStepCurve(valsEnd, "#f59e0b", true);
    drawStepCurve(valsInit, "#38bdf8", false);
  }

  // ============================================================================
  // Panel 3: Penetration Depth Charts
  // ============================================================================
  function drawDepthCanvas() {
    const canvas = $("depthCanvas");
    const { ctx, w, h } = prepareCanvas(canvas);
    ctx.clearRect(0, 0, w, h);

    const res = appState.lastResult;
    if (!res) {
      drawPlaceholder(ctx, w, h, "Run simulation to view radical penetration depth statistics");
      return;
    }

    const pad = { l: 52, r: 18, t: 18, b: 36 };
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;
    const Rp = res.particle_radius_nm;
    const L = res.layer_r_outer.length;

    if (appState.depthChartMode === "hist") {
      const nBins = Math.min(60, Math.max(15, Math.round(Rp * 0.65)));
      const binW = Rp / nBins;
      const countsMin = new Array(nBins).fill(0);
      const countsFin = new Array(nBins).fill(0);
      const N = res.final_min_depth.length;

      for (let j = 0; j < N; j++) {
        const b1 = Math.min(nBins - 1, Math.max(0, Math.floor(res.final_min_depth[j] / binW)));
        const b2 = Math.min(nBins - 1, Math.max(0, Math.floor(res.final_radius[j] / binW)));
        countsMin[b1]++;
        countsFin[b2]++;
      }
      const probMin = countsMin.map((c) => c / N);
      const probFin = countsFin.map((c) => c / N);
      const yMax = Math.max(0.05, Math.max(...probMin, ...probFin) * 1.16);

      const xToPx = (r) => pad.l + (r / Rp) * pw;
      const yToPx = (p) => pad.t + ph - (p / yMax) * ph;

      // Layer background bands
      for (let l = 0; l < L; l++) {
        const x0 = xToPx(res.layer_r_inner[l]);
        const x1 = xToPx(res.layer_r_outer[l]);
        ctx.fillStyle = paletteColor(l, L);
        ctx.globalAlpha = 0.09;
        ctx.fillRect(x0, pad.t, x1 - x0, ph);
        ctx.globalAlpha = 0.25;
        ctx.strokeStyle = "#475569";
        ctx.beginPath(); ctx.moveTo(x1, pad.t); ctx.lineTo(x1, pad.t + ph); ctx.stroke();
      }
      ctx.globalAlpha = 1.0;

      drawAxesAndGrid(ctx, pad, pw, ph, 0, Rp, 0, yMax, "Distance from Particle Center (nm)", "Fraction of Radicals");

      // Bars for Deepest Distance (minDepth)
      for (let b = 0; b < nBins; b++) {
        const x0 = xToPx(b * binW) + 0.5;
        const bw = Math.max(1, xToPx((b + 1) * binW) - x0 - 0.5);
        const y = yToPx(probMin[b]);
        ctx.fillStyle = "rgba(56, 189, 248, 0.78)";
        ctx.fillRect(x0, y, bw, pad.t + ph - y);
      }

      // Overlay line for Final Radial Position
      ctx.strokeStyle = "#f59e0b";
      ctx.lineWidth = 1.8;
      ctx.beginPath();
      for (let b = 0; b < nBins; b++) {
        const xm = xToPx((b + 0.5) * binW);
        const ym = yToPx(probFin[b]);
        if (b === 0) ctx.moveTo(xm, ym);
        else ctx.lineTo(xm, ym);
      }
      ctx.stroke();

      drawLegend(ctx, pad.l + 10, pad.t + 12, [
        { color: "#38bdf8", label: "Deepest Radius Reached (minDepth)" },
        { color: "#f59e0b", label: "Final Radial Position at t = T" }
      ]);

    } else if (appState.depthChartMode === "time") {
      // Quantile Fan Chart: Deepest distance vs Time
      const times = res.frame_times;
      const T = Math.max(1e-12, times[times.length - 1]);
      const q = res.frame_depth_quantiles; // [5%, 25%, 50%, 75%, 95%]
      const xToPx = (t) => pad.l + (t / T) * pw;
      const yToPx = (r) => pad.t + ph - (r / Rp) * ph;

      drawAxesAndGrid(ctx, pad, pw, ph, 0, T, 0, Rp, "Time (seconds)", "Deepest Radius (nm)");

      // Horizontal layer boundary lines
      ctx.save();
      ctx.setLineDash([3, 3]);
      ctx.strokeStyle = "rgba(148, 163, 184, 0.3)";
      for (let l = 0; l < L - 1; l++) {
        const y = yToPx(res.layer_r_outer[l]);
        ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(pad.l + pw, y); ctx.stroke();
      }
      ctx.restore();

      function fillBand(qLow, qHigh, rgba) {
        ctx.beginPath();
        for (let f = 0; f < times.length; f++) {
          const x = xToPx(times[f]), y = yToPx(qHigh[f]);
          if (f === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        for (let f = times.length - 1; f >= 0; f--) {
          ctx.lineTo(xToPx(times[f]), yToPx(qLow[f]));
        }
        ctx.closePath();
        ctx.fillStyle = rgba;
        ctx.fill();
      }

      fillBand(q[0], q[4], "rgba(56, 189, 248, 0.14)");
      fillBand(q[1], q[3], "rgba(56, 189, 248, 0.30)");

      // Median line
      ctx.strokeStyle = "#38bdf8";
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      for (let f = 0; f < times.length; f++) {
        const x = xToPx(times[f]), y = yToPx(q[2][f]);
        if (f === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.stroke();

      drawLegend(ctx, pad.l + 10, pad.t + 12, [
        { color: "#38bdf8", label: "Median Deepest Radius (50%)" },
        { color: "rgba(56,189,248,0.5)", label: "IQR (25%–75%) & 5%–95% Band" }
      ]);

    } else {
      // Layer Reach Breakdown (% of radicals whose minDepth reached into or past Layer l)
      const N = res.final_min_depth.length;
      const cumReachPct = res.layer_r_outer.map((rLim) => {
        let c = 0;
        for (let j = 0; j < N; j++) if (res.final_min_depth[j] <= rLim) c++;
        return (c / N) * 100.0;
      });
      const exactStopPct = res.deepest_layer_counts.map((c) => (c / N) * 100.0);

      drawBarChart(ctx, pad, pw, ph,
        res.layer_r_outer.map((_, i) => `L${i + 1}`),
        cumReachPct,
        exactStopPct,
        100.0,
        "Particle Layer (L1 = Core → Outer)",
        "% of Radicals",
        "Cumulative % Reaching Layer ≤ L",
        "Exact % Stopping Deepest in Layer L"
      );
    }
  }

  // ============================================================================
  // Panel 4: Residence Time (Dwell Duration) & RMS Velocity Diagnostics
  // ============================================================================
  function drawDiagCanvas() {
    const canvas = $("diagCanvas");
    const { ctx, w, h } = prepareCanvas(canvas);
    ctx.clearRect(0, 0, w, h);

    const res = appState.lastResult;
    if (!res) {
      drawPlaceholder(ctx, w, h, "Run simulation to inspect layer dwell durations & velocity verification");
      return;
    }

    const pad = { l: 56, r: 18, t: 18, b: 36 };
    const pw = w - pad.l - pad.r;
    const ph = h - pad.t - pad.b;
    const L = res.layer_r_outer.length;

    if (appState.diagChartMode === "dwell_layer") {
      const vals = res.layer_dwell_sec;
      const yMax = Math.max(1e-12, Math.max(...vals) * 1.2);
      drawBarChart(ctx, pad, pw, ph,
        vals.map((_, i) => `L${i + 1}`),
        vals,
        null,
        yMax,
        "Particle Layer (L1 = Core → Outer)",
        "Mean Dwell Time (s)",
        "Mean Time Spent in Layer (sec / radical)",
        null
      );
    } else if (appState.diagChartMode === "dwell_dist") {
      const centers = res.radial_bin_centers;
      const dwell = res.radial_dwell_sec;
      const Rp = res.particle_radius_nm;
      const yMax = Math.max(1e-12, Math.max(...dwell) * 1.18);
      const xToPx = (r) => pad.l + (r / Rp) * pw;
      const yToPx = (v) => pad.t + ph - (v / yMax) * ph;

      for (let l = 0; l < L; l++) {
        const x0 = xToPx(res.layer_r_inner[l]);
        const x1 = xToPx(res.layer_r_outer[l]);
        ctx.fillStyle = paletteColor(l, L);
        ctx.globalAlpha = 0.09;
        ctx.fillRect(x0, pad.t, x1 - x0, ph);
      }
      ctx.globalAlpha = 1.0;

      drawAxesAndGrid(ctx, pad, pw, ph, 0, Rp, 0, yMax, "Radial Distance from Center (nm)", "Dwell Time (s / nm)");

      const bw = Math.max(1.2, (pw / Math.max(1, centers.length)) - 0.6);
      for (let b = 0; b < centers.length; b++) {
        const x = xToPx(centers[b] - 0.5);
        const y = yToPx(dwell[b]);
        ctx.fillStyle = "rgba(16, 185, 129, 0.80)";
        ctx.fillRect(x, y, bw, pad.t + ph - y);
      }
    } else {
      // Simulated vs Theoretical RMS Velocity (log10 scale)
      const simV = res.layer_rms_vel_sim.map((v) => v > 0 ? Math.log10(v) : null);
      const theoV = res.layer_rms_vel_theo.map((v) => Math.log10(Math.max(v, 1e-12)));
      const valid = theoV.concat(simV.filter((v) => v !== null));
      let yMin = Math.min(...valid) - 0.4;
      let yMax = Math.max(...valid) + 0.5;
      if (yMax - yMin < 1.0) { yMin -= 0.5; yMax += 0.5; }

      drawAxesAndGrid(ctx, pad, pw, ph, 0.5, L + 0.5, yMin, yMax, "Layer Index (z = z₀)", "log₁₀ RMS Velocity (nm/s)", true, L);
      const xToPx = (idx1) => pad.l + ((idx1 - 0.5) / L) * pw;
      const yToPx = (v) => pad.t + ph - ((v - yMin) / (yMax - yMin)) * ph;

      for (let l = 0; l < L; l++) {
        const x = xToPx(l + 1);
        const yt = yToPx(theoV[l]);
        // Theoretical cross/circle
        ctx.strokeStyle = "#f59e0b";
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.arc(x, yt, 5.5, 0, Math.PI * 2);
        ctx.stroke();

        if (simV[l] !== null) {
          const ys = yToPx(simV[l]);
          ctx.fillStyle = "#38bdf8";
          ctx.beginPath();
          ctx.arc(x, ys, 3.8, 0, Math.PI * 2);
          ctx.fill();
        }
      }

      drawLegend(ctx, pad.l + 10, pad.t + 12, [
        { color: "#f59e0b", label: "Theoretical √(6D/τ) (ring)" },
        { color: "#38bdf8", label: "Simulated Monte Carlo RMS (dot)" }
      ]);
    }
  }

  // --- Shared Chart Primitives ---
  function drawPlaceholder(ctx, w, h, text) {
    ctx.fillStyle = "#64748b";
    ctx.font = "12.5px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(text, w * 0.5, h * 0.5);
    ctx.textAlign = "left";
  }

  function drawLegend(ctx, x, y, items) {
    ctx.font = "11px sans-serif";
    items.forEach((it, idx) => {
      const yy = y + idx * 16;
      ctx.fillStyle = it.color;
      ctx.fillRect(x, yy - 8, 10, 10);
      ctx.fillStyle = "#e2e8f0";
      ctx.fillText(it.label, x + 15, yy);
    });
  }

  function drawAxesAndGrid(ctx, pad, pw, ph, xMin, xMax, yMin, yMax, xLabel, yLabel, intXTicks = false, nL = 1) {
    ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
    ctx.lineWidth = 1;
    ctx.fillStyle = "#94a3b8";
    ctx.font = "10.5px monospace";

    const nYTicks = 5;
    for (let i = 0; i <= nYTicks; i++) {
      const frac = i / nYTicks;
      const y = pad.t + ph - frac * ph;
      const val = yMin + frac * (yMax - yMin);
      ctx.beginPath();
      ctx.moveTo(pad.l, y);
      ctx.lineTo(pad.l + pw, y);
      ctx.stroke();
      const lbl = Math.abs(val) >= 0.01 && Math.abs(val) < 10000 ? val.toFixed(2).replace(/\.00$/, "") : val.toExponential(1);
      ctx.textAlign = "right";
      ctx.fillText(lbl, pad.l - 6, y + 3.5);
    }

    if (intXTicks) {
      ctx.textAlign = "center";
      for (let l = 1; l <= nL; l++) {
        const x = pad.l + ((l - 0.5) / nL) * pw;
        ctx.fillText(`L${l}`, x, pad.t + ph + 15);
      }
    } else {
      const nXTicks = 5;
      ctx.textAlign = "center";
      for (let i = 0; i <= nXTicks; i++) {
        const frac = i / nXTicks;
        const x = pad.l + frac * pw;
        const val = xMin + frac * (xMax - xMin);
        ctx.beginPath();
        ctx.moveTo(x, pad.t);
        ctx.lineTo(x, pad.t + ph);
        ctx.stroke();
        const lbl = val === 0 ? "0" : (Math.abs(val) >= 0.01 && Math.abs(val) < 10000 ? +val.toPrecision(3) : val.toExponential(1));
        ctx.fillText(String(lbl), x, pad.t + ph + 15);
      }
    }

    ctx.strokeStyle = "#334155";
    ctx.strokeRect(pad.l, pad.t, pw, ph);

    ctx.fillStyle = "#cbd5e1";
    ctx.font = "11px sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(xLabel, pad.l + pw * 0.5, pad.t + ph + 31);

    ctx.save();
    ctx.translate(14, pad.t + ph * 0.5);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(yLabel, 0, 0);
    ctx.restore();
    ctx.textAlign = "left";
  }

  function drawBarChart(ctx, pad, pw, ph, labels, seriesA, seriesB, yMax, xLabel, yLabel, legA, legB) {
    drawAxesAndGrid(ctx, pad, pw, ph, 0, labels.length, 0, yMax, xLabel, yLabel, true, labels.length);
    const n = labels.length;
    const slotW = pw / Math.max(1, n);

    for (let i = 0; i < n; i++) {
      const xSlot = pad.l + i * slotW;
      if (seriesB) {
        const bw = Math.max(3, slotW * 0.34);
        const hA = (seriesA[i] / yMax) * ph;
        const hB = (seriesB[i] / yMax) * ph;
        ctx.fillStyle = "rgba(56, 189, 248, 0.85)";
        ctx.fillRect(xSlot + slotW * 0.14, pad.t + ph - hA, bw, hA);
        ctx.fillStyle = "rgba(16, 185, 129, 0.85)";
        ctx.fillRect(xSlot + slotW * 0.52, pad.t + ph - hB, bw, hB);
      } else {
        const bw = Math.max(4, slotW * 0.58);
        const hA = (seriesA[i] / yMax) * ph;
        ctx.fillStyle = paletteColor(i, n);
        ctx.globalAlpha = 0.85;
        ctx.fillRect(xSlot + (slotW - bw) * 0.5, pad.t + ph - hA, bw, hA);
        ctx.globalAlpha = 1.0;
      }
    }

    const legs = [{ color: "#38bdf8", label: legA }];
    if (legB) legs.push({ color: "#10b981", label: legB });
    drawLegend(ctx, pad.l + 10, pad.t + 12, legs);
  }

  // ============================================================================
  // Simulation Execution & KPI Updates
  // ============================================================================
  async function runSimulation(opts = {}) {
    const payload = readConfigPayload();
    if (!opts.skipCapPrompt && window.BrowserSimEngine && window.BrowserSimEngine.estimateStepPlan) {
      const plan = window.BrowserSimEngine.estimateStepPlan(payload);
      if (plan.exceedsCap) {
        const decision = await promptStepCapOverride(plan, payload);
        if (decision === "cancel") return;
        payload.allow_step_override = (decision === "override");
      }
    }

    const btn = $("btnRunSim");
    const origText = btn.textContent;
    btn.disabled = true;
    btn.textContent = "⏳ Running Simulation...";

    try {
      const mode = $("engineSelect").value;
      let result = null;

      if (mode !== "browser" && appState.juliaBackendUrl) {
        try {
          const resp = await fetch(`${appState.juliaBackendUrl}/api/simulate`, {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify(payload)
          });
          const data = await resp.json();
          if (!data.ok) throw new Error(data.error || "Julia simulation error");
          result = data.result;
        } catch (err) {
          console.warn("Julia server call failed, falling back to Browser JS engine:", err);
          appState.juliaBackendUrl = null;
          appState.juliaInfo = null;
          updateEngineBadge();
        }
      }

      if (!result) {
        // Yield 1 frame so button state paints cleanly
        await new Promise((r) => setTimeout(r, 12));
        result = window.BrowserSimEngine.runSimulationJS(payload);
      }

      appState.lastResult = result;
      updateKPIs(result);

      // Reset animation playback cleanly
      const maxF = Math.max(0, result.frame_times.length - 1);
      $("frameSlider").max = String(maxF);
      appState.playback.frameIdx = 0;
      appState.playback.floatFrame = 0;
      appState.playback.playing = true;
      $("btnPlayPause").textContent = "⏸ Pause";
      updatePlaybackReadout();

      drawParticleCanvas();
      drawProfileCanvas();
      drawDepthCanvas();
      drawDiagCanvas();
    } catch (err) {
      showToast(`Error: ${err.message}`);
    } finally {
      btn.disabled = false;
      btn.textContent = origText;
    }
  }

  function updateKPIs(res) {
    $("kpiTime").textContent = formatTime(res.total_time_sec);
    const timeSub = $("kpiTimeSub");
    const rmsTxt = Number.isFinite(res.rms_step_init_nm) ? ` • ℓ₀ ≈ ${res.rms_step_init_nm.toFixed(1)} nm` : "";
    if (res.steps_were_clamped && res.requested_n_steps) {
      timeSub.className = "kpi-sub clamped";
      timeSub.textContent = `Capped ${res.n_steps.toLocaleString()}/${res.requested_n_steps.toLocaleString()} steps • τ = ${formatTime(res.tau_sec)}`;
    } else {
      timeSub.className = "kpi-sub";
      timeSub.textContent = `${res.n_steps.toLocaleString()} steps • τ = ${formatTime(res.tau_sec)}${rmsTxt}`;
    }

    const q = res.frame_depth_quantiles;
    const lastF = res.frame_times.length - 1;
    const med = q[2][lastF];
    const q25 = q[1][lastF], q75 = q[3][lastF];
    $("kpiMedianDepth").textContent = `${med.toFixed(2)} nm`;
    $("kpiDepthIQR").textContent = `IQR: ${q25.toFixed(1)} – ${q75.toFixed(1)} nm`;

    const coreFrac = res.frame_layer_reach_frac[0][lastF] * 100.0;
    const zEnd = res.frame_zmer_mean[lastF];
    $("kpiCoreReach").textContent = `${coreFrac.toFixed(1)}%`;
    $("kpiZmerEnd").textContent = `Mean final z-mer: ${zEnd.toFixed(1)}`;

    $("kpiPerf").textContent = `${res.elapsed_ms.toFixed(1)} ms`;
    if (res.engine === "julia") {
      $("kpiPerfSub").textContent = `Julia v${res.julia_version} (${res.threads_used} threads)`;
    } else {
      $("kpiPerfSub").innerHTML = `Browser JS (1 thread) • <a class="perf-github-link" href="${GITHUB_REPO_URL}" target="_blank" rel="noopener noreferrer" title="Download the local multi-threaded Julia engine (~20× faster)">20× faster in Julia ↗</a>`;
    }
  }

  function updatePlaybackReadout() {
    const res = appState.lastResult;
    if (!res) return;
    const f = Math.min(res.frame_times.length - 1, Math.max(0, appState.playback.frameIdx));
    $("frameSlider").value = String(f);
    const t = res.frame_times[f];
    const z = res.frame_zmer_mean[f];
    $("timeReadout").textContent = `t = ${formatTime(t)} | z = ${z.toFixed(1)}`;
  }

  function animationLoop(ts) {
    if (!appState.playback.lastTick) appState.playback.lastTick = ts;
    const dt = (ts - appState.playback.lastTick) / 1000.0;
    appState.playback.lastTick = ts;

    const res = appState.lastResult;
    if (res && appState.playback.playing && res.frame_times.length > 1) {
      appState.playback.floatFrame += dt * 24.0; // ~24 frames/sec smooth playback
      if (appState.playback.floatFrame >= res.frame_times.length) {
        appState.playback.floatFrame = 0;
      }
      const newIdx = Math.floor(appState.playback.floatFrame);
      if (newIdx !== appState.playback.frameIdx) {
        appState.playback.frameIdx = newIdx;
        updatePlaybackReadout();
        drawParticleCanvas();
      }
    }
    requestAnimationFrame(animationLoop);
  }

  // ============================================================================
  // Export & Import Helpers (.jl, .csv, .json)
  // ============================================================================
  function downloadTextFile(filename, content, mime = "text/plain;charset=utf-8") {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  function buildJuliaScriptClientSide(cfg) {
    const layerLines = cfg.layers.map((l, i) => {
      const rIn = i === 0 ? 0.0 : cfg.layers[i - 1].r_outer;
      return `    LayerSpec(${rIn}, ${l.r_outer}, ${l.tg}, ${l.wp_init}, ${l.wp_end}, ${JSON.stringify(l.name)}),`;
    }).join("\n");
    return `# Auto-generated Multi-Layer Particle Radical Diffusion Script
# Run from repo root: julia --threads=auto custom_simulation.jl

include(joinpath(@__DIR__, "code", "fastSim.jl"))
using .ParticleSimEngine
using DelimitedFiles

layers = LayerSpec[
${layerLines}
]

cfg = SimConfig(
    layers = layers,
    reaction_temp_c = ${cfg.reaction_temp_c},
    t_monomer_c = ${cfg.t_monomer_c},
    use_fox_tg = ${cfg.use_fox_tg},
    start_wp_time = ${cfg.start_wp_time},
    end_wp_time = ${cfg.end_wp_time},
    mw = ${cfg.mw},
    n_radicals = ${cfg.n_radicals},
    radical_radius_nm = ${cfg.radical_radius_nm},
    zmer_init = ${cfg.zmer_init},
    n_prop_steps = ${cfg.n_prop_steps},
    prop_mode = :${cfg.prop_mode},
    tau_mode = :${cfg.tau_mode},
    n_time_steps = ${cfg.n_time_steps},
    max_step_nm = ${cfg.max_step_nm},${(cfg.n_time_steps > 50000 || cfg.tau_mode === "adaptive_step") ? "\n    allow_step_override = true," : ""}
    init_mode = :${cfg.init_mode},
    wall_collide = :${cfg.wall_collide},
    each_step = :${cfg.each_step},
)

result = run_simulation(cfg)
println("Completed in ", round(result.elapsed_ms, digits=2), " ms across ", result.threads_used, " thread(s).")
writedlm("simulation_min_depths.csv", result.final_min_depth, ',')
`;
  }

  // ============================================================================
  // Event Listeners & Initialization
  // ============================================================================
  function syncConditionalFields() {
    const tauMode = $("inpTauMode").value;
    $("boxFixedSteps").classList.toggle("hidden", tauMode !== "fixed_steps");
    $("boxAdaptiveStep").classList.toggle("hidden", tauMode !== "adaptive_step");
    $("boxCustomRadius").classList.toggle("hidden", $("inpInitMode").value !== "custom_radius");
    updateStepResolutionHint();
  }

  function bindSegmented(id, onSelect) {
    const wrap = $(id);
    wrap.querySelectorAll("button").forEach((b) => {
      b.addEventListener("click", () => {
        wrap.querySelectorAll("button").forEach((x) => x.classList.remove("active"));
        b.classList.add("active");
        onSelect(b.dataset.val);
      });
    });
  }

  function initEvents() {
    $("engineSelect").addEventListener("change", () => {
      updateEngineBadge();
      updateStepResolutionHint();
    });

    $("presetSelect").addEventListener("change", (e) => {
      if (e.target.value) {
        const label = e.target.options[e.target.selectedIndex].text;
        applyPreset(e.target.value);
        showToast(`Loaded config: ${label}`);
        e.target.value = "";
      }
    });

    $("btnSaveCustomPreset").addEventListener("click", saveCurrentAsCustomPreset);
    $("inpNewPresetName").addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        e.preventDefault();
        saveCurrentAsCustomPreset();
      }
    });

    $("btnAddLayer").addEventListener("click", () => {
      const last = appState.layers[appState.layers.length - 1];
      appState.layers.push({
        r_outer: +(last.r_outer + 6.0).toFixed(2),
        tg: last.tg,
        wp_init: last.wp_init,
        wp_end: last.wp_end ?? 1.0,
        name: `Shell ${appState.layers.length}`
      });
      markConfigModified();
      renderLayerTable();
      refreshLivePreviews();
    });

    $("btnAltTg").addEventListener("click", () => {
      const cycle = [25.4, 45.1, 102.1];
      appState.layers.forEach((l, i) => {
        l.tg = i === 0 ? 25.4 : cycle[(i - 1) % cycle.length];
      });
      markConfigModified();
      renderLayerTable();
      refreshLivePreviews();
      showToast("Applied alternating Tg = [25.4, 45.1, 102.1] °C");
    });

    $("btnToggleGen").addEventListener("click", () => $("genShellBox").classList.toggle("hidden"));
    $("btnCancelGen").addEventListener("click", () => $("genShellBox").classList.add("hidden"));
    $("btnApplyGen").addEventListener("click", () => {
      const count = Math.min(25, Math.max(1, Math.round(Number($("genCount").value) || 5)));
      const totalR = Math.max(5, Number($("genRadius").value) || 80);
      const coreR = Math.min(totalR - 0.5 * Math.max(0, count - 1), Math.max(1, Number($("genCoreR").value) || (totalR / count)));
      const spacing = $("genSpacing").value;
      const baseTg = numOr($("genTg").value, 45.1);
      const baseWp = Math.min(0.999, Math.max(0.0, numOr($("genWp").value, 0.80)));

      const newLayers = [];
      if (count === 1) {
        newLayers.push({ r_outer: totalR, tg: baseTg, wp_init: baseWp, wp_end: 1.0, name: "Core" });
      } else {
        newLayers.push({ r_outer: +coreR.toFixed(2), tg: baseTg, wp_init: baseWp, wp_end: 1.0, name: "Core" });
        const vCore = Math.pow(coreR, 3);
        const vTot = Math.pow(totalR, 3);
        for (let k = 1; k < count; k++) {
          const frac = k / (count - 1);
          const rOut = spacing === "equal_volume"
            ? Math.cbrt(vCore + frac * (vTot - vCore))
            : coreR + frac * (totalR - coreR);
          newLayers.push({
            r_outer: +rOut.toFixed(2),
            tg: baseTg,
            wp_init: baseWp,
            wp_end: 1.0,
            name: `Shell ${k}`
          });
        }
      }
      appState.layers = newLayers;
      $("genShellBox").classList.add("hidden");
      markConfigModified();
      renderLayerTable();
      refreshLivePreviews();
      showToast(`Generated ${count} concentric particle layers`);
    });

    $("btnApplyBatchWp").addEventListener("click", () => {
      const wp = Math.min(0.999, Math.max(0.0, numOr($("batchWpInit").value, 0.8)));
      appState.layers.forEach((l) => { l.wp_init = wp; });
      markConfigModified();
      renderLayerTable();
      refreshLivePreviews();
    });

    $("btnApplyBatchTg").addEventListener("click", () => {
      const tg = numOr($("batchTg").value, 45.1);
      appState.layers.forEach((l) => { l.tg = tg; });
      markConfigModified();
      renderLayerTable();
      refreshLivePreviews();
    });

    ["inpRxnTemp", "inpZmerInit", "inpUseFoxTg", "inpTMonomer", "inpNProp"].forEach((id) => {
      $(id).addEventListener("change", () => {
        markConfigModified();
        renderLayerTable();
        refreshLivePreviews();
      });
    });

    [
      "inpStartWpTime", "inpEndWpTime", "inpPropMode", "inpMw", "inpKpA", "inpKpEa",
      "inpNRadicals", "inpRadRadius", "inpTauMode", "inpNSteps", "inpMaxStepNm",
      "inpInitMode", "inpCustomInitR", "inpWallCollide", "inpEachStep", "inpSeed"
    ].forEach((id) => {
      $(id).addEventListener("change", () => {
        markConfigModified();
        updateStepResolutionHint();
      });
    });

    ["inpNSteps", "inpMaxStepNm", "inpNRadicals"].forEach((id) => {
      $(id).addEventListener("input", updateStepResolutionHint);
    });

    $("inpTauMode").addEventListener("change", syncConditionalFields);
    $("inpInitMode").addEventListener("change", syncConditionalFields);

    $("btnRunSim").addEventListener("click", () => runSimulation());
    window.addEventListener("keydown", (e) => {
      if ((e.ctrlKey || e.metaKey) && e.key === "Enter") {
        e.preventDefault();
        runSimulation();
      }
    });

    // Segmented Toggles
    bindSegmented("segViewMode", (val) => {
      appState.viewMode = val;
      drawParticleCanvas();
    });
    bindSegmented("segColorMode", (val) => {
      appState.colorMode = val;
      renderLayerTable();
      drawParticleCanvas();
    });
    bindSegmented("segProfileMetric", (val) => {
      appState.profileMetric = val;
      drawProfileCanvas();
    });
    bindSegmented("segDepthChart", (val) => {
      appState.depthChartMode = val;
      drawDepthCanvas();
    });
    bindSegmented("segDiagChart", (val) => {
      appState.diagChartMode = val;
      drawDiagCanvas();
    });

    // Playback Controls
    $("btnPlayPause").addEventListener("click", () => {
      appState.playback.playing = !appState.playback.playing;
      $("btnPlayPause").textContent = appState.playback.playing ? "⏸ Pause" : "▶ Play";
    });
    $("frameSlider").addEventListener("input", (e) => {
      appState.playback.playing = false;
      $("btnPlayPause").textContent = "▶ Play";
      appState.playback.frameIdx = Number(e.target.value);
      appState.playback.floatFrame = appState.playback.frameIdx;
      updatePlaybackReadout();
      drawParticleCanvas();
    });
    $("chkTrails").addEventListener("change", drawParticleCanvas);

    // 3D Camera Orbit & Zoom on Particle Canvas
    const pCanvas = $("particleCanvas");
    pCanvas.addEventListener("mousedown", (e) => {
      appState.camera.dragging = true;
      appState.camera.lastX = e.clientX;
      appState.camera.lastY = e.clientY;
    });
    window.addEventListener("mousemove", (e) => {
      if (!appState.camera.dragging) return;
      const dx = e.clientX - appState.camera.lastX;
      const dy = e.clientY - appState.camera.lastY;
      appState.camera.lastX = e.clientX;
      appState.camera.lastY = e.clientY;
      appState.camera.yaw += dx * 0.008;
      appState.camera.pitch = Math.max(-1.45, Math.min(1.45, appState.camera.pitch + dy * 0.008));
      drawParticleCanvas();
    });
    window.addEventListener("mouseup", () => { appState.camera.dragging = false; });
    pCanvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      const factor = e.deltaY < 0 ? 1.08 : 0.92;
      appState.camera.zoom = Math.min(2.6, Math.max(0.45, appState.camera.zoom * factor));
      drawParticleCanvas();
    }, { passive: false });

    // Exports & Imports
    $("btnExportJl").addEventListener("click", async () => {
      const cfg = readConfigPayload();
      if (appState.juliaBackendUrl) {
        try {
          const r = await fetch(`${appState.juliaBackendUrl}/api/export_script`, {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify(cfg)
          });
          const d = await r.json();
          if (d.ok) {
            downloadTextFile("custom_particle_sim.jl", d.script);
            showToast("Exported standalone Julia script (.jl)");
            return;
          }
        } catch (_) {}
      }
      downloadTextFile("custom_particle_sim.jl", buildJuliaScriptClientSide(cfg));
      showToast("Exported standalone Julia script (.jl)");
    });

    $("btnExportCsv").addEventListener("click", () => {
      const res = appState.lastResult;
      if (!res) {
        showToast("Run a simulation first to export CSV results");
        return;
      }
      const rows = ["radical_id,deepest_radius_nm,final_radius_nm,deepest_layer,final_zmer"];
      for (let j = 0; j < res.final_min_depth.length; j++) {
        rows.push(`${j + 1},${res.final_min_depth[j]},${res.final_radius[j]},${res.final_min_layer[j]},${res.final_zmer[j]}`);
      }
      downloadTextFile("particle_radical_results.csv", rows.join("\n"), "text/csv;charset=utf-8");
      showToast(`Exported CSV for ${res.final_min_depth.length} radicals`);
    });

    $("btnExportJson").addEventListener("click", () => {
      const cfg = readConfigPayload();
      downloadTextFile("particle_config.json", JSON.stringify(cfg, null, 2), "application/json");
      showToast("Saved particle & radical configuration JSON");
    });

    $("fileImportJson").addEventListener("change", (e) => {
      const file = e.target.files[0];
      if (!file) return;
      const reader = new FileReader();
      reader.onload = () => {
        try {
          const cfg = JSON.parse(String(reader.result));
          if (!Array.isArray(cfg.layers) || cfg.layers.length === 0) {
            throw new Error("Invalid config JSON: missing layers array");
          }
          const importedName = file.name.replace(/\.json$/i, "") || "Imported Config";
          applyConfigObject(cfg, "imported:" + Date.now(), importedName, false);
          appState.isConfigModified = true;
          updateCurrentConfigCard();
          showToast(`Imported configuration "${importedName}" (type a name to save in UI)`);
        } catch (err) {
          showToast(`Import failed: ${err.message}`);
        }
      };
      reader.readAsText(file);
      e.target.value = "";
    });

    window.addEventListener("resize", () => {
      drawParticleCanvas();
      drawProfileCanvas();
      drawDepthCanvas();
      drawDiagCanvas();
    });
  }

  // --- Boot ---
  async function boot() {
    appState.customPresets = loadCustomPresetsFromLocal();
    syncConditionalFields();
    initEvents();
    renderLayerTable();
    renderPresetSection();
    refreshLivePreviews();
    drawDepthCanvas();
    drawDiagCanvas();
    requestAnimationFrame(animationLoop);

    await detectJuliaBackend();
    updateStepResolutionHint();
    await syncCustomPresetsWithBackend();
    await runSimulation({ skipCapPrompt: true });
  }

  window.addEventListener("DOMContentLoaded", boot);
})();
