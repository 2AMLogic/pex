/* pex.2amlogic.com interactive workbench controller */
"use strict";

(function () {
  const SVG_NS = "http://www.w3.org/2000/svg";
  const MONO_FONT = "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace";

  const PRESETS = {
    resistance: [
      {
        id: "m1-via-m2-kelvin",
        label: "M1 -> VIA1 -> M2 Kelvin",
        description:
          "Multilayer M1 (cyan, 0.085 Ohm/sq) to M2 (orange, 0.045 Ohm/sq) transition across a 2x2 VIA1 bank (4.5 Ohm/cut) with orthogonal 4-wire Kelvin sense arms (dbu = 0.1 um).",
        request: {
          mode: "resistance",
          subckt_name: "m1_via_m2_kelvin",
          dbu_um: 0.1,
          mesh: {
            max_cell: 5.0,
            regions: []
          },
          layers: [
            {
              name: "M1",
              sheet_resistance: 0.085,
              outline: [
                [0, 70],
                [105, 70],
                [105, 15],
                [125, 15],
                [125, 70],
                [150, 70],
                [150, 130],
                [0, 130]
              ],
              holes: [],
              terminals: [
                { kind: "edge", name: "drive_in", start: [0, 70], end: [0, 130] },
                { kind: "edge", name: "kelvin_m1", start: [105, 15], end: [125, 15] }
              ]
            },
            {
              name: "M2",
              sheet_resistance: 0.045,
              outline: [
                [90, 70],
                [240, 70],
                [240, 130],
                [135, 130],
                [135, 185],
                [115, 185],
                [115, 130],
                [90, 130]
              ],
              holes: [],
              terminals: [
                { kind: "edge", name: "drive_out", start: [240, 70], end: [240, 130] },
                { kind: "edge", name: "kelvin_m2", start: [115, 185], end: [135, 185] }
              ]
            }
          ],
          cuts: [
            { lower: "M1", upper: "M2", centre: [108, 88], cut_width_um: 0.4, resistance_per_cut_ohm: 4.5 },
            { lower: "M1", upper: "M2", centre: [132, 88], cut_width_um: 0.4, resistance_per_cut_ohm: 4.5 },
            { lower: "M1", upper: "M2", centre: [108, 112], cut_width_um: 0.4, resistance_per_cut_ohm: 4.5 },
            { lower: "M1", upper: "M2", centre: [132, 112], cut_width_um: 0.4, resistance_per_cut_ohm: 4.5 }
          ]
        }
      },
      {
        id: "slotted-busbar",
        label: "Slotted Busbar (Crowding)",
        description:
          "40 x 12 um copper power strap (R_sq = 0.03 Ohm/sq) with two staggered stress-relief slots, local 0.5 um slot-tip mesh refinement, and solved sheet current-density vector field.",
        request: {
          mode: "resistance",
          subckt_name: "slotted_busbar",
          dbu_um: 1.0,
          mesh: {
            max_cell: 1.0,
            regions: [{ min: [6, 2], max: [34, 10], max_cell: 0.5 }]
          },
          layers: [
            {
              name: "M2",
              sheet_resistance: 0.03,
              outline: [
                [0, 0],
                [40, 0],
                [40, 12],
                [0, 12]
              ],
              holes: [
                [
                  [8, 3],
                  [24, 3],
                  [24, 5],
                  [8, 5]
                ],
                [
                  [16, 7],
                  [32, 7],
                  [32, 9],
                  [16, 9]
                ]
              ],
              terminals: [
                { kind: "edge", name: "vin", start: [0, 0], end: [0, 12] },
                { kind: "edge", name: "vout", start: [40, 0], end: [40, 12] },
                { kind: "edge", name: "sense_mid", start: [18, 12], end: [22, 12] }
              ]
            }
          ],
          cuts: []
        }
      },
      {
        id: "oblique-tapered-bend",
        label: "Oblique Chamfered L-Bend",
        description:
          "Non-Manhattan tapered L-bend (R_sq = 0.075 Ohm/sq) with angled feed, 45-degree outer chamfer, inner bevel, rotated diamond slot, and mixed edge + rectangular ports.",
        request: {
          mode: "resistance",
          subckt_name: "oblique_tapered_bend",
          dbu_um: 1.0,
          mesh: {
            max_cell: 1.0,
            regions: []
          },
          layers: [
            {
              name: "M1",
              sheet_resistance: 0.075,
              outline: [
                [0, 2],
                [12, 0],
                [22, 0],
                [28, 6],
                [28, 26],
                [18, 26],
                [18, 13],
                [13, 8],
                [0, 8]
              ],
              holes: [
                [
                  [23, 14],
                  [25, 17],
                  [23, 20],
                  [21, 17]
                ]
              ],
              terminals: [
                { kind: "edge", name: "port_west", start: [0, 2], end: [0, 8] },
                { kind: "edge", name: "port_north", start: [18, 26], end: [28, 26] },
                { kind: "rect", name: "tap_corner", min: [19, 3], max: [22, 6] }
              ]
            }
          ],
          cuts: []
        }
      }
    ],
    capacitance: [
      {
        id: "coupled-ild-crossover",
        label: "Stratified ILD Crossover",
        description:
          "Coupled M1 aggressor/victim pair under an orthogonal M2 crossover inside a 3-layer grounded SiO2 (3.9) / IMD (4.1) / Si3N4 (7.0) planar dielectric stack.",
        request: {
          mode: "capacitance",
          subckt_name: "coupled_ild_crossover",
          dbu_um: 1.0,
          surface: "thin_sheet",
          max_edge_um: 2.0,
          medium: {
            kind: "stratified",
            top_epsilon_r: 1.0,
            backside: "ground",
            dielectrics: [
              { z_bottom_um: 0.0, thickness_um: 0.6, epsilon_r: 3.9 },
              { z_bottom_um: 0.6, thickness_um: 1.8, epsilon_r: 4.1 },
              { z_bottom_um: 2.4, thickness_um: 0.5, epsilon_r: 7.0 }
            ]
          },
          conductors: [
            { name: "M1", z_bottom_um: 0.7, thickness_um: 0.3 },
            { name: "M2", z_bottom_um: 1.5, thickness_um: 0.4 }
          ],
          shapes: [
            {
              layer: "M1",
              conductor: "aggressor",
              outline: [
                [0, 0],
                [12, 0],
                [12, 2],
                [0, 2]
              ],
              holes: []
            },
            {
              layer: "M1",
              conductor: "victim",
              outline: [
                [0, 3],
                [12, 3],
                [12, 5],
                [0, 5]
              ],
              holes: []
            },
            {
              layer: "M2",
              conductor: "m2_cross",
              outline: [
                [3, 0],
                [9, 0],
                [9, 5],
                [3, 5]
              ],
              holes: []
            }
          ]
        }
      },
      {
        id: "lossy-si-diffpair",
        label: "Lossy 10 Ohm-cm Si (Y=G+jwC)",
        description:
          "Coupled differential pair + substrate tap on a 10 Ohm-cm conductive silicon wafer (sigma = 10 S/m, f_z = 15.1 GHz) under SiO2/Si3N4 passivation; extracts narrowband RC subcircuit.",
        hasFrequencyChips: true,
        request: {
          mode: "capacitance",
          subckt_name: "lossy_si_diffpair",
          dbu_um: 1.0,
          surface: "thin_sheet",
          max_edge_um: 2.0,
          frequency_hz: 2400000000.0,
          medium: {
            kind: "stratified",
            top_epsilon_r: 1.0,
            backside: "ground",
            dielectrics: [
              { z_bottom_um: 0.0, thickness_um: 4.0, epsilon_r: 11.9, resistivity_ohm_cm: 10.0 },
              { z_bottom_um: 4.0, thickness_um: 1.0, epsilon_r: 3.9 },
              { z_bottom_um: 5.0, thickness_um: 0.6, epsilon_r: 7.0 }
            ]
          },
          conductors: [{ name: "M1", z_bottom_um: 3.9, thickness_um: 0.2 }],
          shapes: [
            {
              layer: "M1",
              conductor: "diff_p",
              outline: [
                [0, 0],
                [6, 0],
                [6, 2],
                [0, 2]
              ],
              holes: []
            },
            {
              layer: "M1",
              conductor: "diff_n",
              outline: [
                [0, 4],
                [6, 4],
                [6, 6],
                [0, 6]
              ],
              holes: []
            },
            {
              layer: "M1",
              conductor: "sub_tap",
              outline: [
                [8, 1],
                [10, 1],
                [10, 5],
                [8, 5]
              ],
              holes: []
            }
          ]
        }
      },
      {
        id: "slotted-plate-cap",
        label: "3D Slotted Plate Cap",
        description:
          "Finite-thickness 3D M1/M2 overlapping plate capacitor (120 top, bottom, and vertical sidewall panels) with a 4 x 4 um interior M2 cutout window over a z = 0 ground plane.",
        request: {
          mode: "capacitance",
          subckt_name: "slotted_plate_cap",
          dbu_um: 1.0,
          surface: "finite_thickness",
          max_edge_um: 2.5,
          medium: {
            kind: "homogeneous",
            epsilon_r: 3.9,
            ground_z_um: 0.0
          },
          conductors: [
            { name: "M1", z_bottom_um: 0.5, thickness_um: 0.3 },
            { name: "M2", z_bottom_um: 1.1, thickness_um: 0.4 }
          ],
          shapes: [
            {
              layer: "M1",
              conductor: "bottom_m1",
              outline: [
                [0, 0],
                [10, 0],
                [10, 10],
                [0, 10]
              ],
              holes: []
            },
            {
              layer: "M2",
              conductor: "top_m2_slotted",
              outline: [
                [0, 0],
                [10, 0],
                [10, 10],
                [0, 10]
              ],
              holes: [
                [
                  [3, 3],
                  [7, 3],
                  [7, 7],
                  [3, 7]
                ]
              ]
            }
          ]
        }
      }
    ]
  };

  const state = {
    mode: "resistance",
    presetId: "m1-via-m2-kelvin",
    matrixView: "primary",
    outputView: "spice",
    lastResponse: null,
    lastWallMs: null,
    reqSeq: 0,
    activeSolveId: 0
  };

  const els = {
    statusPill: document.getElementById("wasm-status"),
    statusText: document.getElementById("wasm-status-text"),
    modeTabs: Array.from(document.querySelectorAll(".mode-tab")),
    presetButtons: document.getElementById("preset-buttons"),
    presetDescription: document.getElementById("preset-description"),
    freqChipsWrap: document.getElementById("freq-chips"),
    freqChipBtns: Array.from(document.querySelectorAll(".chip-btn")),
    viewportTitle: document.getElementById("viewport-title"),
    viewportMeta: document.getElementById("viewport-meta"),
    svg: document.getElementById("geometry-svg"),
    matrixPanelTitle: document.getElementById("matrix-panel-title"),
    matrixTabs: document.getElementById("matrix-tabs"),
    matrixTableWrap: document.getElementById("matrix-table-wrap"),
    invariantBadge: document.getElementById("invariant-badge"),
    invariantMetrics: document.getElementById("invariant-metrics"),
    editor: document.getElementById("deck-editor"),
    editorHint: document.getElementById("editor-hint"),
    errorBanner: document.getElementById("error-banner"),
    btnReset: document.getElementById("btn-reset"),
    btnSolve: document.getElementById("btn-solve"),
    btnCopy: document.getElementById("btn-copy"),
    outputTabs: Array.from(document.querySelectorAll("#output-tabs .sub-tab")),
    codeOutput: document.getElementById("code-output"),
    kpis: [0, 1, 2, 3].map((i) => ({
      title: document.getElementById(`kpi-${i}-title`),
      val: document.getElementById(`kpi-${i}-val`),
      sub: document.getElementById(`kpi-${i}-sub`)
    }))
  };

  const wasmUrl = new URL("./assets/wasm/pex_wasm.wasm", window.location.href).toString();
  const worker = new Worker("./assets/workbench-worker.js");

  function setStatus(kind, text) {
    els.statusPill.setAttribute("data-state", kind);
    els.statusText.textContent = text;
  }

  function showError(msg) {
    if (!msg) {
      els.errorBanner.hidden = true;
      els.errorBanner.textContent = "";
      return;
    }
    els.errorBanner.hidden = false;
    els.errorBanner.textContent = msg;
  }

  function getPreset(mode, id) {
    const list = PRESETS[mode] || [];
    return list.find((p) => p.id === id) || list[0];
  }

  function renderPresetButtons() {
    els.presetButtons.textContent = "";
    const list = PRESETS[state.mode] || [];
    for (const preset of list) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "preset-btn" + (preset.id === state.presetId ? " active" : "");
      btn.textContent = preset.label;
      btn.addEventListener("click", () => {
        selectPreset(state.mode, preset.id);
      });
      els.presetButtons.appendChild(btn);
    }
  }

  function updateFreqChipHighlight(freqHz) {
    for (const btn of els.freqChipBtns) {
      const target = Number(btn.getAttribute("data-freq"));
      const match = Number.isFinite(freqHz) && Math.abs(target - freqHz) <= target * 0.02;
      btn.classList.toggle("active", match);
    }
  }

  function selectPreset(mode, presetId) {
    state.mode = mode;
    const preset = getPreset(mode, presetId);
    state.presetId = preset.id;
    state.matrixView = "primary";

    for (const tab of els.modeTabs) {
      const active = tab.getAttribute("data-mode") === mode;
      tab.classList.toggle("active", active);
      tab.setAttribute("aria-selected", active ? "true" : "false");
    }

    renderPresetButtons();
    els.presetDescription.textContent = preset.description;
    els.freqChipsWrap.hidden = !preset.hasFrequencyChips;
    if (preset.hasFrequencyChips) {
      updateFreqChipHighlight(preset.request.frequency_hz);
    }

    if (mode === "resistance") {
      els.editorHint.textContent =
        "Edit polygon vertices, slot holes, sheet_resistance, or via cuts and press Cmd+Enter (Ctrl+Enter) to re-solve.";
    } else {
      els.editorHint.textContent =
        "Edit max_edge_um, dielectric epsilon_r / resistivity_ohm_cm, frequency_hz, or conductor outlines and press Cmd+Enter (Ctrl+Enter).";
    }

    els.editor.value = JSON.stringify(preset.request, null, 2);
    triggerSolve();
  }

  function triggerSolve() {
    showError(null);
    let parsed;
    try {
      parsed = JSON.parse(els.editor.value);
    } catch (err) {
      showError("JSON syntax error: " + (err && err.message ? err.message : String(err)));
      setStatus("error", "WASM · JSON ERROR");
      return;
    }

    if (parsed && typeof parsed.frequency_hz === "number" && !els.freqChipsWrap.hidden) {
      updateFreqChipHighlight(parsed.frequency_hz);
    }

    const id = ++state.reqSeq;
    state.activeSolveId = id;
    setStatus("loading", "WASM · SOLVING");
    worker.postMessage({
      id,
      type: "solve",
      wasmUrl,
      request: parsed
    });
  }

  worker.onmessage = (ev) => {
    const msg = ev.data || {};
    if (msg.type === "ready") {
      if (!state.lastResponse && state.activeSolveId === 0) {
        setStatus("ready", "WASM · READY");
      }
      return;
    }
    if (msg.id !== state.activeSolveId) {
      return;
    }
    if (msg.type === "error") {
      showError(msg.error || "Unknown WASM solver error");
      setStatus("error", "WASM · SOLVE FAULT");
      return;
    }
    if (msg.type === "result") {
      state.lastResponse = msg.response;
      state.lastWallMs = msg.wallMs;
      showError(null);
      setStatus("ready", `WASM · READY (${msg.wallMs.toFixed(1)} ms)`);
      renderResponse(msg.response, msg.wallMs);
    }
  };

  worker.onerror = (err) => {
    showError("Worker runtime error: " + (err && err.message ? err.message : "failed to load worker"));
    setStatus("error", "WASM · WORKER FAULT");
  };

  function fmtNum(val, digits) {
    if (val === null || val === undefined || !Number.isFinite(val)) return "--";
    if (val === 0) return "0";
    const abs = Math.abs(val);
    if (abs >= 1e5 || abs < 1e-3) {
      return val.toExponential(Math.max(1, digits - 1));
    }
    return Number(val.toPrecision(digits)).toString();
  }

  function fmtFreq(hz) {
    if (!Number.isFinite(hz) || hz <= 0) return "DC / Static";
    if (hz >= 1e9) return `${(hz / 1e9).toFixed(2)} GHz`;
    if (hz >= 1e6) return `${(hz / 1e6).toFixed(1)} MHz`;
    if (hz >= 1e3) return `${(hz / 1e3).toFixed(1)} kHz`;
    return `${hz.toFixed(1)} Hz`;
  }

  function renderResponse(resp, wallMs) {
    if (resp.mode === "resistance") {
      renderResistanceKpis(resp, wallMs);
      renderResistanceSvg(resp);
      renderResistanceMatrices(resp);
      renderResistanceInvariants(resp);
    } else if (resp.mode === "capacitance") {
      renderCapacitanceKpis(resp, wallMs);
      renderCapacitanceSvg(resp);
      renderCapacitanceMatrices(resp);
      renderCapacitanceInvariants(resp);
    }
    renderCodeOutput();
  }

  function renderCodeOutput() {
    const resp = state.lastResponse;
    if (!resp) return;
    if (state.outputView === "spice") {
      els.codeOutput.textContent = resp.spice_subckt || "* No subcircuit emitted";
    } else if (resp.mode === "resistance" && resp.report_json) {
      els.codeOutput.textContent = resp.report_json;
    } else {
      const summary = Object.assign({}, resp);
      if (summary.geometry && summary.geometry.panels && summary.geometry.panels.length > 24) {
        summary.geometry = Object.assign({}, summary.geometry, {
          panels: `[${summary.geometry.panels.length} 3D surface panels omitted for readability]`
        });
      }
      els.codeOutput.textContent = JSON.stringify(summary, null, 2);
    }
  }

  function renderResistanceKpis(resp, wallMs) {
    const t = resp.terminals;
    const reff = resp.effective_resistance_ohm;
    let rPrimary = "--";
    let rPairLabel = `${t.length}p`;
    if (t.length >= 2) {
      let idxB = 1;
      const driveOutIdx = t.indexOf("drive_out");
      if (driveOutIdx > 0) idxB = driveOutIdx;
      rPrimary = `${fmtNum(reff[0][idxB], 5)} Ohm`;
      rPairLabel = `(${t[0]}..${t[idxB]}, ${resp.branches.length} br)`;
    }
    els.kpis[0].title.textContent = "R_EFF";
    els.kpis[0].val.textContent = rPrimary;
    els.kpis[0].sub.textContent = rPairLabel;

    els.kpis[1].title.textContent = "FV MESH";
    els.kpis[1].val.textContent = `${resp.diagnostics.cells.toLocaleString()} cells`;
    els.kpis[1].sub.textContent = `(${resp.diagnostics.unknowns.toLocaleString()} unk, dbu ${resp.dbu_um} um)`;

    const maxIter = resp.diagnostics.iterations.reduce((a, b) => Math.max(a, b), 0);
    const maxRes = resp.diagnostics.residuals.reduce((a, b) => Math.max(a, b), 0);
    els.kpis[2].title.textContent = "PCG";
    els.kpis[2].val.textContent = `${maxIter} iters · ${wallMs.toFixed(1)} ms`;
    els.kpis[2].sub.textContent = `(res ${maxRes === 0 ? "0" : maxRes.toExponential(1)})`;

    els.kpis[3].title.textContent = "VERIFY";
    els.kpis[3].val.textContent = resp.invariants.conductance_laplacian_ok
      ? "PASS · PSD"
      : "FAILED";
    els.kpis[3].val.className =
      "ro-v" + (resp.invariants.conductance_laplacian_ok ? " accent-cyan" : "");
    els.kpis[3].sub.textContent = `(row <= ${resp.invariants.max_row_sum_abs_s.toExponential(1)} S)`;
  }

  function renderCapacitanceKpis(resp, wallMs) {
    const c = resp.capacitance_ff;
    const names = resp.conductors;
    els.kpis[0].title.textContent = "MAXWELL C";
    if (names.length >= 2 && resp.coupling_pairs.length > 0) {
      const topPair = resp.coupling_pairs
        .slice()
        .sort((a, b) => b.mutual_capacitance_ff - a.mutual_capacitance_ff)[0];
      els.kpis[0].val.textContent = `C_m ${fmtNum(topPair.mutual_capacitance_ff, 4)} fF`;
      els.kpis[0].sub.textContent = `(${topPair.conductor_a}<->${topPair.conductor_b}, ${(
        topPair.coupling_ratio_a * 100
      ).toFixed(1)}%)`;
    } else {
      els.kpis[0].val.textContent = `C_11 ${fmtNum(c[0][0], 4)} fF`;
      els.kpis[0].sub.textContent = `(${names[0]})`;
    }

    const pb = resp.panel_breakdown;
    els.kpis[1].title.textContent = "PANELS";
    els.kpis[1].val.textContent = `${resp.panel_count} (${resp.surface})`;
    els.kpis[1].sub.textContent =
      resp.surface === "finite_thickness"
        ? `(t${pb.top}/b${pb.bottom}/w${pb.sidewall})`
        : `(mid ${pb.midplane}, ${wallMs.toFixed(1)} ms)`;

    els.kpis[2].title.textContent = "KERNEL";
    if (resp.solver_kind === "lossy_substrate_admittance") {
      els.kpis[2].val.textContent = `Y=G+jwC @ ${fmtFreq(resp.frequency_hz)}`;
      const q0 = resp.shunt_to_ground[0] && resp.shunt_to_ground[0].quality_factor_q;
      els.kpis[2].sub.textContent = Number.isFinite(q0)
        ? `(Q=${fmtNum(q0, 3)})`
        : "(LDL^T)";
    } else if (resp.solver_kind === "stratified_maxwell") {
      els.kpis[2].val.textContent = "Stratified Chew";
      els.kpis[2].sub.textContent = `(${resp.geometry.dielectrics.length} slabs, ${resp.geometry.backside})`;
    } else {
      els.kpis[2].val.textContent = "Wilton BEM";
      els.kpis[2].sub.textContent = `(${resp.geometry.backside}, ${wallMs.toFixed(1)} ms)`;
    }

    els.kpis[3].title.textContent = "VERIFY";
    els.kpis[3].val.textContent = resp.invariants.maxwell_verified
      ? "PASS · Passive"
      : "UNDER-RESOLVED";
    els.kpis[3].val.className =
      "ro-v" + (resp.invariants.maxwell_verified ? " accent-cyan" : "");
    els.kpis[3].sub.textContent = `(|dC| <= ${resp.invariants.reciprocity_max_delta_ff.toExponential(1)} fF)`;
  }

  function svgEl(tag, attrs, text) {
    const el = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      for (const [k, v] of Object.entries(attrs)) {
        el.setAttribute(k, String(v));
      }
    }
    if (text !== undefined) {
      el.textContent = text;
    }
    return el;
  }

  function layerPalette(layerName, idx) {
    const upper = String(layerName || "").toUpperCase();
    if (upper.includes("M2") || idx === 1) {
      return {
        stroke: "#ffa028",
        fill: "rgba(255, 160, 40, 0.16)",
        tag: "#ffa028"
      };
    }
    if (upper.includes("M1") || idx === 0) {
      return {
        stroke: "#3ee0e8",
        fill: "rgba(62, 224, 232, 0.15)",
        tag: "#3ee0e8"
      };
    }
    return {
      stroke: "#c6cdd6",
      fill: "rgba(198, 205, 214, 0.14)",
      tag: "#c6cdd6"
    };
  }

  function niceStep(spanUm) {
    const raw = spanUm / 5;
    const pow = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1e-6))));
    for (const m of [1, 2, 5, 10]) {
      if (m * pow >= raw) return m * pow;
    }
    return 10 * pow;
  }

  function renderResistanceSvg(resp) {
    const svg = els.svg;
    svg.textContent = "";
    const W = 760;
    const H = 360;
    const padL = 56;
    const padR = 56;
    const padT = 42;
    const padB = 42;

    const geom = resp.geometry;
    const [minX, minY, maxX, maxY] = geom.bbox;
    const spanX = Math.max(maxX - minX, 1);
    const spanY = Math.max(maxY - minY, 1);
    const scale = Math.min((W - padL - padR) / spanX, (H - padT - padB) / spanY);
    const midX = 0.5 * (minX + maxX);
    const midY = 0.5 * (minY + maxY);
    const cx = padL + 0.5 * (W - padL - padR);
    const cy = padT + 0.5 * (H - padT - padB);

    const tx = (x) => cx + (x - midX) * scale;
    const ty = (y) => cy - (y - midY) * scale;

    els.viewportTitle.textContent =
      resp.extraction_kind === "multilayer"
        ? "MULTILAYER POLYGON & VIA-CUT VIEWPORT"
        : "POLYGON, SLOT & SHEET CURRENT-DENSITY VIEWPORT";
    els.viewportMeta.textContent = `${(spanX * geom.dbu_um).toFixed(1)} x ${(
      spanY * geom.dbu_um
    ).toFixed(1)} um · ${resp.diagnostics.cells} FV cells`;

    svg.appendChild(svgEl("rect", { x: 0, y: 0, width: W, height: H, fill: "#0b0e13" }));

    // Background layout grid
    const gridG = svgEl("g", { stroke: "#161b24", "stroke-width": 1 });
    const stepUnits = niceStep(Math.max(spanX, spanY));
    const gx0 = Math.floor((minX - stepUnits) / stepUnits) * stepUnits;
    const gx1 = Math.ceil((maxX + stepUnits) / stepUnits) * stepUnits;
    for (let gx = gx0; gx <= gx1; gx += stepUnits) {
      const sx = tx(gx);
      if (sx >= 12 && sx <= W - 12) {
        gridG.appendChild(svgEl("line", { x1: sx, y1: 26, x2: sx, y2: H - 24 }));
      }
    }
    const gy0 = Math.floor((minY - stepUnits) / stepUnits) * stepUnits;
    const gy1 = Math.ceil((maxY + stepUnits) / stepUnits) * stepUnits;
    for (let gy = gy0; gy <= gy1; gy += stepUnits) {
      const sy = ty(gy);
      if (sy >= 26 && sy <= H - 24) {
        gridG.appendChild(svgEl("line", { x1: 12, y1: sy, x2: W - 12, y2: sy }));
      }
    }
    svg.appendChild(gridG);

    // Layer polygons (outline + holes via evenodd)
    geom.layers.forEach((layer, idx) => {
      const pal = layerPalette(layer.name, idx);
      const parts = [];
      const pushRing = (ring) => {
        ring.forEach((pt, i) => {
          parts.push(`${i === 0 ? "M" : "L"}${tx(pt[0]).toFixed(2)},${ty(pt[1]).toFixed(2)}`);
        });
        parts.push("Z");
      };
      pushRing(layer.outline);
      for (const hole of layer.holes) {
        pushRing(hole);
      }
      svg.appendChild(
        svgEl("path", {
          d: parts.join(" "),
          fill: pal.fill,
          stroke: pal.stroke,
          "stroke-width": 1.8,
          "fill-rule": "evenodd"
        })
      );
    });

    // Precompute via cut boxes and callout rect so vector arrows & J_max never collide with them
    let viaBoxRect = null;
    const cutScreenBoxes = (geom.cuts || []).map((cut) => {
      const hw = Math.max(cut.half_width_units * scale, 4.5);
      return { sx: tx(cut.centre[0]), sy: ty(cut.centre[1]), hw };
    });
    if (geom.cuts && geom.cuts.length > 0) {
      const c0 = geom.cuts[0];
      const meanX = cutScreenBoxes.reduce((acc, c) => acc + c.sx, 0) / cutScreenBoxes.length;
      const maxCutY = cutScreenBoxes.reduce((acc, c) => Math.max(acc, c.sy), 0);
      const viaText = `${geom.cuts.length}x VIA (${c0.lower}<->${c0.upper}, ${c0.resistance_per_cut_ohm} Ohm)`;
      const viaW = viaText.length * 6.1 + 12;
      const viaBoxY = Math.min(H - 46, maxCutY + 14);
      viaBoxRect = {
        x: meanX - 0.5 * viaW,
        y: viaBoxY,
        w: viaW,
        h: 16,
        meanX,
        text: viaText
      };
    }

    // Interior potential & current-density vector field (single-layer and multilayer)
    if (resp.field && resp.field.samples && resp.field.samples.length > 0) {
      const fieldG = svgEl("g");
      const samples = resp.field.samples;
      const isMulti = resp.extraction_kind === "multilayer";
      let refPeakJ = Math.max(resp.field.peak_current_density_a_per_unit, 1e-18);
      if (isMulti) {
        // Use 92nd-percentile sheet |J| for vector scaling so local via-pinch spikes don't dwarf strap arrows
        const sortedJ = samples
          .map((s) => s.j_mag)
          .filter((v) => v > 0)
          .sort((a, b) => a - b);
        if (sortedJ.length > 8) {
          refPeakJ = Math.max(sortedJ[Math.floor(sortedJ.length * 0.92)], 1e-18);
        }
      }

      // Spatially uniform 2-D screen-space grid binning for clean, non-overlapping vector arrows
      const binSize = isMulti ? 22 : 20;
      const bins = new Map();
      samples.forEach((s) => {
        const sx = tx(s.x);
        const sy = ty(s.y);
        if (s.j_mag <= 0.035 * refPeakJ) return;
        for (const cb of cutScreenBoxes) {
          if (Math.abs(sx - cb.sx) < cb.hw + 6 && Math.abs(sy - cb.sy) < cb.hw + 6) {
            return;
          }
        }
        if (
          viaBoxRect &&
          sx >= viaBoxRect.x - 4 &&
          sx <= viaBoxRect.x + viaBoxRect.w + 4 &&
          sy >= viaBoxRect.y - 4 &&
          sy <= viaBoxRect.y + viaBoxRect.h + 4
        ) {
          return;
        }
        const gx = Math.floor(sx / binSize);
        const gy = Math.floor(sy / binSize);
        const key = `${gx}:${gy}`;
        const cxBin = (gx + 0.5) * binSize;
        const cyBin = (gy + 0.5) * binSize;
        const dist2 = (sx - cxBin) * (sx - cxBin) + (sy - cyBin) * (sy - cyBin);
        const prev = bins.get(key);
        if (
          !prev ||
          (isMulti && s.j_mag > prev.s.j_mag * 1.12) ||
          (!isMulti && dist2 < prev.dist2)
        ) {
          bins.set(key, { s, sx, sy, dist2 });
        }
      });

      // Subtle potential dots only on non-multilayer background mesh (kept tiny so arrows never look backward)
      if (!isMulti) {
        samples.forEach((s) => {
          const sx = tx(s.x);
          const sy = ty(s.y);
          const pot = Math.max(0, Math.min(1, s.potential_v));
          const dotColor = pot > 0.5 ? "#3ee0e8" : "#ffa028";
          fieldG.appendChild(
            svgEl("circle", {
              cx: sx.toFixed(1),
              cy: sy.toFixed(1),
              r: "0.75",
              fill: dotColor,
              "fill-opacity": "0.18"
            })
          );
        });
      }

      // Crisp centered current-density vector arrows with explicit directional arrowheads
      const maxArrowLen = isMulti ? 13.5 : 12.5;
      for (const { s, sx, sy } of bins.values()) {
        const normJ = Math.min(1, s.j_mag / refPeakJ);
        const ux = s.jx / s.j_mag;
        const uy = -s.jy / s.j_mag;
        const len = maxArrowLen * (0.52 + 0.48 * normJ);
        const tailX = sx - ux * 0.46 * len;
        const tailY = sy - uy * 0.46 * len;
        const tipX = sx + ux * 0.54 * len;
        const tipY = sy + uy * 0.54 * len;
        const headL = Math.max(3.4, Math.min(5.0, 0.42 * len));
        const headW = 0.56 * headL;
        const shaftEndX = tipX - ux * (headL * 0.72);
        const shaftEndY = tipY - uy * (headL * 0.72);

        let color = normJ > 0.62 ? "#ffa028" : "#3ee0e8";
        if (isMulti && typeof s.layer === "number") {
          color = layerPalette(geom.layers[s.layer] && geom.layers[s.layer].name, s.layer).stroke;
        }
        const opacity = (0.62 + 0.36 * normJ).toFixed(2);
        fieldG.appendChild(
          svgEl("line", {
            x1: tailX.toFixed(1),
            y1: tailY.toFixed(1),
            x2: shaftEndX.toFixed(1),
            y2: shaftEndY.toFixed(1),
            stroke: color,
            "stroke-width": (1.05 + 0.75 * normJ).toFixed(2),
            "stroke-linecap": "round",
            "stroke-opacity": opacity
          })
        );
        const w1x = tipX - ux * headL - uy * headW;
        const w1y = tipY - uy * headL + ux * headW;
        const w2x = tipX - ux * headL + uy * headW;
        const w2y = tipY - uy * headL - ux * headW;
        fieldG.appendChild(
          svgEl("polygon", {
            points: `${tipX.toFixed(1)},${tipY.toFixed(1)} ${w1x.toFixed(1)},${w1y.toFixed(1)} ${w2x.toFixed(1)},${w2y.toFixed(1)}`,
            fill: color,
            "fill-opacity": opacity
          })
        );
      }

      // Mark peak current density hotspot on single-layer presets
      if (!isMulti) {
        const px = tx(resp.field.peak_location[0]);
        const py = ty(resp.field.peak_location[1]);
        fieldG.appendChild(
          svgEl("circle", {
            cx: px.toFixed(1),
            cy: py.toFixed(1),
            r: 6,
            fill: "none",
            stroke: "#ffa028",
            "stroke-width": 1.5
          })
        );
        const tagText = `J_max (${fmtNum(resp.field.peak_current_density_a_per_unit, 3)} A/u)`;
        const tagW = tagText.length * 6.2 + 10;
        const tagX = px + 10 + tagW > W - 14 ? px - tagW - 10 : px + 10;
        const tagY = py - 20 < 30 ? py + 8 : py - 21;
        fieldG.appendChild(
          svgEl("rect", {
            x: tagX.toFixed(1),
            y: tagY.toFixed(1),
            width: tagW.toFixed(1),
            height: 16,
            fill: "#10141b",
            stroke: "#ffa028",
            "stroke-width": 1
          })
        );
        fieldG.appendChild(
          svgEl(
            "text",
            {
              x: (tagX + 5).toFixed(1),
              y: (tagY + 11.2).toFixed(1),
              fill: "#ffa028",
              "font-family": MONO_FONT,
              "font-size": 9.8,
              "font-weight": 700
            },
            tagText
          )
        );
      }
      svg.appendChild(fieldG);
    }

    // Explicit via cuts
    if (geom.cuts && geom.cuts.length > 0 && viaBoxRect) {
      const cutG = svgEl("g");
      cutScreenBoxes.forEach(({ sx, sy, hw }) => {
        cutG.appendChild(
          svgEl("rect", {
            x: (sx - hw).toFixed(1),
            y: (sy - hw).toFixed(1),
            width: (2 * hw).toFixed(1),
            height: (2 * hw).toFixed(1),
            fill: "#0b0e13",
            stroke: "#ffa028",
            "stroke-width": 1.6
          })
        );
        cutG.appendChild(
          svgEl("line", {
            x1: (sx - hw).toFixed(1),
            y1: (sy - hw).toFixed(1),
            x2: (sx + hw).toFixed(1),
            y2: (sy + hw).toFixed(1),
            stroke: "#3ee0e8",
            "stroke-width": 1.2
          })
        );
        cutG.appendChild(
          svgEl("line", {
            x1: (sx - hw).toFixed(1),
            y1: (sy + hw).toFixed(1),
            x2: (sx + hw).toFixed(1),
            y2: (sy - hw).toFixed(1),
            stroke: "#3ee0e8",
            "stroke-width": 1.2
          })
        );
      });
      cutG.appendChild(
        svgEl("rect", {
          x: viaBoxRect.x.toFixed(1),
          y: viaBoxRect.y.toFixed(1),
          width: viaBoxRect.w.toFixed(1),
          height: viaBoxRect.h,
          fill: "#10141b",
          stroke: "#ffa028",
          "stroke-width": 1
        })
      );
      cutG.appendChild(
        svgEl(
          "text",
          {
            x: viaBoxRect.meanX.toFixed(1),
            y: (viaBoxRect.y + 11.2).toFixed(1),
            fill: "#ffa028",
            "text-anchor": "middle",
            "font-family": MONO_FONT,
            "font-size": 9.6,
            "font-weight": 700
          },
          viaBoxRect.text
        )
      );
      svg.appendChild(cutG);
    }

    // Terminals (edge + rect)
    const termG = svgEl("g");
    geom.layers.forEach((layer, layerIdx) => {
      const pal = layerPalette(layer.name, layerIdx);
      layer.terminals.forEach((term) => {
        let lx = 0;
        let ly = 0;
        if (term.kind === "edge") {
          const x1 = tx(term.start[0]);
          const y1 = ty(term.start[1]);
          const x2 = tx(term.end[0]);
          const y2 = ty(term.end[1]);
          termG.appendChild(
            svgEl("line", {
              x1: x1.toFixed(1),
              y1: y1.toFixed(1),
              x2: x2.toFixed(1),
              y2: y2.toFixed(1),
              stroke: "#c6cdd6",
              "stroke-width": 4.2
            })
          );
          termG.appendChild(
            svgEl("line", {
              x1: x1.toFixed(1),
              y1: y1.toFixed(1),
              x2: x2.toFixed(1),
              y2: y2.toFixed(1),
              stroke: pal.stroke,
              "stroke-width": 2.2
            })
          );
          lx = 0.5 * (x1 + x2);
          ly = 0.5 * (y1 + y2);
        } else {
          const x1 = tx(term.min[0]);
          const y2 = ty(term.min[1]);
          const x2 = tx(term.max[0]);
          const y1 = ty(term.max[1]);
          termG.appendChild(
            svgEl("rect", {
              x: Math.min(x1, x2).toFixed(1),
              y: Math.min(y1, y2).toFixed(1),
              width: Math.max(4, Math.abs(x2 - x1)).toFixed(1),
              height: Math.max(4, Math.abs(y2 - y1)).toFixed(1),
              fill: "rgba(198, 205, 214, 0.22)",
              stroke: "#c6cdd6",
              "stroke-width": 1.6
            })
          );
          lx = 0.5 * (x1 + x2);
          ly = 0.5 * (y1 + y2);
        }

        const labelText = term.name;
        const boxW = Math.max(52, labelText.length * 6.8 + 12);
        let bx = lx - 0.5 * boxW;
        let by = ly - 10;
        if (lx < cx - 0.32 * spanX * scale) {
          bx = Math.max(8, lx - boxW - 7);
        } else if (lx > cx + 0.32 * spanX * scale) {
          bx = Math.min(W - boxW - 8, lx + 7);
        } else if (ly < cy) {
          by = Math.max(24, ly - 23);
        } else {
          by = Math.min(H - 24, ly + 7);
        }

        termG.appendChild(
          svgEl("rect", {
            x: bx.toFixed(1),
            y: by.toFixed(1),
            width: boxW.toFixed(1),
            height: 17,
            fill: "#10141b",
            stroke: pal.stroke,
            "stroke-width": 1
          })
        );
        termG.appendChild(
          svgEl(
            "text",
            {
              x: (bx + 0.5 * boxW).toFixed(1),
              y: (by + 11.5).toFixed(1),
              fill: "#c6cdd6",
              "text-anchor": "middle",
              "font-family": MONO_FONT,
              "font-size": 10,
              "font-weight": 600
            },
            labelText
          )
        );
      });
    });
    svg.appendChild(termG);

    // Top-left legend strip
    const legG = svgEl("g");
    let legX = 12;
    geom.layers.forEach((layer, idx) => {
      const pal = layerPalette(layer.name, idx);
      const txt = `${layer.name} (${layer.sheet_resistance} Ohm/sq)`;
      const w = txt.length * 6.4 + 20;
      legG.appendChild(
        svgEl("rect", {
          x: legX,
          y: 8,
          width: w,
          height: 18,
          fill: "#10141b",
          stroke: "#232a36"
        })
      );
      legG.appendChild(
        svgEl("rect", {
          x: legX + 5,
          y: 13,
          width: 8,
          height: 8,
          fill: pal.stroke
        })
      );
      legG.appendChild(
        svgEl(
          "text",
          {
            x: legX + 17,
            y: 20,
            fill: "#c6cdd6",
            "font-family": MONO_FONT,
            "font-size": 10
          },
          txt
        )
      );
      legX += w + 6;
    });
    svg.appendChild(legG);

    // Scale bar bottom-right
    const barUm = niceStep(spanX * geom.dbu_um * 0.8);
    const barPx = (barUm / geom.dbu_um) * scale;
    if (barPx >= 24 && barPx <= 220) {
      const bx2 = W - 16;
      const bx1 = bx2 - barPx;
      const by = H - 12;
      svg.appendChild(
        svgEl("line", { x1: bx1, y1: by, x2: bx2, y2: by, stroke: "#8d97a5", "stroke-width": 2 })
      );
      svg.appendChild(
        svgEl("line", { x1: bx1, y1: by - 4, x2: bx1, y2: by + 4, stroke: "#8d97a5", "stroke-width": 1.5 })
      );
      svg.appendChild(
        svgEl("line", { x1: bx2, y1: by - 4, x2: bx2, y2: by + 4, stroke: "#8d97a5", "stroke-width": 1.5 })
      );
      svg.appendChild(
        svgEl(
          "text",
          {
            x: 0.5 * (bx1 + bx2),
            y: by - 5,
            fill: "#8d97a5",
            "text-anchor": "middle",
            "font-family": MONO_FONT,
            "font-size": 9.5
          },
          `${barUm} um`
        )
      );
    }
  }

  function renderCapacitanceSvg(resp) {
    const svg = els.svg;
    svg.textContent = "";
    const W = 760;
    const H = 360;
    const splitX = 516;

    els.viewportTitle.textContent = "3D SURFACE-PANEL DISCRETIZATION & Z-STACKUP VIEWPORT";
    els.viewportMeta.textContent = `${resp.panel_count} panels · ${resp.conductors.length} conductors · ${resp.solver_kind}`;

    svg.appendChild(svgEl("rect", { x: 0, y: 0, width: W, height: H, fill: "#0b0e13" }));
    svg.appendChild(
      svgEl("line", { x1: splitX, y1: 0, x2: splitX, y2: H, stroke: "#232a36", "stroke-width": 1 })
    );

    // Left pane: Top-down 3D panel mesh
    const geom = resp.geometry;
    const [minX, minY, maxX, maxY] = geom.bbox_um;
    const spanX = Math.max(maxX - minX, 1);
    const spanY = Math.max(maxY - minY, 1);
    const padL = 36;
    const padR = 28;
    const padT = 38;
    const padB = 34;
    const availW = splitX - padL - padR;
    const availH = H - padT - padB;
    const scale = Math.min(availW / spanX, availH / spanY);
    const midX = 0.5 * (minX + maxX);
    const midY = 0.5 * (minY + maxY);
    const cx = padL + 0.5 * availW;
    const cy = padT + 0.5 * availH;
    const tx = (x) => cx + (x - midX) * scale;
    const ty = (y) => cy - (y - midY) * scale;

    // Grid in left pane
    const gridG = svgEl("g", { stroke: "#161b24", "stroke-width": 1 });
    const stepUm = niceStep(Math.max(spanX, spanY));
    for (
      let gx = Math.floor((minX - stepUm) / stepUm) * stepUm;
      gx <= Math.ceil((maxX + stepUm) / stepUm) * stepUm;
      gx += stepUm
    ) {
      const sx = tx(gx);
      if (sx >= 10 && sx <= splitX - 10) {
        gridG.appendChild(svgEl("line", { x1: sx, y1: 28, x2: sx, y2: H - 20 }));
      }
    }
    for (
      let gy = Math.floor((minY - stepUm) / stepUm) * stepUm;
      gy <= Math.ceil((maxY + stepUm) / stepUm) * stepUm;
      gy += stepUm
    ) {
      const sy = ty(gy);
      if (sy >= 28 && sy <= H - 20) {
        gridG.appendChild(svgEl("line", { x1: 10, y1: sy, x2: splitX - 10, y2: sy }));
      }
    }
    svg.appendChild(gridG);

    svg.appendChild(
      svgEl(
        "text",
        {
          x: 12,
          y: 19,
          fill: "#8d97a5",
          "font-family": MONO_FONT,
          "font-size": 10,
          "font-weight": 700
        },
        `TOP-DOWN PANEL MESH (${resp.surface.toUpperCase()})`
      )
    );

    // Map conductor -> layer palette
    const condLayerMap = {};
    geom.shapes.forEach((sh) => {
      condLayerMap[sh.conductor] = sh.layer;
    });

    let maxCharge = 0;
    for (const p of geom.panels) {
      if (typeof p.charge_density_fc_per_um2 === "number") {
        maxCharge = Math.max(maxCharge, Math.abs(p.charge_density_fc_per_um2));
      }
    }

    // Draw horizontal face panels (bottom first, then midplane/top)
    const facePanels = geom.panels
      .filter((p) => p.surface !== "sidewall")
      .sort((a, b) => a.vertices_um[0][2] - b.vertices_um[0][2]);

    const panelG = svgEl("g");
    for (const p of facePanels) {
      const layerName = condLayerMap[p.conductor] || "";
      const pal = layerPalette(layerName, p.conductor_index);
      const pts = p.vertices_um
        .map((v) => `${tx(v[0]).toFixed(2)},${ty(v[1]).toFixed(2)}`)
        .join(" ");
      let alpha = p.surface === "bottom" ? 0.08 : 0.22;
      if (maxCharge > 0 && typeof p.charge_density_fc_per_um2 === "number") {
        const normQ = Math.min(1, Math.abs(p.charge_density_fc_per_um2) / maxCharge);
        alpha = 0.1 + 0.48 * normQ;
      }
      const rgb = pal.stroke === "#ffa028" ? "255, 160, 40" : "62, 224, 232";
      panelG.appendChild(
        svgEl("polygon", {
          points: pts,
          fill: `rgba(${rgb}, ${alpha.toFixed(2)})`,
          stroke: pal.stroke,
          "stroke-width": p.surface === "bottom" ? 0.5 : 0.95,
          "stroke-opacity": p.surface === "bottom" ? 0.35 : 0.85
        })
      );
    }

    // Highlight vertical sidewall panels as crisp perimeter ticks
    const wallPanels = geom.panels.filter((p) => p.surface === "sidewall");
    for (const p of wallPanels) {
      const layerName = condLayerMap[p.conductor] || "";
      const pal = layerPalette(layerName, p.conductor_index);
      const v0 = p.vertices_um[0];
      const v1 = p.vertices_um[1];
      panelG.appendChild(
        svgEl("line", {
          x1: tx(v0[0]).toFixed(2),
          y1: ty(v0[1]).toFixed(2),
          x2: tx(v1[0]).toFixed(2),
          y2: ty(v1[1]).toFixed(2),
          stroke: pal.stroke,
          "stroke-width": 2.3
        })
      );
    }
    svg.appendChild(panelG);

    // Helper: 2-D ray-casting point-in-ring test in layout um coordinates
    function pointInRing(pt, ring) {
      let inside = false;
      for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
        const xi = ring[i][0], yi = ring[i][1];
        const xj = ring[j][0], yj = ring[j][1];
        const intersect =
          yi > pt[1] !== yj > pt[1] &&
          pt[0] < ((xj - xi) * (pt[1] - yi)) / (yj - yi) + xi;
        if (intersect) inside = !inside;
      }
      return inside;
    }

    function pointOnSolidShape(pt, sh) {
      if (!sh || !pointInRing(pt, sh.outline_um)) return false;
      for (const hole of sh.holes_um || []) {
        if (pointInRing(pt, hole)) return false;
      }
      return true;
    }

    // Anchor each conductor label onto solid metal panels of that conductor
    // (never inside an interior cutout hole, and separated from sibling anchors)
    const condCentroids = {};
    const placedScreenAnchors = [];
    resp.conductors.forEach((cond) => {
      const sh = geom.shapes.find((s) => s.conductor === cond);
      const cPanels = facePanels.filter(
        (p) => p.conductor === cond && p.surface !== "bottom"
      );
      const usePanels = cPanels.length > 0 ? cPanels : facePanels.filter((p) => p.conductor === cond);

      const candidatesUm = [];
      let shMidX = midX;
      let shMidY = midY;
      if (sh && sh.outline_um.length > 0) {
        let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
        for (const pt of sh.outline_um) {
          x0 = Math.min(x0, pt[0]);
          y0 = Math.min(y0, pt[1]);
          x1 = Math.max(x1, pt[0]);
          y1 = Math.max(y1, pt[1]);
        }
        shMidX = 0.5 * (x0 + x1);
        shMidY = 0.5 * (y0 + y1);
        if (pointOnSolidShape([shMidX, shMidY], sh)) {
          candidatesUm.push({ pt: [shMidX, shMidY], bonus: 40 });
        }
        // If shape has holes (e.g. slotted ring), add centers of top/bottom/side solid strips
        for (const hole of sh.holes_um || []) {
          let hx0 = Infinity, hy0 = Infinity, hx1 = -Infinity, hy1 = -Infinity;
          for (const hp of hole) {
            hx0 = Math.min(hx0, hp[0]);
            hy0 = Math.min(hy0, hp[1]);
            hx1 = Math.max(hx1, hp[0]);
            hy1 = Math.max(hy1, hp[1]);
          }
          const topStrip = [shMidX, 0.5 * (hy1 + y1)];
          const botStrip = [shMidX, 0.5 * (y0 + hy0)];
          const leftStrip = [0.5 * (x0 + hx0), shMidY];
          const rightStrip = [0.5 * (hx1 + x1), shMidY];
          if (y1 - hy1 > 0.4 && pointOnSolidShape(topStrip, sh)) {
            candidatesUm.push({ pt: topStrip, bonus: 34 });
          }
          if (hy0 - y0 > 0.4 && pointOnSolidShape(botStrip, sh)) {
            candidatesUm.push({ pt: botStrip, bonus: 30 });
          }
          if (hx0 - x0 > 0.4 && pointOnSolidShape(leftStrip, sh)) {
            candidatesUm.push({ pt: leftStrip, bonus: 14 });
          }
          if (x1 - hx1 > 0.4 && pointOnSolidShape(rightStrip, sh)) {
            candidatesUm.push({ pt: rightStrip, bonus: 14 });
          }
        }
      }

      for (const p of usePanels) {
        let px = 0, py = 0;
        for (const v of p.vertices_um) {
          px += v[0];
          py += v[1];
        }
        const n = Math.max(1, p.vertices_um.length);
        candidatesUm.push({ pt: [px / n, py / n], bonus: 10 });
      }

      let bestScreen = [tx(shMidX), ty(shMidY)];
      let bestScore = -Infinity;
      for (const cand of candidatesUm) {
        const sx = tx(cand.pt[0]);
        const sy = ty(cand.pt[1]);
        let minDist = 140;
        for (const prev of placedScreenAnchors) {
          const d = Math.hypot(sx - prev[0], (sy - prev[1]) * 1.4);
          if (d < minDist) minDist = d;
        }
        const symPenalty = Math.abs(cand.pt[0] - shMidX) * scale * 0.28;
        const collisionPenalty = minDist < 28 ? -240 + minDist * 4 : Math.min(80, minDist * 0.55);
        const score = cand.bonus + collisionPenalty - symPenalty;
        if (score > bestScore) {
          bestScore = score;
          bestScreen = [sx, sy];
        }
      }
      condCentroids[cond] = bestScreen;
      placedScreenAnchors.push(bestScreen);
    });

    // Coupling callout lines between top pairs
    if (resp.coupling_pairs && resp.coupling_pairs.length > 0) {
      const arcG = svgEl("g");
      resp.coupling_pairs.slice(0, 2).forEach((pair) => {
        const a = condCentroids[pair.conductor_a];
        const b = condCentroids[pair.conductor_b];
        if (!a || !b) return;
        const dist = Math.hypot(b[0] - a[0], b[1] - a[1]);
        if (dist < 16) return;
        arcG.appendChild(
          svgEl("line", {
            x1: a[0].toFixed(1),
            y1: a[1].toFixed(1),
            x2: b[0].toFixed(1),
            y2: b[1].toFixed(1),
            stroke: "#ffa028",
            "stroke-width": 1.2,
            "stroke-dasharray": "4 3"
          })
        );
      });
      svg.appendChild(arcG);
    }

    const labelG = svgEl("g");
    resp.conductors.forEach((cond, idx) => {
      const pt = condCentroids[cond];
      if (!pt) return;
      const pal = layerPalette(condLayerMap[cond] || "", idx);
      const text = `${cond} (${condLayerMap[cond] || "C" + idx})`;
      const bw = text.length * 6.3 + 12;
      const bx = Math.max(8, Math.min(splitX - bw - 8, pt[0] - 0.5 * bw));
      const by = Math.max(26, Math.min(H - 24, pt[1] - 9));
      labelG.appendChild(
        svgEl("rect", {
          x: bx.toFixed(1),
          y: by.toFixed(1),
          width: bw.toFixed(1),
          height: 17,
          fill: "#0b0e13",
          "fill-opacity": "0.94",
          stroke: pal.stroke,
          "stroke-width": 1.1
        })
      );
      labelG.appendChild(
        svgEl(
          "text",
          {
            x: (bx + 0.5 * bw).toFixed(1),
            y: (by + 11.5).toFixed(1),
            fill: "#c6cdd6",
            "text-anchor": "middle",
            "font-family": MONO_FONT,
            "font-size": 9.8,
            "font-weight": 600,
            "paint-order": "stroke",
            stroke: "#0b0e13",
            "stroke-width": 3,
            "stroke-linejoin": "round"
          },
          text
        )
      );
    });
    svg.appendChild(labelG);

    // Right pane: Z-Stackup cross-section
    const sx0 = splitX + 16;
    const sw = W - sx0 - 16;
    const boxX = sx0 + 36;
    const boxW = sw - 42;
    const boxRight = boxX + boxW;
    svg.appendChild(
      svgEl(
        "text",
        {
          x: sx0,
          y: 19,
          fill: "#8d97a5",
          "font-family": MONO_FONT,
          "font-size": 10,
          "font-weight": 700
        },
        "Z-STACKUP (CROSS-SECTION)"
      )
    );

    const zMin = Math.min(0, geom.z_range_um[0]);
    const zMax = Math.max(geom.z_range_um[1] * 1.15, zMin + 0.5);
    const zTopY = 44;
    const zBotY = H - 36;
    const zToY = (z) => zBotY - ((z - zMin) / (zMax - zMin)) * (zBotY - zTopY);

    const stackG = svgEl("g");
    const zTickCandidates = [];
    if (geom.dielectrics.length === 0) {
      stackG.appendChild(
        svgEl("rect", {
          x: boxX,
          y: zTopY,
          width: boxW,
          height: zBotY - zTopY,
          fill: "#10141b",
          stroke: "#232a36"
        })
      );
      stackG.appendChild(
        svgEl(
          "text",
          {
            x: boxX + 8,
            y: zTopY + 15,
            fill: "#8d97a5",
            "font-family": MONO_FONT,
            "font-size": 9.2
          },
          "Homogeneous medium"
        )
      );
      if (typeof geom.ground_z_um === "number") {
        zTickCandidates.push(geom.ground_z_um);
      } else {
        zTickCandidates.push(zMin);
      }
      geom.conductor_layers.forEach((cl) => {
        zTickCandidates.push(cl.z_bottom_um, cl.z_top_um);
      });
      zTickCandidates.push(Number(zMax.toFixed(1)));
    } else {
      geom.dielectrics.forEach((d) => {
        const y1 = zToY(d.z_top_um);
        const y2 = zToY(d.z_bottom_um);
        const lossy = d.conductivity_s_per_m > 0;
        stackG.appendChild(
          svgEl("rect", {
            x: boxX,
            y: y1.toFixed(1),
            width: boxW,
            height: Math.max(2, y2 - y1).toFixed(1),
            fill: lossy ? "rgba(255, 160, 40, 0.11)" : "rgba(62, 224, 232, 0.07)",
            stroke: "#232a36"
          })
        );
        // Left-aligned dielectric labels inside left column of stackup box
        const slabH = y2 - y1;
        if (lossy && slabH >= 32) {
          const ym = 0.5 * (y1 + y2);
          stackG.appendChild(
            svgEl(
              "text",
              {
                x: boxX + 6,
                y: (ym - 3).toFixed(1),
                fill: "#ffa028",
                "font-family": MONO_FONT,
                "font-size": 9.1
              },
              `er=${d.epsilon_r}`
            )
          );
          stackG.appendChild(
            svgEl(
              "text",
              {
                x: boxX + 6,
                y: (ym + 9).toFixed(1),
                fill: "#ffa028",
                "font-family": MONO_FONT,
                "font-size": 8.9
              },
              `sigma=${fmtNum(d.conductivity_s_per_m, 3)} S/m`
            )
          );
        } else if (slabH >= 14) {
          const label = lossy
            ? `er=${d.epsilon_r} (${fmtNum(d.conductivity_s_per_m, 3)} S/m)`
            : `er=${d.epsilon_r}`;
          stackG.appendChild(
            svgEl(
              "text",
              {
                x: boxX + 6,
                y: (0.5 * (y1 + y2) + 3).toFixed(1),
                fill: lossy ? "#ffa028" : "#8d97a5",
                "font-family": MONO_FONT,
                "font-size": 9.1
              },
              label
            )
          );
        }
        zTickCandidates.push(d.z_bottom_um, d.z_top_um);
      });
    }

    // Left Z-axis elevation ticks (deduplicated & collision-filtered, rendered for all media)
    const uniqueZ = Array.from(new Set(zTickCandidates.map((z) => Number(z.toFixed(2))))).sort(
      (a, b) => a - b
    );
    const placedTickYs = [];
    uniqueZ.forEach((zv) => {
      const tyTick = zToY(zv);
      if (tyTick < zTopY - 2 || tyTick > zBotY + 2) return;
      if (placedTickYs.some((py) => Math.abs(py - tyTick) < 11)) return;
      placedTickYs.push(tyTick);
      stackG.appendChild(
        svgEl("line", {
          x1: boxX - 3,
          y1: tyTick.toFixed(1),
          x2: boxX,
          y2: tyTick.toFixed(1),
          stroke: "#8d97a5",
          "stroke-width": 1
        })
      );
      stackG.appendChild(
        svgEl(
          "text",
          {
            x: boxX - 5,
            y: (tyTick + 3).toFixed(1),
            fill: "#8d97a5",
            "text-anchor": "end",
            "font-family": MONO_FONT,
            "font-size": 8.8
          },
          zv.toFixed(1)
        )
      );
    });

    // Ground plane bar if grounded
    if (typeof geom.ground_z_um === "number") {
      const gy = zToY(geom.ground_z_um);
      stackG.appendChild(
        svgEl("line", {
          x1: boxX - 4,
          y1: gy.toFixed(1),
          x2: boxRight + 2,
          y2: gy.toFixed(1),
          stroke: "#3ee0e8",
          "stroke-width": 2.2
        })
      );
      stackG.appendChild(
        svgEl(
          "text",
          {
            x: boxX + 2,
            y: (gy + 14).toFixed(1),
            fill: "#3ee0e8",
            "font-family": MONO_FONT,
            "font-size": 9.2,
            "font-weight": 700
          },
          `GND PLANE (z = ${geom.ground_z_um.toFixed(1)} um)`
        )
      );
    }

    // Conductor elevation bars & pill-haloed labels in right lane of stackup box
    const nCondLayers = geom.conductor_layers.length;
    geom.conductor_layers.forEach((cl, idx) => {
      const pal = layerPalette(cl.name, idx);
      const yTop = zToY(cl.z_top_um);
      const yBot = zToY(cl.z_bottom_um);
      const barH = Math.max(5, yBot - yTop);
      const barW = nCondLayers <= 1 ? 54 : 44;
      const rightLaneStart = boxX + 56;
      const rightLaneW = Math.max(barW, boxRight - 8 - rightLaneStart);
      const bx =
        nCondLayers <= 1
          ? boxRight - barW - 16
          : rightLaneStart +
            (idx / Math.max(1, nCondLayers - 1)) * Math.max(0, rightLaneW - barW);
      stackG.appendChild(
        svgEl("rect", {
          x: bx.toFixed(1),
          y: yTop.toFixed(1),
          width: barW,
          height: barH.toFixed(1),
          fill: pal.stroke,
          "fill-opacity": 0.85,
          stroke: "#c6cdd6",
          "stroke-width": 0.8
        })
      );
      const clText = `${cl.name} (${cl.z_bottom_um.toFixed(1)}-${cl.z_top_um.toFixed(1)})`;
      const pillW = clText.length * 5.9 + 8;
      const cxLabel = Math.min(
        boxRight - 3 - 0.5 * pillW,
        Math.max(boxX + 46 + 0.5 * pillW, bx + 0.5 * barW)
      );
      const pillY = Math.max(zTopY + 2, yTop - 16);
      stackG.appendChild(
        svgEl("rect", {
          x: (cxLabel - 0.5 * pillW).toFixed(1),
          y: pillY.toFixed(1),
          width: pillW.toFixed(1),
          height: 13.5,
          fill: "#0b0e13",
          "fill-opacity": "0.92",
          stroke: "#232a36",
          "stroke-width": 0.8
        })
      );
      stackG.appendChild(
        svgEl(
          "text",
          {
            x: cxLabel.toFixed(1),
            y: (pillY + 9.8).toFixed(1),
            fill: pal.stroke,
            "text-anchor": "middle",
            "font-family": MONO_FONT,
            "font-size": 9.1,
            "font-weight": 700
          },
          clText
        )
      );
    });

    svg.appendChild(stackG);
  }

  function renderMatrixTabs(tabs) {
    els.matrixTabs.textContent = "";
    if (!tabs.some((t) => t.id === state.matrixView)) {
      state.matrixView = tabs[0].id;
    }
    for (const t of tabs) {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "sub-tab" + (t.id === state.matrixView ? " active" : "");
      btn.textContent = t.label;
      btn.addEventListener("click", () => {
        state.matrixView = t.id;
        if (state.lastResponse) {
          if (state.lastResponse.mode === "resistance") {
            renderResistanceMatrices(state.lastResponse);
          } else {
            renderCapacitanceMatrices(state.lastResponse);
          }
        }
      });
      els.matrixTabs.appendChild(btn);
    }
  }

  function buildSquareTable(labels, matrix, unitSuffix, digits) {
    const table = document.createElement("table");
    table.className = "data-table";
    const thead = document.createElement("thead");
    const trHead = document.createElement("tr");
    const corner = document.createElement("th");
    corner.className = "row-hdr";
    corner.textContent = unitSuffix;
    trHead.appendChild(corner);
    for (const name of labels) {
      const th = document.createElement("th");
      th.textContent = name;
      trHead.appendChild(th);
    }
    thead.appendChild(trHead);
    table.appendChild(thead);

    const tbody = document.createElement("tbody");
    matrix.forEach((row, r) => {
      const tr = document.createElement("tr");
      const rh = document.createElement("td");
      rh.className = "row-hdr";
      rh.textContent = labels[r];
      tr.appendChild(rh);
      row.forEach((val, c) => {
        const td = document.createElement("td");
        if (r === c) td.className = "diag-cell";
        td.textContent = fmtNum(val, digits);
        tr.appendChild(td);
      });
      tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    return table;
  }

  function renderResistanceMatrices(resp) {
    els.matrixPanelTitle.textContent = "EXTRACTED TERMINAL MATRICES";
    renderMatrixTabs([
      { id: "primary", label: "R_eff (Ohm)" },
      { id: "conductance", label: "G Nodal (S)" },
      { id: "branches", label: `SPICE Branches (${resp.branches.length})` }
    ]);

    els.matrixTableWrap.textContent = "";
    if (state.matrixView === "primary") {
      els.matrixTableWrap.appendChild(
        buildSquareTable(resp.terminals, resp.effective_resistance_ohm, "R_eff [Ohm]", 5)
      );
    } else if (state.matrixView === "conductance") {
      els.matrixTableWrap.appendChild(
        buildSquareTable(resp.terminals, resp.conductance_s, "G [S]", 4)
      );
    } else {
      const table = document.createElement("table");
      table.className = "data-table";
      const thead = document.createElement("thead");
      const trh = document.createElement("tr");
      ["Card", "Port A", "Port B", "R [Ohm]", "G [S]"].forEach((h, i) => {
        const th = document.createElement("th");
        if (i === 0) th.className = "row-hdr";
        th.textContent = h;
        trh.appendChild(th);
      });
      thead.appendChild(trh);
      table.appendChild(thead);
      const tbody = document.createElement("tbody");
      resp.branches.forEach((b) => {
        const tr = document.createElement("tr");
        const vals = [
          b.name,
          b.terminal_a,
          b.terminal_b,
          fmtNum(b.resistance_ohm, 5),
          fmtNum(b.conductance_s, 4)
        ];
        vals.forEach((v, i) => {
          const td = document.createElement("td");
          if (i === 0) td.className = "row-hdr";
          if (i === 3) td.className = "diag-cell";
          td.textContent = v;
          tr.appendChild(td);
        });
        tbody.appendChild(tr);
      });
      table.appendChild(tbody);
      els.matrixTableWrap.appendChild(table);
    }
  }

  function renderCapacitanceMatrices(resp) {
    els.matrixPanelTitle.textContent =
      resp.solver_kind === "lossy_substrate_admittance"
        ? `SUBSTRATE ADMITTANCE @ ${fmtFreq(resp.frequency_hz)}`
        : "MAXWELL CAPACITANCE & COUPLING";

    const tabs = [{ id: "primary", label: "C Matrix (fF)" }];
    if (resp.conductance_us) {
      tabs.push({ id: "conductance", label: "G Matrix (uS)" });
    }
    tabs.push({ id: "shunts", label: "Coupling & Ground" });
    renderMatrixTabs(tabs);

    els.matrixTableWrap.textContent = "";
    if (state.matrixView === "primary") {
      els.matrixTableWrap.appendChild(
        buildSquareTable(resp.conductors, resp.capacitance_ff, "C [fF]", 4)
      );
    } else if (state.matrixView === "conductance" && resp.conductance_us) {
      els.matrixTableWrap.appendChild(
        buildSquareTable(resp.conductors, resp.conductance_us, "G [uS]", 4)
      );
    } else {
      const table = document.createElement("table");
      table.className = "data-table";
      const thead = document.createElement("thead");
      const trh = document.createElement("tr");
      const headers = resp.conductance_us
        ? ["Conductor", "C_self [fF]", "C_gnd [fF]", "G_gnd [uS]", "R_gnd [Ohm]", "Q"]
        : ["Conductor", "C_self [fF]", "C_gnd [fF]", "Peak Coupling"];
      headers.forEach((h, i) => {
        const th = document.createElement("th");
        if (i === 0) th.className = "row-hdr";
        th.textContent = h;
        trh.appendChild(th);
      });
      thead.appendChild(trh);
      table.appendChild(thead);

      const tbody = document.createElement("tbody");
      resp.shunt_to_ground.forEach((sh) => {
        const tr = document.createElement("tr");
        let rowVals;
        if (resp.conductance_us) {
          rowVals = [
            sh.conductor,
            fmtNum(sh.self_capacitance_ff, 4),
            fmtNum(sh.ground_capacitance_ff, 4),
            fmtNum(sh.ground_conductance_us, 4),
            fmtNum(sh.ground_resistance_ohm, 4),
            fmtNum(sh.quality_factor_q, 3)
          ];
        } else {
          let bestRatio = 0;
          resp.coupling_pairs.forEach((p) => {
            if (p.conductor_a === sh.conductor) bestRatio = Math.max(bestRatio, p.coupling_ratio_a);
            if (p.conductor_b === sh.conductor) bestRatio = Math.max(bestRatio, p.coupling_ratio_b);
          });
          rowVals = [
            sh.conductor,
            fmtNum(sh.self_capacitance_ff, 4),
            fmtNum(sh.ground_capacitance_ff, 4),
            `${(bestRatio * 100).toFixed(1)}%`
          ];
        }
        rowVals.forEach((v, i) => {
          const td = document.createElement("td");
          if (i === 0) td.className = "row-hdr";
          if (i === 1) td.className = "diag-cell";
          td.textContent = v;
          tr.appendChild(td);
        });
        tbody.appendChild(tr);
      });
      table.appendChild(tbody);
      els.matrixTableWrap.appendChild(table);
    }
  }

  function appendMetricItem(parent, label, valueText) {
    const span = document.createElement("span");
    span.textContent = label + " ";
    const strong = document.createElement("strong");
    strong.textContent = valueText;
    span.appendChild(strong);
    parent.appendChild(span);
  }

  function renderResistanceInvariants(resp) {
    const inv = resp.invariants;
    els.invariantBadge.textContent = inv.conductance_laplacian_ok
      ? "VERIFIED · pex::verify::conductance"
      : "INVARIANT ALERT";
    els.invariantBadge.classList.toggle("fail", !inv.conductance_laplacian_ok);

    els.invariantMetrics.textContent = "";
    appendMetricItem(
      els.invariantMetrics,
      "Reciprocity |G_ij-G_ji|:",
      `${inv.reciprocity_max_delta_s.toExponential(1)} S`
    );
    appendMetricItem(
      els.invariantMetrics,
      "KCL Row-Sum:",
      `${inv.max_row_sum_abs_s.toExponential(1)} S`
    );
    appendMetricItem(
      els.invariantMetrics,
      "Min Branch -G_ij:",
      `${fmtNum(inv.min_branch_conductance_s, 3)} S`
    );
  }

  function renderCapacitanceInvariants(resp) {
    const inv = resp.invariants;
    els.invariantBadge.textContent = inv.maxwell_verified
      ? "VERIFIED · pex::verify::capacitance"
      : "INVARIANT NOTE";
    els.invariantBadge.classList.toggle("fail", !inv.maxwell_verified);

    els.invariantMetrics.textContent = "";
    appendMetricItem(
      els.invariantMetrics,
      "Reciprocity |C_ij-C_ji|:",
      `${inv.reciprocity_max_delta_ff.toExponential(1)} fF`
    );
    appendMetricItem(
      els.invariantMetrics,
      "Min Ground Row-Sum:",
      `${fmtNum(inv.min_ground_capacitance_ff, 4)} fF`
    );
    appendMetricItem(
      els.invariantMetrics,
      "Min Mutual -C_ij:",
      `${fmtNum(inv.min_mutual_capacitance_ff, 4)} fF`
    );
  }

  // Wire UI event listeners
  els.modeTabs.forEach((tab) => {
    tab.addEventListener("click", () => {
      const nextMode = tab.getAttribute("data-mode");
      if (nextMode && nextMode !== state.mode) {
        const first = PRESETS[nextMode][0];
        selectPreset(nextMode, first.id);
      }
    });
  });

  els.btnSolve.addEventListener("click", () => {
    triggerSolve();
  });

  els.btnReset.addEventListener("click", () => {
    selectPreset(state.mode, state.presetId);
  });

  els.editor.addEventListener("keydown", (ev) => {
    if ((ev.metaKey || ev.ctrlKey) && ev.key === "Enter") {
      ev.preventDefault();
      triggerSolve();
    }
  });

  els.freqChipBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      const freq = Number(btn.getAttribute("data-freq"));
      if (!Number.isFinite(freq)) return;
      try {
        const obj = JSON.parse(els.editor.value);
        obj.frequency_hz = freq;
        els.editor.value = JSON.stringify(obj, null, 2);
        triggerSolve();
      } catch (_) {
        // Let Solve surface syntax errors if user JSON is malformed
        triggerSolve();
      }
    });
  });

  els.outputTabs.forEach((tab) => {
    tab.addEventListener("click", () => {
      const view = tab.getAttribute("data-out");
      if (!view) return;
      state.outputView = view;
      els.outputTabs.forEach((t) => t.classList.toggle("active", t === tab));
      renderCodeOutput();
    });
  });

  els.btnCopy.addEventListener("click", async () => {
    const text = els.codeOutput.textContent || "";
    try {
      await navigator.clipboard.writeText(text);
      els.btnCopy.textContent = "COPIED";
      setTimeout(() => {
        els.btnCopy.textContent = "Copy Output";
      }, 1200);
    } catch (_) {
      els.btnCopy.textContent = "COPY FAILED";
      setTimeout(() => {
        els.btnCopy.textContent = "Copy Output";
      }, 1200);
    }
  });

  // Optional deep-link query support: ?mode=capacitance&preset=lossy-si-diffpair
  try {
    const params = new URLSearchParams(window.location.search);
    const qPreset = params.get("preset");
    const qMode = params.get("mode");
    if (qMode && PRESETS[qMode]) {
      state.mode = qMode;
      state.presetId = PRESETS[qMode][0].id;
    }
    if (qPreset) {
      for (const m of Object.keys(PRESETS)) {
        if (PRESETS[m].some((p) => p.id === qPreset)) {
          state.mode = m;
          state.presetId = qPreset;
          break;
        }
      }
    }
  } catch (_) {
    // Ignore malformed query parameters
  }

  // Boot worker and run initial preset solve
  worker.postMessage({ id: 0, type: "init", wasmUrl });
  selectPreset(state.mode, state.presetId);
})();
