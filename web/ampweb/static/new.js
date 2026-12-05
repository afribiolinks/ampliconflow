/* ampliconflow web — new-analysis form. No framework, no innerHTML with user data. */
(function () {
  "use strict";
  const cfg = JSON.parse(document.getElementById("config").textContent);
  const JOB = cfg.job;
  const API = "/api/jobs/" + encodeURIComponent(JOB);
  const NAME_RE = /^[A-Za-z0-9][A-Za-z0-9._-]{0,200}\.(fastq|fq)(\.gz)?$/;
  const $ = (id) => document.getElementById(id);

  const uploads = new Map();      // name -> {size, loaded, state: queued|uploading|done|error, msg}
  const edits = new Map();        // detected sample name -> {name, type, group}
  let samples = [];               // [{name, r1, r2}] from the server
  let warnings = [];
  let queue = [];
  let active = 0;
  const MAX_PARALLEL = 3;

  function el(tag, attrs, ...children) {
    const e = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (k === "class") e.className = v;
      else if (k === "text") e.textContent = v;
      else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
      else if (v === true) e.setAttribute(k, "");
      else if (v !== false && v != null) e.setAttribute(k, v);
    }
    for (const c of children) if (c != null) e.append(c);
    return e;
  }
  const fmtSize = (b) => b >= 1e9 ? (b / 1e9).toFixed(2) + " GB" : b >= 1e6 ? (b / 1e6).toFixed(1) + " MB" : Math.max(1, Math.round(b / 1e3)) + " kB";
  const platform = () => document.querySelector("input[name=platform]:checked").value;
  const primerMode = () => document.querySelector("input[name=primer_mode]:checked").value;

  // ---- step 1: reference → primer presets ----------------------------------
  function refreshPresets() {
    const opt = $("reference").selectedOptions[0];
    const marker = opt ? opt.dataset.marker : "";
    const sel = $("primer_set");
    const prev = sel.value;
    sel.replaceChildren();
    const lr = platform() !== "illumina";
    const list = cfg.presets.filter((p) => p.primer_set !== "no_primers" && (p.marker.toUpperCase() === marker || p.marker === "any"));
    list.sort((a, b) => {
      const fa = Number(a.amplicon_max) >= 1000, fb = Number(b.amplicon_max) >= 1000;
      return (fb === lr) - (fa === lr);       // full-length primers first for long reads
    });
    for (const p of list) {
      sel.append(el("option", { value: p.primer_set, text: p.primer_set.replace(/_/g, " ") + " — " + p.forward + " / " + p.reverse }));
    }
    if (!list.length) sel.append(el("option", { value: "", text: "No preset for this database — use 'Other primers'" }));
    if ([...sel.options].some((o) => o.value === prev)) sel.value = prev;
    showPresetHint();
  }
  function showPresetHint() {
    const p = cfg.presets.find((x) => x.primer_set === $("primer_set").value);
    $("preset-hint").textContent = p ? (p.notes || "") + (p.amplicon_min && p.amplicon_max !== "0" ? " (amplicon " + p.amplicon_min + "–" + p.amplicon_max + " bp)" : "") : "";
  }
  function refreshPrimerMode() {
    $("preset-box").hidden = primerMode() !== "preset";
    $("custom-box").hidden = primerMode() !== "custom";
  }
  function refreshAdvanced() {
    const ill = platform() === "illumina";
    $("adv-illumina").hidden = !ill;
    $("adv-longread").hidden = ill;
  }

  // ---- step 2: uploads -------------------------------------------------------
  function addFiles(fileList) {
    showError("");
    for (const f of fileList) {
      const existing = uploads.get(f.name);
      if (existing && (existing.state === "uploading" || existing.state === "queued")) continue;
      if (!NAME_RE.test(f.name)) {
        uploads.set(f.name, { size: f.size, loaded: 0, state: "error", msg: "Not accepted: must be .fastq(.gz)/.fq(.gz); use only letters, digits, '.', '_' and '-' in the name." });
      } else if (f.size > cfg.maxFileBytes) {
        uploads.set(f.name, { size: f.size, loaded: 0, state: "error", msg: "Larger than the per-file limit." });
      } else if (f.size === 0) {
        uploads.set(f.name, { size: 0, loaded: 0, state: "error", msg: "The file is empty." });
      } else {
        uploads.set(f.name, { size: f.size, loaded: 0, state: "queued", file: f });
        queue.push(f.name);
      }
    }
    renderUploads();
    pump();
  }

  function pump() {
    while (active < MAX_PARALLEL && queue.length) {
      const name = queue.shift();
      const u = uploads.get(name);
      if (!u || u.state !== "queued") continue;
      active++;
      u.state = "uploading";
      const xhr = new XMLHttpRequest();
      u.xhr = xhr;
      xhr.open("PUT", API + "/files/" + encodeURIComponent(name));
      xhr.upload.onprogress = (e) => { u.loaded = e.loaded; renderUploadRow(name); };
      xhr.onload = () => {
        if (xhr.status >= 200 && xhr.status < 300) { u.state = "done"; u.loaded = u.size; u.msg = ""; }
        else { u.state = "error"; u.msg = errorText(xhr); }
        finish();
      };
      xhr.onerror = () => { u.state = "error"; u.msg = "Network error — check your connection and try again."; finish(); };
      xhr.onabort = () => { finish(); };
      function finish() { active--; delete u.xhr; delete u.file; renderUploads(); pump(); refreshSamples(); }
      xhr.send(u.file);
      renderUploadRow(name);
    }
  }

  function errorText(xhr) {
    try { return JSON.parse(xhr.responseText).error || "Upload failed."; } catch (e) { return "Upload failed (" + xhr.status + ")."; }
  }

  function removeFile(name) {
    showError("");
    const u = uploads.get(name);
    if (!u) return;
    if (u.xhr) u.xhr.abort();
    queue = queue.filter((n) => n !== name);
    uploads.delete(name);
    renderUploads();
    if (u.state === "done") fetch(API + "/files/" + encodeURIComponent(name), { method: "DELETE" }).then(refreshSamples);
  }

  function renderUploadRow(name) {
    const row = document.querySelector('#uploads li[data-name="' + CSS.escape(name) + '"]');
    const u = uploads.get(name);
    if (!row || !u) return;
    const pct = u.size ? Math.round((100 * u.loaded) / u.size) : 0;
    row.querySelector("progress").value = pct;
    row.querySelector(".state").textContent = u.state === "uploading" ? pct + "%" : u.state === "queued" ? "waiting" : u.state === "done" ? "uploaded" : "";
  }

  function renderUploads() {
    const ul = $("uploads");
    ul.replaceChildren();
    for (const [name, u] of [...uploads.entries()].sort((a, b) => a[0].localeCompare(b[0]))) {
      const li = el("li", { class: "upload " + u.state, "data-name": name },
        el("span", { class: "fname", text: name }),
        el("span", { class: "fsize", text: fmtSize(u.size) }),
        el("progress", { max: "100", value: String(u.state === "done" ? 100 : 0) }),
        el("span", { class: "state" }),
        el("button", { type: "button", class: "btn small ghost", "aria-label": "Remove " + name, text: "Remove", onclick: () => removeFile(name) }));
      if (u.msg) li.append(el("span", { class: "msg", text: u.msg }));
      ul.append(li);
      renderUploadRow(name);
    }
    updateSubmit();
  }

  async function loadExisting() {
    const r = await fetch(API + "/files?platform=" + platform());
    if (!r.ok) return;
    const data = await r.json();
    for (const f of data.files) if (!uploads.has(f.name)) uploads.set(f.name, { size: f.size, loaded: f.size, state: "done" });
    renderUploads();
    applySamples(data);
  }

  // ---- step 3: samples ----------------------------------------------------------
  async function refreshSamples() {
    const r = await fetch(API + "/files?platform=" + platform());
    if (r.ok) applySamples(await r.json());
  }

  function applySamples(data) {
    samples = data.samples;
    warnings = data.warnings;
    // forget edits for samples that no longer exist
    for (const k of [...edits.keys()]) if (!samples.some((s) => s.name === k)) edits.delete(k);
    renderSamples();
  }

  function edit(key) {
    if (!edits.has(key)) edits.set(key, { name: key, type: "sample", group: "" });
    return edits.get(key);
  }

  function renderSamples() {
    const w = $("warnings");
    w.replaceChildren(...warnings.map((t) => el("p", { class: "warning", text: t })));
    const tb = document.querySelector("#sample-table tbody");
    tb.replaceChildren();
    if (!samples.length) {
      tb.append(el("tr", { class: "empty" }, el("td", { colspan: "4", text: "Upload files to see your samples here." })));
    }
    for (const s of samples) {
      const e = edit(s.name);
      const files = [...s.r1, ...s.r2];
      const nameInput = el("input", { value: e.name, "aria-label": "Sample name", maxlength: "64", spellcheck: "false",
        oninput: (ev) => { e.name = ev.target.value.trim(); updateSubmit(); } });
      const typeSel = el("select", { "aria-label": "Sample type", onchange: (ev) => { e.type = ev.target.value; updateCompare(); } },
        el("option", { value: "sample", text: "Sample" }),
        el("option", { value: "negative", text: "Negative control (blank)" }),
        el("option", { value: "positive", text: "Positive control (mock)" }));
      typeSel.value = e.type;
      const groupInput = el("input", { value: e.group, "aria-label": "Group", maxlength: "40", placeholder: "—",
        list: "group-options", oninput: (ev) => { e.group = ev.target.value.trim(); updateCompare(); } });
      const fileCell = el("td", { class: "files" });
      for (const f of files) fileCell.append(el("div", { text: f }));
      tb.append(el("tr", {}, el("td", {}, nameInput), fileCell, el("td", {}, typeSel), el("td", {}, groupInput)));
    }
    let dl = $("group-options");
    if (!dl) { dl = el("datalist", { id: "group-options" }); document.body.append(dl); }
    dl.replaceChildren(...[...new Set([...edits.values()].map((e) => e.group).filter(Boolean))].map((g) => el("option", { value: g })));
    updateCompare();
    updateSubmit();
  }

  function updateCompare() {
    const counts = {};
    for (const s of samples) {
      const e = edit(s.name);
      if (e.type === "sample" && e.group) counts[e.group] = (counts[e.group] || 0) + 1;
    }
    const ok = Object.values(counts).filter((n) => n >= 2).length >= 2;
    const cb = $("compare_groups");
    cb.disabled = !ok;
    if (!ok) cb.checked = false;
    $("compare-hint").textContent = ok ? "Groups: " + Object.keys(counts).join(", ") + "."
      : "Needs at least two groups with two or more samples each.";
  }

  function busy() { return [...uploads.values()].some((u) => u.state === "uploading" || u.state === "queued"); }

  function updateSubmit() {
    const btn = $("submit");
    btn.disabled = busy() || !samples.length;
    btn.textContent = busy() ? "Waiting for uploads to finish…" : "Start analysis";
  }

  // ---- example data -------------------------------------------------------------
  async function useExample() {
    showError("");
    const btn = $("example");
    btn.disabled = true;
    btn.textContent = "Loading…";
    const r = await fetch(API + "/example", { method: "POST" });
    btn.textContent = "Use example data";
    btn.disabled = false;
    if (!r.ok) { showError(errorText({ responseText: await r.text(), status: r.status })); return; }
    const ex = await r.json();
    document.querySelector("input[name=platform][value=" + ex.platform + "]").checked = true;
    $("reference").value = ex.reference;
    document.querySelector("input[name=primer_mode][value=" + ex.primer_mode + "]").checked = true;
    $("primer_f").value = ex.primer_f || "";
    $("primer_r").value = ex.primer_r || "";
    $("title").value = ex.title || "";
    refreshPresets(); refreshPrimerMode(); refreshAdvanced();
    await loadExisting();
    for (const [k, t] of Object.entries(ex.types || {})) edit(k).type = t;
    for (const [k, g] of Object.entries(ex.groups || {})) edit(k).group = g;
    renderSamples();
  }

  // ---- submit ---------------------------------------------------------------------
  function showError(msg) {
    const p = $("submit-error");
    p.textContent = msg;
    p.hidden = !msg;
    if (msg) p.scrollIntoView({ behavior: "smooth", block: "center" });
  }

  async function submit(ev) {
    ev.preventDefault();
    showError("");
    if (busy()) return;
    const failed = [...uploads.entries()].filter(([, u]) => u.state === "error");
    if (failed.length) { showError("Some files were not uploaded. Remove them from the list (or upload them again) before starting."); return; }
    const payload = {
      platform: platform(),
      reference: $("reference").value,
      primer_mode: primerMode(),
      primer_set: $("primer_set").value,
      primer_f: $("primer_f").value,
      primer_r: $("primer_r").value,
      samples: samples.map((s) => { const e = edit(s.name); return { name: e.name, r1: s.r1, r2: s.r2, type: e.type, group: e.group }; }),
      compare_groups: $("compare_groups").checked,
      remove_contaminants: $("remove_contaminants").checked,
      exclude_controls: $("exclude_controls").checked,
      retention_days: Number($("retention").value),
      title: $("title").value,
      advanced: { trunc_len_f: $("trunc_len_f").value || 0, trunc_len_r: $("trunc_len_r").value || 0 },
    };
    const btn = $("submit");
    btn.disabled = true;
    btn.textContent = "Starting…";
    try {
      const r = await fetch(API + "/submit", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(payload) });
      const data = await r.json().catch(() => ({}));
      if (!r.ok) { showError(data.error || "Something went wrong (" + r.status + ")."); updateSubmit(); return; }
      window.removeEventListener("beforeunload", guard);
      location.href = data.url;
    } catch (e) {
      showError("Network error — please try again.");
      updateSubmit();
    }
  }

  function guard(e) { if (busy()) { e.preventDefault(); e.returnValue = ""; } }

  // ---- wiring -----------------------------------------------------------------------
  document.querySelectorAll("input[name=platform]").forEach((r) => r.addEventListener("change", () => { refreshPresets(); refreshAdvanced(); refreshSamples(); }));
  document.querySelectorAll("input[name=primer_mode]").forEach((r) => r.addEventListener("change", refreshPrimerMode));
  $("reference").addEventListener("change", refreshPresets);
  $("primer_set").addEventListener("change", showPresetHint);
  $("fileinput").addEventListener("change", (e) => { addFiles(e.target.files); e.target.value = ""; });
  const dz = $("dropzone");
  ["dragenter", "dragover"].forEach((t) => dz.addEventListener(t, (e) => { e.preventDefault(); dz.classList.add("over"); }));
  ["dragleave", "drop"].forEach((t) => dz.addEventListener(t, (e) => { e.preventDefault(); dz.classList.remove("over"); }));
  dz.addEventListener("drop", (e) => addFiles(e.dataTransfer.files));
  if ($("example")) $("example").addEventListener("click", useExample);
  $("wizard").addEventListener("submit", submit);
  window.addEventListener("beforeunload", guard);

  refreshPresets(); refreshPrimerMode(); refreshAdvanced();
  loadExisting();
})();
