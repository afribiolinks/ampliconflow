/* ampliconflow web — job page: live progress, copy link, cancel, delete. */
(function () {
  "use strict";
  const root = document.getElementById("job");
  const JOB = root.dataset.job;
  const API = "/api/jobs/" + encodeURIComponent(JOB);
  const $ = (id) => document.getElementById(id);
  let lastStatus = root.dataset.status;

  $("joblink").value = location.origin + "/jobs/" + JOB;
  $("copy").addEventListener("click", async () => {
    try { await navigator.clipboard.writeText($("joblink").value); }
    catch (e) { $("joblink").select(); document.execCommand("copy"); }
    $("copy").textContent = "Copied";
    setTimeout(() => { $("copy").textContent = "Copy link"; }, 2000);
  });

  const fmtDate = (t) => new Date(t * 1000).toLocaleString(undefined, { weekday: "short", day: "numeric", month: "short", hour: "2-digit", minute: "2-digit" });
  function fmtDuration(sec) {
    sec = Math.max(0, Math.round(sec));
    const h = Math.floor(sec / 3600), m = Math.floor((sec % 3600) / 60), s = sec % 60;
    return h ? h + " h " + m + " min" : m ? m + " min " + s + " s" : s + " s";
  }

  const ICON = { done: "✓", running: "", failed: "!", pending: "", skipped: "–", stopped: "–" };
  const LABEL = { done: "done", running: "in progress", failed: "failed", pending: "waiting", skipped: "not needed", stopped: "stopped" };

  function render(d) {
    const st = $("status-text");
    if (d.status === "queued") {
      st.textContent = d.queue_position > 1
        ? "Your analysis is number " + d.queue_position + " in the queue. It starts automatically; you can close this page."
        : "Your analysis is next in line and will start shortly. You can close this page.";
    } else if (d.status === "running") {
      st.textContent = "Running for " + fmtDuration(d.now - d.started) + ". You can close this page and come back with the link.";
    } else if (d.status === "succeeded") {
      st.textContent = "Finished in " + fmtDuration(d.finished - d.started) + ".";
    } else if (d.status === "failed") {
      st.textContent = "";
    } else if (d.status === "cancelled") {
      st.textContent = "This analysis was cancelled.";
    }
    const ol = $("steps");
    ol.replaceChildren();
    for (const s of d.steps || []) {
      const li = document.createElement("li");
      li.className = "step " + s.state;
      const icon = document.createElement("span");
      icon.className = "icon";
      icon.textContent = ICON[s.state] || "";
      icon.setAttribute("aria-hidden", "true");
      const label = document.createElement("span");
      label.className = "label";
      label.textContent = s.label;
      const state = document.createElement("span");
      state.className = "visually-hidden";
      state.textContent = " (" + (LABEL[s.state] || s.state) + ")";
      li.append(icon, label, state);
      ol.append(li);
    }
    if (d.expires) {
      $("expiry").textContent = "Your files and results will be deleted automatically on " + fmtDate(d.expires) + ".";
    }
  }

  async function poll() {
    try {
      const r = await fetch(API, { cache: "no-store" });
      if (r.status === 404) { location.reload(); return; }
      const d = await r.json();
      if (d.status !== lastStatus && ["succeeded", "failed", "cancelled"].includes(d.status)) {
        location.reload();          // server renders the results / error section
        return;
      }
      lastStatus = d.status;
      render(d);
      if (d.status === "queued" || d.status === "running") setTimeout(poll, d.status === "queued" ? 5000 : 3000);
    } catch (e) {
      setTimeout(poll, 10000);
    }
  }

  async function post(action, question) {
    if (!confirm(question)) return;
    const r = await fetch(API + "/" + action, { method: "POST" });
    if (r.ok) location.href = action === "delete" ? "/" : location.href;
    else alert("That did not work. Please try again.");
  }
  if ($("cancel")) $("cancel").addEventListener("click", () => post("cancel", "Stop this analysis? It cannot be resumed."));
  $("delete").addEventListener("click", () => post("delete", "Delete all uploaded files and results now? This cannot be undone."));

  poll();
})();
