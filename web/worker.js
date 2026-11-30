// Runs the real Python detector in the browser. Versions are pinned.
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v0.29.5/full/";
importScripts(PYODIDE + "pyodide.js");
let bridge;
const say = (text) => postMessage({ type: "status", text });

const ready = (async () => {
  say("Loading Python…");
  const py = await loadPyodide({ indexURL: PYODIDE });
  say("Loading numpy and scipy…");
  await py.loadPackage(["numpy", "scipy"]);
  say("Loading the detector and the orbit file…");
  const res = await fetch("app.zip");
  if (!res.ok) throw new Error("app.zip: HTTP " + res.status);
  py.unpackArchive(await res.arrayBuffer(), "zip", { extractDir: "/app" });
  py.runPython("import sys; sys.path.insert(0, '/app')");
  bridge = py.pyimport("bridge");
  postMessage({ type: "ready", options: JSON.parse(bridge.options()) });
})().catch((e) => postMessage({ type: "error", text: String(e) }));

onmessage = async (ev) => {
  await ready;
  if (!bridge) return;
  const { kind, params, k } = ev.data, p = JSON.stringify(params);   // kind: quick | full | node | curve
  try {
    const out = kind === "node" ? bridge.node(p, k) : kind === "curve" ? bridge.curve(p) : bridge.evaluate(p, kind === "full");
    postMessage({ type: "result", kind, k, params, data: JSON.parse(out) });
  } catch (e) {
    postMessage({ type: "error", text: String(e) });
  }
};
