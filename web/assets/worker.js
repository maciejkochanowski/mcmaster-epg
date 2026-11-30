/* Module Web Worker: starts Pyodide, installs the mcmaster-epg wheel of this site
   and runs one request at a time through web/py/webbridge.py.
   A module worker is needed because current Pyodide releases (314.x included) refuse
   classic workers.
   The constants of config.js arrive with the "init" message. */

let CONFIG = null;
const LOCAL_HOSTS = ["localhost", "127.0.0.1", "[::1]", "::1"];

let pyodide = null;      // set only after a complete start
let queue = Promise.resolve();

function status(phase, text, extra) {
  self.postMessage(Object.assign({ type: "status", phase: phase, text: text }, extra || {}));
}

function pyodideBase(requested) {
  // Development aid: a local copy of Pyodide, honoured on local hosts only.
  if (typeof requested === "string" && LOCAL_HOSTS.indexOf(self.location.hostname) !== -1 &&
      /^https?:\/\/[^\s]+\/$/.test(requested)) {
    return requested;
  }
  return "https://cdn.jsdelivr.net/pyodide/v" + CONFIG.PYODIDE_VERSION + "/full/";
}

class FetchError extends Error {}

async function fetchSiteFile(path, kind) {
  let response;
  try {
    response = await fetch(new URL(path, self.location.href));
  } catch (e) {
    throw new FetchError(path + ": " + e.message);
  }
  if (!response.ok) {
    throw new FetchError(path + ": HTTP " + response.status);
  }
  if (kind === "json") return response.json();
  if (kind === "text") return response.text();
  return response.arrayBuffer();
}

async function sha256Hex(buffer) {
  const digest = await crypto.subtle.digest("SHA-256", buffer);
  return Array.from(new Uint8Array(digest)).map(function (b) {
    return b.toString(16).padStart(2, "0");
  }).join("");
}

async function start(msg) {
  CONFIG = msg.config;
  const base = pyodideBase(msg.pyodideBase);
  status("runtime", "Loading the Python runtime (Pyodide " + CONFIG.PYODIDE_VERSION + ")...");
  const { loadPyodide } = await import(base + "pyodide.mjs");
  const py = await loadPyodide({ indexURL: base });

  status("packages", "Loading NumPy and SciPy...");
  await py.loadPackage(["numpy", "scipy"]);

  status("site-wheel", "Loading mcmaster-epg...");
  let expected;
  let fallback = false;
  try {
    const manifest = await fetchSiteFile("../wheel/manifest.json", "json");
    const buffer = await fetchSiteFile("../wheel/" + manifest.wheel, "buffer");
    if (self.crypto && crypto.subtle) {
      const hex = await sha256Hex(buffer);
      if (hex !== manifest.sha256) {
        throw new Error("the checksum of " + manifest.wheel + " does not match the manifest");
      }
    }
    const purelib = py.runPython("import sysconfig; sysconfig.get_path('purelib')");
    py.unpackArchive(buffer, "wheel", { extractDir: purelib });
    expected = manifest.version;
  } catch (e) {
    if (!(e instanceof FetchError)) throw e;
    // The site's own wheel is missing: use the PyPI release (A4 of the design notes).
    status("site-wheel", "The site's wheel could not be loaded; installing mcmaster-epg " +
           CONFIG.FALLBACK_VERSION + " from PyPI...");
    await py.loadPackage("micropip");
    await py.runPythonAsync("import micropip\nawait micropip.install('mcmaster-epg==" +
                                 CONFIG.FALLBACK_VERSION + "')");
    expected = CONFIG.FALLBACK_VERSION;
    fallback = true;
  }

  status("bridge", "Starting the bridge...");
  const src = await fetchSiteFile("../py/webbridge.py", "text");
  py.FS.mkdirTree("/webbridge");
  py.FS.writeFile("/webbridge/webbridge.py", src);
  py.runPython("import importlib, sys\nimportlib.invalidate_caches()\n" +
                    "sys.path.insert(0, '/webbridge')\nimport webbridge");

  const version = py.runPython("import mcmaster_epg; mcmaster_epg.__version__");
  if (version !== expected) {
    throw new Error("the package reports version " + version + " but " + expected +
                    " was expected");
  }
  const python = py.runPython("import platform; platform.python_version()");
  pyodide = py;
  status("ready", "The Python engine is ready.", {
    version: version, python: python, pyodideVersion: py.version, fallback: fallback
  });
}

function runRequest(msg) {
  const t0 = performance.now();
  let result;
  try {
    const req = { type: msg.type };
    if (msg.type === "cli") {
      req.argv = msg.argv;
      req.files = msg.files || {};
      req.outputs = msg.outputs || [];
    } else {
      req.params = msg.params;
    }
    pyodide.globals.set("_req", JSON.stringify(req));
    result = JSON.parse(pyodide.runPython("webbridge.handle(_req)"));
  } catch (e) {
    // A Python error outside the bridge: reported like a package exception.
    const text = String(e && e.message ? e.message : e);
    result = { exit: 1, stdout: "", stderr: "error: " + text.trim() + "\n", files: {} };
  }
  self.postMessage({ id: msg.id, type: "result", result: result,
                     seconds: (performance.now() - t0) / 1000 });
}

self.onmessage = function (event) {
  const msg = event.data;
  queue = queue.then(async function () {
    if (msg.type === "init") {
      try {
        await start(msg);
      } catch (e) {
        self.postMessage({ id: msg.id, type: "fatal",
                           message: String(e && e.message ? e.message : e) });
      }
    } else if (!pyodide) {
      self.postMessage({ id: msg.id, type: "fatal", message: "the engine is not running" });
    } else {
      runRequest(msg);
    }
  });
};
