// Site constants, loaded by index.html. The worker receives the ones it needs with its
// "init" message.
(function (global) {
  "use strict";
  global.MCMASTER_CONFIG = {
    PYODIDE_VERSION: "314.0.8",            // Python 3.14.2, numpy 2.4.6, scipy 1.18.0
    FALLBACK_VERSION: "1.1.0",             // PyPI version used only when the site wheel is missing; kept equal to the version in pyproject.toml; update it whenever the package version changes
    PAGES_URL: "https://maciejkochanowski.github.io/mcmaster-epg/",
    REPO_URL: "https://github.com/maciejkochanowski/mcmaster-epg",
    PYPI_URL: "https://pypi.org/project/mcmaster-epg/",
    DOI: "10.5281/zenodo.24662026",
    MAX_FILE_BYTES: 5 * 1024 * 1024
  };
})(typeof window !== "undefined" ? window : self);
