/* mcmaster-epg in the browser: forms, argv builder, engine client and output.
   Plain ES2020, no framework. All Python and user text is inserted with
   textContent, never as HTML. */
(function () {
  "use strict";

  const CONFIG = window.MCMASTER_CONFIG;
  const VARIANTS = ["one_grid", "two_grids", "whole_chamber", "flotation_slide"];
  const SPECIES = ["toxocara_canis", "trichuris", "ascaris_suum"];
  const NUM_RE = /^\s*[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?\s*$|^\s*[-+]?inf\s*$/;
  const INT_RE = /^\s*[-+]?\d+\s*$/;
  const SPLIT_RE = /[\s,;]+/;
  const LOCAL_HOSTS = ["localhost", "127.0.0.1", "[::1]", "::1"];
  const LOADING_TEXT = "Loading the Python engine (first visit about 10 to 20 seconds, " +
                       "later visits use the browser cache)...";
  const TIME_NOTE = "Can take from several seconds to about a minute in the browser; " +
                    "you can stop it.";
  const BATCH_EXAMPLE = "sample_id,counts,variant,species,matrix\n" +
                        "A1,3,whole_chamber,toxocara_canis,dog\n" +
                        "A2,0;0;1,one_grid,,\n" +
                        "A3,6,whole_chamber,,\n";
  const HERD_EXAMPLE = "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 2 4 5 6 7 8 11 18 22";
  const TOOLS = ["epg", "lod", "plan", "herd", "survey", "batch", "calibrate", "profile",
                 "sequential"];

  // ------------------------------------------------------------ form definitions
  const confidence = {
    kind: "value", id: "confidence", name: "--confidence", type: "float", def: "0.95",
    help: "confidence level of the intervals"
  };

  const FORMS = {
    epg: {
      command: "epg",
      fields: [
        { kind: "positional", id: "count", label: "count", type: "intlist", required: true,
          help: "number of eggs counted; several values are replicate readings " +
                "(separate them by spaces or commas)" },
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        confidence,
        { kind: "flag", id: "json", name: "--json", help: "print the full result as JSON" }
      ]
    },
    lod: {
      command: "lod",
      fields: [
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        { kind: "value", id: "probability", name: "--probability", type: "float", def: "0.5",
          help: "probability of detection" },
        confidence
      ]
    },
    plan: {
      command: "plan",
      fields: [
        { kind: "positional", id: "true_epg", label: "true_epg", type: "float", required: true,
          help: "expected eggs per gram" },
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        { kind: "value", id: "cv", name: "--cv", type: "float", required: true,
          help: "target CV, e.g. 0.25" }
      ]
    },
    herd: {
      command: "herd",
      timeNote: true,
      fields: [
        { kind: "positional", id: "count", label: "count", type: "intlist", multiline: true,
          help: "eggs counted, one value per animal (separate them by spaces, commas or lines)" },
        { kind: "file", id: "file", name: "--file", fixed: "counts.txt", accept: ".txt,.csv,text/plain,text/csv",
          help: "text or CSV file with one count per animal (column 'counts' in a CSV with a header)" },
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        { kind: "value", id: "threshold", name: "--threshold", type: "floatlist",
          help: "EPG thresholds for the fraction of animals at or above them " +
                "(separate them by spaces or commas)" },
        { kind: "select", id: "confidence", name: "--confidence", def: "0.95",
          choices: [["0.90", "0.90"], ["0.95", "0.95"]], help: "confidence level of the intervals" },
        { kind: "flag", id: "no-aggregation", name: "--no-aggregation",
          help: "skip the gamma aggregation model" },
        { kind: "radioflags", id: "calibrate", legend: "Aggregation-model intervals",
          choices: [
            { value: "default", label: "default (calibrate below 60 animals)" },
            { value: "calibrate", flag: "--calibrate-intervals", label: "--calibrate-intervals",
              help: "calibrate the aggregation-model intervals by a parametric bootstrap" },
            { value: "no-calibrate", flag: "--no-calibrate-intervals",
              label: "--no-calibrate-intervals",
              help: "chi-square cutoffs for the aggregation-model intervals" }
          ] },
        { kind: "value", id: "n-boot", name: "--n-boot", type: "int", def: "200",
          help: "bootstrap herds for the calibration and the model check" },
        { kind: "value", id: "seed", name: "--seed", type: "int", def: "0",
          help: "seed of the bootstrap" },
        { kind: "flag", id: "json", name: "--json", help: "print the full result as JSON" },
        { kind: "pageflag", id: "tables", label: "Show tables (repeats the calculation)" }
      ],
      // Counts first, then the options with values, --threshold last among them, then flags.
      argvOrder: ["count", "file", "method", "confidence", "n-boot", "seed", "threshold",
                  "no-aggregation", "calibrate", "json"]
    },
    survey: {
      command: "survey",
      fields: [
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        { kind: "value", id: "prevalence", name: "--prevalence", type: "float", required: true,
          help: "smallest fraction of animals with EPG >= threshold to detect" },
        { kind: "value", id: "threshold", name: "--threshold", type: "float", required: true,
          help: "EPG" },
        confidence
      ]
    },
    batch: {
      command: "batch",
      fields: [
        { kind: "positional-file", id: "csv", label: "csv", fixed: "samples.csv", required: true,
          accept: ".csv,text/csv,text/plain", example: "Load example file",
          help: "columns sample_id,counts[,variant,species,matrix]; replicate readings " +
                "separated by ';'. Without method options on the command line each row " +
                "needs a variant" },
        { kind: "method", factor: "none", noneLabel: "none (use the variant column of the file)" },
        confidence
      ]
    },
    calibrate: {
      command: "calibrate",
      timeNote: true,
      fields: [
        { kind: "positional-file", id: "csv", label: "csv", fixed: "spiked.csv", required: true,
          accept: ".csv,text/csv,text/plain", example: "Load the example file",
          help: "CSV with the columns level (eggs/g) and count (eggs counted in one reading), " +
                "one row per spiked sample" },
        { kind: "method", factorOnly: true, factor: "multiplier",
          legend: "Factor of the reading (one of)" },
        { kind: "fixed", argv: ["--out", "profile.json"] },
        { kind: "flag", id: "report", argv: ["--report", "report.md"], checked: true,
          label: "--report", help: "write the calibration report (Markdown)" },
        { kind: "value", id: "name", name: "--name", type: "text",
          help: "name of the method, e.g. 'McMaster, sheep, strongyles'" },
        { kind: "value", id: "gof-replicates", name: "--gof-replicates", type: "int", def: "1000",
          help: "bootstrap replicates of the goodness-of-fit test of the detection curve" },
        { kind: "value", id: "seed", name: "--seed", type: "int", def: "2013",
          help: "seed of the bootstrap" }
      ],
      outputs: ["profile.json", "report.md"]
    },
    profile: {
      command: "profile",
      fields: [
        { kind: "method", factor: "variant", variant: "whole_chamber" },
        { kind: "flag", id: "out", argv: ["--out", "profile.json"], checked: true,
          label: "--out", help: "also write the profile as a JSON file" }
      ],
      outputs: ["profile.json"]
    }
  };

  const EXAMPLES = {
    epg: { "count": "6", factor: "variant", "variant": "whole_chamber", loss: "species",
           "species": "toxocara_canis" },
    lod: { factor: "variant", "variant": "whole_chamber", loss: "species",
           "species": "toxocara_canis" },
    plan: { "true_epg": "150", factor: "variant", "variant": "whole_chamber", loss: "species",
            "species": "toxocara_canis", "cv": "0.2" },
    herd: { "count": HERD_EXAMPLE, factor: "variant", "variant": "whole_chamber",
            loss: "species", "species": "ascaris_suum", "matrix": "pig",
            "threshold": "50 150" },
    survey: { factor: "variant", "variant": "whole_chamber", loss: "species",
              "species": "toxocara_canis", "prevalence": "0.1", "threshold": "50" },
    batch: {},
    calibrate: { factor: "multiplier", "multiplier": "50", "name": "example lab, two grids" },
    profile: { factor: "variant", "variant": "whole_chamber", loss: "species",
               "species": "toxocara_canis" }
  };

  const SEQ_STAGE_OPTIONS = {
    record: [["1", "1 (two grids)"], ["2", "2 (whole chamber)"], ["3", "3 (slide)"],
             ["negative", "negative"]],
    check: [["unknown", "unknown"], ["1", "1 (two grids)"], ["2", "2 (whole chamber)"],
            ["3", "3 (slide)"], ["negative", "negative"]]
  };
  const SEQ_CONF_OPTIONS = {
    record: ["0.90", "0.95", "0.975"],
    lod: ["0.95", "0.975"]
  };

  // ------------------------------------------------------------ state
  const state = {
    engine: "loading",
    busy: false,
    worker: null,
    nextId: 1,
    pending: null,          // {id, resolve, reject}
    current: "epg",
    timer: null,
    startedAt: 0,
    runningTool: null,
    sessionProfile: null,   // {name, text}; memory only
    fileOverrides: {},      // field id -> {name, text} (example files)
    downloads: {},          // button id -> {name, text, type}
    lastProfile: {},        // tool -> profile text from the last run
    engineInfo: null
  };

  // ------------------------------------------------------------ DOM helpers
  function $(id) { return document.getElementById(id); }

  function h(tag, attrs, children) {
    const el = document.createElement(tag);
    if (attrs) {
      for (const [key, value] of Object.entries(attrs)) {
        if (value === null || value === undefined || value === false) continue;
        if (key === "text") el.textContent = value;
        else if (key === "className") el.className = value;
        else if (key === "hidden") el.hidden = true;
        else if (value === true) el.setAttribute(key, "");
        else el.setAttribute(key, String(value));
      }
    }
    for (const child of [].concat(children || [])) {
      if (child === null || child === undefined || child === false) continue;
      el.appendChild(typeof child === "string" ? document.createTextNode(child) : child);
    }
    return el;
  }

  function optionLabel(forId, name, help, extra) {
    return h("label", { for: forId }, [
      name ? h("code", { text: name }) : null,
      name && help ? " " : null,
      help || null,
      extra ? h("span", { className: "req", text: " " + extra }) : null
    ]);
  }

  function numberInput(id, value, attrs) {
    return h("input", Object.assign({
      id: id, name: id, type: "text", inputmode: "decimal", autocomplete: "off",
      spellcheck: "false", value: value || null
    }, attrs || {}));
  }

  function selectEl(id, choices, value) {
    const sel = h("select", { id: id, name: id });
    for (const c of choices) {
      const [v, label] = Array.isArray(c) ? c : [c, c];
      const opt = h("option", { value: v, text: label });
      if (v === value) opt.defaultSelected = opt.selected = true;
      sel.appendChild(opt);
    }
    return sel;
  }

  function radio(name, id, value, label, checked) {
    const input = h("input", { type: "radio", name: name, id: id, value: value });
    input.checked = !!checked;
    input.defaultChecked = !!checked;
    return h("div", { className: "choice" }, [input, h("label", { for: id }, label)]);
  }

  function checkedValue(name) {
    const el = document.querySelector('input[name="' + name + '"]:checked');
    return el ? el.value : null;
  }

  function setChecked(name, value) {
    const el = document.querySelector('input[name="' + name + '"][value="' + value + '"]');
    if (el) el.checked = true;
  }

  // ------------------------------------------------------------ form rendering
  function renderMethod(tool, f) {
    const p = tool + "-";
    const parts = [];
    const factorName = p + "factor-source";
    const factorDefault = f.factor || "variant";
    const fsFactor = h("fieldset", { className: "group" }, [
      h("legend", { text: f.legend || "Factor (one of)" })
    ]);
    fsFactor.appendChild(radio(factorName, factorName + "-variant", "variant",
                               [h("code", { text: "--variant" })], factorDefault === "variant"));
    fsFactor.appendChild(h("div", { className: "sub", id: p + "sub-variant" }, [
      h("div", { className: "field" }, [
        optionLabel(p + "variant", "--variant",
                    "counting variant of Raynaud's modification (factors 100, 50, 15, 7)"),
        selectEl(p + "variant", VARIANTS, f.variant || "whole_chamber")
      ])
    ]));
    fsFactor.appendChild(radio(factorName, factorName + "-multiplier", "multiplier",
                               [h("code", { text: "--multiplier" })], factorDefault === "multiplier"));
    fsFactor.appendChild(h("div", { className: "sub", id: p + "sub-multiplier" }, [
      h("div", { className: "field" }, [
        optionLabel(p + "multiplier", "--multiplier", "multiplication factor of one reading"),
        numberInput(p + "multiplier", "")
      ])
    ]));
    fsFactor.appendChild(radio(factorName, factorName + "-counted-ml", "counted-ml",
                               [h("code", { text: "--counted-ml" })], factorDefault === "counted-ml"));
    fsFactor.appendChild(h("div", { className: "sub", id: p + "sub-counted-ml" }, [
      h("div", { className: "field" }, [
        optionLabel(p + "counted-ml", "--counted-ml",
                    "volume read (ml); factor = (faeces + flotation volume) / (faeces x volume read)"),
        numberInput(p + "counted-ml", "")
      ]),
      h("div", { className: "field" }, [
        optionLabel(p + "faeces-g", "--faeces-g", "with --counted-ml (default 2)"),
        numberInput(p + "faeces-g", "2")
      ]),
      h("div", { className: "field" }, [
        optionLabel(p + "flotation-ml", "--flotation-ml", "with --counted-ml (default 28)"),
        numberInput(p + "flotation-ml", "28")
      ])
    ]));
    if (!f.factorOnly) {
      fsFactor.appendChild(radio(factorName, factorName + "-none", "none",
                                 f.noneLabel || "none (the profile or the file gives it)",
                                 factorDefault === "none"));
    }
    parts.push(fsFactor);
    if (f.factorOnly) return parts;

    const lossName = p + "loss-source";
    const fsLoss = h("fieldset", { className: "group" }, [
      h("legend", { text: "Egg loss and dispersion (one source; none = nominal method)" })
    ]);
    fsLoss.appendChild(radio(lossName, lossName + "-none", "none", "none (nominal method)", true));
    fsLoss.appendChild(radio(lossName, lossName + "-profile", "profile",
                             [h("code", { text: "--profile" }), " method profile file"], false));
    const profName = p + "profile-source";
    fsLoss.appendChild(h("div", { className: "sub", id: p + "sub-profile" }, [
      radio(profName, profName + "-file", "file", "a file on this device", true),
      h("div", { className: "field" }, [
        optionLabel(p + "profile", "--profile",
                    "method profile (JSON) written by calibrate or profile; contains its own " +
                    "factor (the factor above is then left out)"),
        h("input", { type: "file", id: p + "profile", name: p + "profile",
                     accept: ".json,application/json" })
      ]),
      h("div", { className: "session-choice", id: p + "profile-session-wrap", hidden: true }, [
        radio(profName, profName + "-session", "session",
              "profile from the calibration on this page", false),
        h("p", { className: "hint", text: "Kept in this page only; it is lost when the page " +
                                          "is reloaded." })
      ])
    ]));
    fsLoss.appendChild(radio(lossName, lossName + "-species", "species",
                             [h("code", { text: "--species" }), " built-in combination"], false));
    fsLoss.appendChild(h("div", { className: "sub", id: p + "sub-species" }, [
      h("div", { className: "field" }, [
        optionLabel(p + "species", "--species",
                    "built-in combination of Kochanowski et al. (2013); needs --variant"),
        selectEl(p + "species", SPECIES, "toxocara_canis")
      ]),
      h("div", { className: "field" }, [
        optionLabel(p + "matrix", "--matrix", "faeces of the built-in combination (default dog)"),
        selectEl(p + "matrix", ["dog", "pig"], "dog")
      ])
    ]));
    fsLoss.appendChild(radio(lossName, lossName + "-manual", "manual",
                             ["entered by hand (", h("code", { text: "--recovery" }), ", ",
                              h("code", { text: "--k" }), ")"], false));
    fsLoss.appendChild(h("div", { className: "sub", id: p + "sub-manual" }, [
      h("div", { className: "field" }, [
        optionLabel(p + "recovery", "--recovery",
                    "fraction of eggs reaching the counted volume (1 = no loss)"),
        numberInput(p + "recovery", "")
      ]),
      h("div", { className: "field pair" }, [
        h("span", { className: "pair-label" }, [h("code", { text: "--recovery-ci" }),
                                                 " 95% interval of the recovery"]),
        h("div", { className: "pair-inputs" }, [
          optionLabel(p + "recovery-ci-low", null, "LOW"), numberInput(p + "recovery-ci-low", ""),
          optionLabel(p + "recovery-ci-high", null, "HIGH"), numberInput(p + "recovery-ci-high", "")
        ])
      ]),
      h("div", { className: "field" }, [
        optionLabel(p + "k", "--k",
                    "dispersion between samples (negative binomial; inf = Poisson)"),
        numberInput(p + "k", "")
      ]),
      h("div", { className: "field pair" }, [
        h("span", { className: "pair-label" }, [h("code", { text: "--k-ci" }),
                                                 " 95% interval of k (HIGH may be inf)"]),
        h("div", { className: "pair-inputs" }, [
          optionLabel(p + "k-ci-low", null, "LOW"), numberInput(p + "k-ci-low", ""),
          optionLabel(p + "k-ci-high", null, "HIGH"), numberInput(p + "k-ci-high", "")
        ])
      ])
    ]));
    parts.push(fsLoss);
    return parts;
  }

  function fileField(tool, f, positional) {
    const id = tool + "-" + f.id;
    const loaded = h("p", { className: "loaded", id: id + "-loaded", hidden: true }, [
      h("span", { id: id + "-loaded-text" }), " ",
      h("button", { type: "button", className: "link-button", id: id + "-loaded-clear",
                    text: "clear" })
    ]);
    const children = [
      optionLabel(id, positional ? f.label : f.name, f.help, f.required ? "(required)" : null),
      h("input", { type: "file", id: id, name: id, accept: f.accept || null })
    ];
    if (f.example) {
      children.push(h("button", { type: "button", className: "link-button",
                                  id: id + "-load-example", text: f.example }));
    }
    children.push(loaded);
    return h("div", { className: "field" }, children);
  }

  function renderField(tool, f) {
    const id = tool + "-" + f.id;
    switch (f.kind) {
      case "positional":
      case "value": {
        const label = f.kind === "positional" ? f.label : f.name;
        const attrs = f.type === "text" ? { inputmode: "text" } : {};
        let input;
        if (f.multiline) {
          input = h("textarea", { id: id, name: id, rows: 3, inputmode: "decimal",
                                  autocomplete: "off", spellcheck: "false" });
        } else {
          input = numberInput(id, f.def || "", attrs);
        }
        return h("div", { className: "field" }, [
          optionLabel(id, label, f.help, f.required ? "(required)" : null), input
        ]);
      }
      case "select":
        return h("div", { className: "field" }, [
          optionLabel(id, f.name, f.help), selectEl(id, f.choices, f.def)
        ]);
      case "flag": {
        const input = h("input", { type: "checkbox", id: id, name: id });
        input.checked = !!f.checked;
        input.defaultChecked = !!f.checked;
        return h("div", { className: "check" }, [input, optionLabel(id, f.label || f.name, f.help)]);
      }
      case "pageflag": {
        const input = h("input", { type: "checkbox", id: id, name: id });
        return h("div", { className: "check" }, [input, h("label", { for: id, text: f.label })]);
      }
      case "radioflags": {
        const fs = h("fieldset", { className: "group" }, [h("legend", { text: f.legend })]);
        f.choices.forEach(function (c, i) {
          const label = c.flag ? [h("code", { text: c.label }), c.help ? " " + c.help : ""]
                               : c.label;
          fs.appendChild(radio(id, id + "-" + c.value, c.value, label, i === 0));
        });
        return fs;
      }
      case "file":
        return fileField(tool, f, false);
      case "positional-file":
        return fileField(tool, f, true);
      case "method":
        return renderMethod(tool, f);
      default:
        return null;
    }
  }

  function outputBlock(tool) {
    return h("div", { id: "out-" + tool, className: "output", "aria-live": "polite" }, [
      h("p", { id: "status-" + tool, className: "status" }),
      h("div", { id: "out-" + tool + "-error", className: "error-block", role: "alert",
                 hidden: true }),
      h("pre", { id: "out-" + tool + "-text", className: "cli-text", tabindex: "0", hidden: true }),
      h("details", { id: "out-" + tool + "-warnings", className: "warnings", hidden: true }, [
        h("summary", { text: "Messages from the package" }),
        h("pre", { id: "out-" + tool + "-warnings-text", tabindex: "0" })
      ]),
      h("div", { id: "out-" + tool + "-tables", className: "tables" })
    ]);
  }

  function commandBlock(tool, label) {
    return h("div", { className: "command" }, [
      h("p", { className: "command-label", text: label }),
      h("div", { className: "command-row" }, [
        h("pre", { className: "cmd" }, [h("code", { id: "cmd-" + tool })]),
        h("button", { type: "button", id: "copy-" + tool, className: "secondary", text: "Copy" })
      ])
    ]);
  }

  function buttonsRow(tool, timeNote) {
    return [
      h("div", { className: "buttons" }, [
        h("button", { type: "submit", id: "run-" + tool, className: "primary",
                      "aria-disabled": "true", text: "Waiting for the engine" }),
        h("button", { type: "button", id: "example-" + tool, className: "secondary",
                      text: "Example" })
      ]),
      timeNote ? h("p", { className: "hint", text: TIME_NOTE }) : null
    ];
  }

  function downloadButton(id, label) {
    return h("button", { type: "button", id: id, className: "secondary download", hidden: true,
                         text: label });
  }

  function renderTool(tool) {
    const def = FORMS[tool];
    const section = $("tool-" + tool);
    const form = h("form", { id: "form-" + tool, novalidate: true, autocomplete: "off" });
    for (const f of def.fields) {
      const el = renderField(tool, f);
      for (const node of [].concat(el || [])) form.appendChild(node);
    }
    for (const node of buttonsRow(tool, def.timeNote)) if (node) form.appendChild(node);
    section.appendChild(form);
    section.appendChild(commandBlock(tool, "Equivalent command"));
    section.appendChild(outputBlock(tool));
    const extras = h("div", { className: "downloads" });
    if (tool === "epg") extras.appendChild(downloadButton("dl-epg-json", "Download JSON"));
    if (tool === "herd") extras.appendChild(downloadButton("dl-herd-json", "Download JSON"));
    if (tool === "batch") extras.appendChild(downloadButton("dl-batch-csv", "Download results.csv"));
    if (tool === "calibrate" || tool === "profile") {
      extras.appendChild(downloadButton("dl-" + tool + "-profile", "Download profile (JSON)"));
      if (tool === "calibrate") {
        extras.appendChild(downloadButton("dl-calibrate-report", "Download report (Markdown)"));
      }
      extras.appendChild(h("button", { type: "button", id: "use-profile-" + tool,
                                       className: "secondary", hidden: true,
                                       text: "Use this profile in the other tools" }));
      extras.appendChild(h("p", { className: "hint", id: "use-profile-" + tool + "-note",
                                  hidden: true,
                                  text: "The profile is now offered under --profile in the " +
                                        "other tools. It is kept in this page only and is " +
                                        "lost when the page is reloaded." }));
    }
    section.appendChild(extras);
    if (tool === "calibrate") {
      section.appendChild(h("div", { id: "calibrate-report-wrap", className: "report",
                                     hidden: true }, [
        h("h3", { text: "Calibration report (Markdown)" }),
        h("pre", { id: "out-calibrate-report", tabindex: "0" })
      ]));
    }
  }

  function renderSequential() {
    const tool = "sequential";
    const p = "sequential-";
    const section = $("tool-sequential");
    const form = h("form", { id: "form-sequential", novalidate: true, autocomplete: "off" });
    const fsMode = h("fieldset", { className: "group" }, [h("legend", { text: "What to compute" })]);
    [["record", "EPG from a record"], ["lod", "Detection limits of the protocol"],
     ["detection", "Detection at a given EPG"],
     ["check", "Check a stored value (count x factor)"]].forEach(function (m, i) {
      fsMode.appendChild(radio("sequential-mode", p + "mode-" + m[0], m[0], m[1], i === 0));
    });
    form.appendChild(fsMode);
    form.appendChild(h("details", { className: "stages" }, [
      h("summary", { text: "Stages (advanced)" }),
      h("div", { className: "field" }, [h("label", { for: p + "stage1", text: "Stage 1 (grids)" }),
                                        selectEl(p + "stage1", VARIANTS, "two_grids")]),
      h("div", { className: "field" }, [h("label", { for: p + "stage2",
                                                     text: "Stage 2 (whole chamber)" }),
                                        selectEl(p + "stage2", VARIANTS, "whole_chamber")]),
      h("div", { className: "field" }, [h("label", { for: p + "stage3", text: "Stage 3 (slide)" }),
                                        selectEl(p + "stage3", VARIANTS, "flotation_slide")])
    ]));
    form.appendChild(h("div", { className: "field" }, [
      optionLabel(p + "species", "species", "built-in combination (none = nominal profiles)"),
      selectEl(p + "species", [["", "none (nominal profiles)"]].concat(SPECIES), "")
    ]));
    form.appendChild(h("div", { className: "field" }, [
      optionLabel(p + "matrix", "matrix", "faeces of the built-in combination"),
      selectEl(p + "matrix", ["dog", "pig"], "dog")
    ]));
    form.appendChild(h("div", { className: "field" }, [
      optionLabel(p + "p", "p", "share of the chamber's eggs on the grids, strictly between 0 " +
                               "and 1 (empty = derived from the profiles)"),
      numberInput(p + "p", "")
    ]));
    form.appendChild(h("div", { className: "field", id: p + "confidence-wrap" }, [
      optionLabel(p + "confidence", "confidence", "confidence level"),
      selectEl(p + "confidence", SEQ_CONF_OPTIONS.record, "0.95")
    ]));
    form.appendChild(h("div", { className: "field", id: p + "record_stage-wrap" }, [
      optionLabel(p + "record_stage", "record_stage", "stage at which the reading stopped"),
      selectEl(p + "record_stage", SEQ_STAGE_OPTIONS.record, "1")
    ]));
    form.appendChild(h("div", { className: "field", id: p + "count-wrap" }, [
      optionLabel(p + "count", "count", "eggs counted at that stage", "(required)"),
      numberInput(p + "count", "3")
    ]));
    form.appendChild(h("div", { className: "field", id: p + "epg-wrap", hidden: true }, [
      optionLabel(p + "epg", "epg", "true EPG values (separate them by spaces or commas)",
                  "(required)"),
      numberInput(p + "epg", "25")
    ]));
    form.appendChild(h("div", { className: "field", id: p + "value-wrap", hidden: true }, [
      optionLabel(p + "value", "value", "stored value count x factor", "(required)"),
      numberInput(p + "value", "150")
    ]));
    for (const node of buttonsRow(tool, false)) if (node) form.appendChild(node);
    section.appendChild(form);
    section.appendChild(commandBlock(tool, "Equivalent Python"));
    section.appendChild(outputBlock(tool));
  }

  function fillSelect(sel, choices, value) {
    sel.textContent = "";
    for (const c of choices) {
      const [v, label] = Array.isArray(c) ? c : [c, c];
      sel.appendChild(h("option", { value: v, text: label }));
    }
    sel.value = choices.some(function (c) { return (Array.isArray(c) ? c[0] : c) === value; })
      ? value : (Array.isArray(choices[0]) ? choices[0][0] : choices[0]);
    sel.options[sel.selectedIndex].defaultSelected = true;
  }

  // ------------------------------------------------------------ visibility
  function updateMethodVisibility(tool) {
    const p = tool + "-";
    if (!$(p + "sub-variant")) return;
    const factorRadios = document.querySelectorAll('input[name="' + p + 'factor-source"]');
    const loss = checkedValue(p + "loss-source");
    const noneRadio = $(p + "factor-source-none");
    if (loss === "profile" && noneRadio) {
      // A profile contains its own factor.
      if (!noneRadio.checked) {
        state["prevFactor-" + tool] = checkedValue(p + "factor-source");
        noneRadio.checked = true;
      }
      factorRadios.forEach(function (r) { r.disabled = r !== noneRadio; });
    } else {
      const wasForced = factorRadios.length && factorRadios[0].disabled;
      factorRadios.forEach(function (r) { r.disabled = false; });
      if (wasForced && state["prevFactor-" + tool]) {
        setChecked(p + "factor-source", state["prevFactor-" + tool]);
        state["prevFactor-" + tool] = null;
      }
    }
    const factor = checkedValue(p + "factor-source");
    ["variant", "multiplier", "counted-ml"].forEach(function (v) {
      $(p + "sub-" + v).hidden = factor !== v;
    });
    if ($(p + "sub-profile")) {
      ["profile", "species", "manual"].forEach(function (v) {
        $(p + "sub-" + v).hidden = loss !== v;
      });
      $(p + "profile-session-wrap").hidden = !state.sessionProfile;
      if (!state.sessionProfile && checkedValue(p + "profile-source") === "session") {
        setChecked(p + "profile-source", "file");
      }
    }
  }

  function updateSequentialVisibility() {
    const mode = checkedValue("sequential-mode") || "record";
    const p = "sequential-";
    $(p + "confidence-wrap").hidden = !(mode === "record" || mode === "lod");
    $(p + "record_stage-wrap").hidden = !(mode === "record" || mode === "check");
    $(p + "count-wrap").hidden = mode !== "record";
    $(p + "epg-wrap").hidden = mode !== "detection";
    $(p + "value-wrap").hidden = mode !== "check";
    if (state.seqMode !== mode) {
      const conf = $(p + "confidence");
      if (SEQ_CONF_OPTIONS[mode]) fillSelect(conf, SEQ_CONF_OPTIONS[mode], state.seqConf || "0.95");
      const stage = $(p + "record_stage");
      if (SEQ_STAGE_OPTIONS[mode]) {
        fillSelect(stage, SEQ_STAGE_OPTIONS[mode], mode === "check" ? "unknown" : "1");
      }
      state.seqMode = mode;
    }
  }

  // ------------------------------------------------------------ argv builder
  function tokens(text) {
    return String(text || "").trim().split(SPLIT_RE).filter(function (t) { return t !== ""; });
  }

  function quote(item) {
    return /\s/.test(item) ? '"' + item + '"' : item;
  }

  function checkNumber(type, value) {
    if (type === "int") return INT_RE.test(value);
    if (type === "float") return NUM_RE.test(value);
    return true;
  }

  const NUMBER_MESSAGES = {
    int: "Enter a whole number.",
    float: "Enter a number, for example 0.95 (a decimal point, not a comma).",
    intlist: "Enter whole numbers separated by spaces or commas.",
    floatlist: "Enter numbers separated by spaces or commas."
  };

  function fileSource(fieldId) {
    const override = state.fileOverrides[fieldId];
    const input = $(fieldId);
    if (input && input.files && input.files.length) {
      return { file: input.files[0], name: input.files[0].name };
    }
    if (override) return { text: override.text, name: override.name };
    return null;
  }

  /* Synchronous part of the argv builder: argv, display and the files still to be read.
     Returns {argv, display, reads: [{fieldId, fixed, source}], outputs, errors}. */
  function collect(tool) {
    const def = FORMS[tool];
    const argv = [def.command];
    const disp = [def.command];
    const reads = [];
    const errors = [];
    const p = tool + "-";

    function emit(items, shown) {
      for (let i = 0; i < items.length; i++) {
        argv.push(items[i]);
        disp.push(shown && shown[i] !== undefined ? shown[i] : items[i]);
      }
    }
    function value(id) {
      const el = $(id);
      return el ? el.value.trim() : "";
    }
    function numeric(id, type, required) {
      const v = value(id);
      if (v === "") {
        if (required) errors.push({ id: id, message: "Required." });
        return "";
      }
      if (!checkNumber(type, v)) errors.push({ id: id, message: NUMBER_MESSAGES[type] });
      return v;
    }
    function list(id, type, required) {
      const items = tokens($(id).value);
      if (!items.length && required) errors.push({ id: id, message: "Required." });
      const single = type === "intlist" ? "int" : "float";
      if (items.some(function (t) { return !checkNumber(single, t); })) {
        errors.push({ id: id, message: NUMBER_MESSAGES[type] });
      }
      return items;
    }
    function fileOption(id, optionName, fixed, required, missingMessage) {
      const src = fileSource(id);
      if (!src) {
        if (required) errors.push({ id: id, message: missingMessage || "Choose a file." });
        return;
      }
      reads.push({ fieldId: id, fixed: fixed, source: src });
      if (optionName) emit([optionName, fixed], [optionName, src.name]);
      else emit([fixed], [src.name]);
    }

    function method(f) {
      const factor = checkedValue(p + "factor-source");
      if (factor === "variant") {
        emit(["--variant", value(p + "variant")]);
      } else if (factor === "multiplier") {
        const v = numeric(p + "multiplier", "float", false);
        if (v !== "") emit(["--multiplier", v]);
      } else if (factor === "counted-ml") {
        const v = numeric(p + "counted-ml", "float", false);
        if (v !== "") emit(["--counted-ml", v]);
        const fg = numeric(p + "faeces-g", "float", false);
        if (fg !== "" && fg !== "2") emit(["--faeces-g", fg]);
        const fm = numeric(p + "flotation-ml", "float", false);
        if (fm !== "" && fm !== "28") emit(["--flotation-ml", fm]);
      }
      if (f.factorOnly) return;
      const loss = checkedValue(p + "loss-source");
      if (loss === "profile") {
        if (checkedValue(p + "profile-source") === "session" && state.sessionProfile) {
          reads.push({ fieldId: p + "profile", fixed: "profile.json",
                       source: { text: state.sessionProfile.text, name: "profile.json" } });
          emit(["--profile", "profile.json"]);
        } else {
          fileOption(p + "profile", "--profile", "profile.json", true,
                     "Choose a profile file, or pick another source.");
        }
      } else if (loss === "species") {
        emit(["--species", value(p + "species")]);
        const m = value(p + "matrix");
        if (m !== "dog") emit(["--matrix", m]);
      } else if (loss === "manual") {
        const r = numeric(p + "recovery", "float", false);
        if (r !== "") emit(["--recovery", r]);
        const rl = numeric(p + "recovery-ci-low", "float", false);
        const rh = numeric(p + "recovery-ci-high", "float", false);
        if (rl !== "" || rh !== "") emit(["--recovery-ci"].concat([rl, rh].filter(Boolean)));
        const k = numeric(p + "k", "float", false);
        if (k !== "") emit(["--k", k]);
        const kl = numeric(p + "k-ci-low", "float", false);
        const kh = numeric(p + "k-ci-high", "float", false);
        if (kl !== "" || kh !== "") emit(["--k-ci"].concat([kl, kh].filter(Boolean)));
      }
    }

    const byId = {};
    def.fields.forEach(function (f) { byId[f.kind === "method" ? "method" : (f.id || f.kind)] = f; });
    const order = def.argvOrder ? def.argvOrder.map(function (k) { return byId[k]; })
                                : def.fields;
    // Positionals come first in every command.
    const positionals = order.filter(function (f) { return f.kind.indexOf("positional") === 0; });
    const options = order.filter(function (f) { return f.kind.indexOf("positional") !== 0; });

    for (const f of positionals.concat(options)) {
      const id = p + f.id;
      switch (f.kind) {
        case "positional":
          if (f.type === "intlist" || f.type === "floatlist") emit(list(id, f.type, f.required));
          else {
            const v = numeric(id, f.type, f.required);
            if (v !== "") emit([v]);
          }
          break;
        case "positional-file":
          fileOption(id, null, f.fixed, f.required);
          break;
        case "file":
          fileOption(id, f.name, f.fixed, false);
          break;
        case "method":
          method(f);
          break;
        case "value": {
          if (f.type === "floatlist") {
            const items = list(id, f.type, f.required);
            if (items.length) emit([f.name].concat(items));
            break;
          }
          const v = f.type === "text" ? value(id) : numeric(id, f.type, f.required);
          if (v !== "" && (f.required || v !== f.def)) emit([f.name, v]);
          if (f.type === "text" && v === "" && f.required) {
            errors.push({ id: id, message: "Required." });
          }
          break;
        }
        case "select": {
          const v = value(id);
          if (v !== f.def) emit([f.name, v]);
          break;
        }
        case "flag":
          if ($(id).checked) emit(f.argv || [f.name]);
          break;
        case "radioflags": {
          const v = checkedValue(id);
          const c = f.choices.find(function (x) { return x.value === v; });
          if (c && c.flag) emit([c.flag]);
          break;
        }
        case "fixed":
          emit(f.argv);
          break;
        default:
          break;
      }
    }

    let outputs = def.outputs || [];
    if (tool === "profile" && !$("profile-out").checked) outputs = [];
    return { argv: argv, display: "mcmaster-epg " + disp.map(quote).join(" "),
             reads: reads, outputs: outputs, errors: errors };
  }

  function pyRepr(v) {
    return '"' + String(v).replace(/\\/g, "\\\\").replace(/"/g, '\\"') + '"';
  }

  function collectSequential() {
    const p = "sequential-";
    const errors = [];
    const mode = checkedValue("sequential-mode") || "record";
    const params = {
      mode: mode,
      stage1: $(p + "stage1").value, stage2: $(p + "stage2").value, stage3: $(p + "stage3").value,
      species: $(p + "species").value, matrix: $(p + "matrix").value
    };
    const pv = $(p + "p").value.trim();
    if (pv !== "") {
      if (!NUM_RE.test(pv)) errors.push({ id: p + "p", message: NUMBER_MESSAGES.float });
      params.p = pv;
    }
    function required(id, type) {
      const v = $(id).value.trim();
      if (v === "") errors.push({ id: id, message: "Required." });
      else if (type === "floatlist") {
        if (tokens(v).some(function (t) { return !NUM_RE.test(t); })) {
          errors.push({ id: id, message: NUMBER_MESSAGES.floatlist });
        }
      } else if (!checkNumber(type, v)) errors.push({ id: id, message: NUMBER_MESSAGES[type] });
      return v;
    }
    if (mode === "record" || mode === "lod") params.confidence = $(p + "confidence").value;
    if (mode === "record" || mode === "check") params.record_stage = $(p + "record_stage").value;
    if (mode === "record") params.count = required(p + "count", "int");
    if (mode === "detection") params.epg = tokens(required(p + "epg", "floatlist")).join(" ");
    if (mode === "check") params.value = required(p + "value", "float");

    // Equivalent Python call.
    const args = ["(" + [params.stage1, params.stage2, params.stage3].map(pyRepr).join(", ") + ")"];
    if (params.p !== undefined) args.push("p=" + params.p);
    if (params.species) args.push("species=" + pyRepr(params.species));
    if (params.species || params.matrix !== "dog") args.push("matrix=" + pyRepr(params.matrix));
    const lines = [];
    const names = { record: "sequential_epg", lod: "protocol_lod",
                    detection: "protocol_detection, stage_probabilities", check: "check_record" };
    lines.push("from mcmaster_epg import SequentialProtocol, " + names[mode]);
    lines.push("protocol = SequentialProtocol(" + args.join(", ") + ")");
    const stageArg = function (v) { return /^\d+$/.test(v) ? v : pyRepr(v); };
    if (mode === "record") {
      lines.push("sequential_epg(" + stageArg(params.record_stage) + ", " +
                 (params.count || "?") + ", protocol, " + params.confidence + ")");
    } else if (mode === "lod") {
      lines.push("protocol_lod(protocol, " + params.confidence + ")");
    } else if (mode === "detection") {
      const first = tokens(params.epg)[0] || "?";
      lines.push("protocol_detection(" + first + ", protocol); stage_probabilities(" + first +
                 ", protocol)");
    } else {
      const st = params.record_stage === "unknown" ? "None" : stageArg(params.record_stage);
      lines.push("check_record(" + (params.value || "?") + ", protocol, " + st + ")");
    }
    return { params: params, display: lines.join("\n"), errors: errors };
  }

  async function readFiles(reads) {
    const files = {};
    const errors = [];
    for (const r of reads) {
      if (r.source.text !== undefined) {
        files[r.fixed] = r.source.text;
        continue;
      }
      const file = r.source.file;
      if (file.size > CONFIG.MAX_FILE_BYTES) {
        errors.push({ id: r.fieldId, message: "The file is larger than 5 MB." });
        continue;
      }
      try {
        files[r.fixed] = await file.text();
      } catch (e) {
        errors.push({ id: r.fieldId, message: "The file could not be read." });
      }
    }
    return { files: files, errors: errors };
  }

  /* The argv contract of section 4: {argv, files, outputs, display} (plus errors). */
  async function buildArgv(tool) {
    const c = collect(tool);
    if (c.errors.length) return { errors: c.errors };
    const read = await readFiles(c.reads);
    if (read.errors.length) return { errors: read.errors };
    return { argv: c.argv, files: read.files, outputs: c.outputs, display: c.display, errors: [] };
  }

  function updateCommand(tool) {
    const el = $("cmd-" + tool);
    if (!el) return;
    el.textContent = tool === "sequential" ? collectSequential().display : collect(tool).display;
  }

  // ------------------------------------------------------------ field errors
  function clearFieldErrors(tool) {
    const form = $("form-" + tool);
    form.querySelectorAll(".field-error").forEach(function (el) { el.remove(); });
    form.querySelectorAll('[aria-invalid="true"]').forEach(function (el) {
      el.removeAttribute("aria-invalid");
      el.removeAttribute("aria-describedby");
    });
  }

  function showFieldErrors(tool, errors) {
    let first = null;
    const seen = {};
    for (const e of errors) {
      if (seen[e.id]) continue;
      seen[e.id] = true;
      const field = $(e.id);
      if (!field) continue;
      const msg = h("p", { className: "field-error", id: e.id + "-error", role: "alert",
                           text: e.message });
      field.setAttribute("aria-invalid", "true");
      field.setAttribute("aria-describedby", e.id + "-error");
      field.insertAdjacentElement("afterend", msg);
      if (!first) first = field;
    }
    if (first) first.focus();
  }

  // ------------------------------------------------------------ output
  function clearOutput(tool) {
    $("status-" + tool).textContent = "";
    const err = $("out-" + tool + "-error");
    err.textContent = "";
    err.hidden = true;
    const text = $("out-" + tool + "-text");
    text.textContent = "";
    text.hidden = true;
    text.classList.remove("result-card");
    $("out-" + tool + "-warnings").hidden = true;
    $("out-" + tool + "-warnings-text").textContent = "";
    $("out-" + tool + "-tables").textContent = "";
    document.querySelectorAll("#tool-" + tool + " .downloads > *").forEach(function (el) {
      el.hidden = true;
    });
    for (const id of Object.keys(state.downloads)) {
      if (id.indexOf("dl-" + tool + "-") === 0) delete state.downloads[id];
    }
    if (tool === "calibrate") {
      $("calibrate-report-wrap").hidden = true;
      $("out-calibrate-report").textContent = "";
    }
    delete state.lastProfile[tool];
  }

  function showText(tool, text, card) {
    const pre = $("out-" + tool + "-text");
    pre.textContent = text;
    pre.hidden = text === "";
    pre.classList.toggle("result-card", !!card);
  }

  function showError(tool, res) {
    const box = $("out-" + tool + "-error");
    const lines = res.stderr.split(/\r?\n/).filter(function (l) { return l.trim() !== ""; });
    box.textContent = "";
    if (!lines.length) lines.push("The command failed (exit code " + res.exit + ").");
    let head, detail, summary;
    if (res.exit === 2) {
      head = lines[lines.length - 1];
      detail = res.stderr;
      summary = "Show full message";
    } else {
      head = lines[0];
      detail = lines.slice(1).join("\n");
      summary = "Technical details";
    }
    box.appendChild(h("p", { className: "err-line" }, [h("strong", { text: head })]));
    if (detail && detail.trim() && detail.trim() !== head) {
      box.appendChild(h("details", null, [h("summary", { text: summary }),
                                          h("pre", { tabindex: "0", text: detail })]));
    }
    box.hidden = false;
  }

  function showWarnings(tool, stderr) {
    if (!stderr || !stderr.trim()) return;
    $("out-" + tool + "-warnings-text").textContent = stderr;
    $("out-" + tool + "-warnings").hidden = false;
  }

  function showMessage(tool, message) {
    const box = $("out-" + tool + "-error");
    box.textContent = "";
    box.appendChild(h("p", { className: "err-line" }, [h("strong", { text: message })]));
    box.hidden = false;
  }

  function setDownload(id, name, text, type) {
    state.downloads[id] = { name: name, text: text, type: type };
    $(id).hidden = false;
  }

  function download(id) {
    const d = state.downloads[id];
    if (!d) return;
    const url = URL.createObjectURL(new Blob([d.text], { type: d.type }));
    const a = h("a", { href: url, download: d.name, hidden: true });
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
  }

  /* JSON from Python may contain Infinity and NaN, which JSON.parse refuses. */
  function parseJson(text) {
    const safe = text.replace(/"(?:[^"\\]|\\.)*"|-?Infinity|NaN/g, function (m) {
      return m.charAt(0) === '"' ? m : JSON.stringify("\u0000" + m);
    });
    return JSON.parse(safe, function (key, v) {
      return typeof v === "string" && v.charAt(0) === "\u0000" ? Number(v.slice(1)) : v;
    });
  }

  function isNum(x) { return typeof x === "number"; }
  function fmtG(x) {
    if (!isNum(x)) return String(x);
    if (Number.isNaN(x)) return "nan";
    if (!Number.isFinite(x)) return x > 0 ? "inf" : "-inf";
    return String(Number(x.toPrecision(6)));
  }
  function fmtFixed(x, d) {
    if (!isNum(x)) return String(x);
    if (!Number.isFinite(x)) return Number.isNaN(x) ? "nan" : (x > 0 ? "inf" : "-inf");
    return x.toFixed(d);
  }
  function fmtSig(x, d) {
    if (!isNum(x) || !Number.isFinite(x)) return fmtFixed(x, 0);
    return String(Number(x.toPrecision(d)));
  }
  function fmtPct(x) { return isNum(x) && Number.isFinite(x) ? (x * 100).toFixed(1) + "%" : fmtG(x); }
  function confLabel(conf) {
    return isNum(conf) ? String(Number((conf * 100).toPrecision(4))) + "%" : "95%";
  }
  function fmtRaw(v) {
    if (v === null || v === undefined) return "none";
    if (typeof v === "boolean") return v ? "yes" : "no";
    if (isNum(v)) return fmtG(v);
    if (Array.isArray(v)) return v.map(fmtRaw).join(", ");
    if (typeof v === "object") return JSON.stringify(v);
    return String(v);
  }
  function fmtRange(pair, fmt) {
    return Array.isArray(pair) ? fmt(pair[0]) + " to " + fmt(pair[1]) : fmtRaw(pair);
  }

  function table(caption, rows, header, id) {
    const t = h("table", { className: "result-table", id: id || null }, [
      h("caption", { text: caption })
    ]);
    if (header) {
      t.appendChild(h("thead", null, [h("tr", null, header.map(function (c) {
        return h("th", { scope: "col", text: c });
      }))]));
    }
    const body = h("tbody");
    for (const row of rows) {
      const tr = h("tr");
      row.forEach(function (cell, i) {
        tr.appendChild(h(i === 0 && !header ? "th" : "td",
                         i === 0 && !header ? { scope: "row", text: cell } : { text: cell }));
      });
      body.appendChild(tr);
    }
    t.appendChild(body);
    return h("div", { className: "table-wrap" }, [t]);
  }

  function epgTable(rec) {
    const used = new Set();
    const rows = [];
    const ci = confLabel(rec.conf) + " CI";
    function add(label, keys, fmt) {
      keys = [].concat(keys);
      if (!(keys[0] in rec)) return;
      keys.forEach(function (k) { used.add(k); });
      rows.push([label, fmt ? fmt(rec) : fmtRaw(rec[keys[0]])]);
    }
    add("Total count", "total_count");
    add("Readings", "readings");
    add("Nominal factor", "factor_nominal", function (r) { return fmtG(r.factor_nominal); });
    add("Nominal EPG", "epg_nominal", function (r) { return fmtG(r.epg_nominal); });
    add("Nominal EPG, " + ci, "epg_nominal_ci", function (r) {
      return fmtRange(r.epg_nominal_ci, function (x) { return fmtFixed(x, 1); });
    });
    add("Corrected factor", "factor_corrected", function (r) {
      return fmtSig(r.factor_corrected, 3);
    });
    add("Corrected EPG", "epg_corrected", function (r) { return fmtFixed(r.epg_corrected, 0); });
    add("Corrected EPG, " + ci, "epg_corrected_ci", function (r) {
      return fmtRange(r.epg_corrected_ci, function (x) { return fmtFixed(x, 0); });
    });
    add("Correction source", "correction_source");
    add("Dispersion k used in the interval", "dispersion_k", function (r) {
      return fmtFixed(r.dispersion_k, 1);
    });
    add("Within quantitative range", "within_quantitative_range");
    const lod = function (key) {
      return function (r) {
        let s = fmtFixed(r[key], 0) + " EPG";
        if (Array.isArray(r[key + "_ci"])) {
          s += " (" + fmtRange(r[key + "_ci"], function (x) { return fmtFixed(x, 0); }) + ")";
        }
        if (key === "lod95" && r.lod95_extrapolated) s += " (extrapolated)";
        return s;
      };
    };
    add("LOD50 with " + ci, ["lod50", "lod50_ci"], lod("lod50"));
    add("LOD95 with " + ci, ["lod95", "lod95_ci", "lod95_extrapolated"], lod("lod95"));
    add("Index of dispersion and p", ["dispersion_index", "dispersion_p"], function (r) {
      return fmtFixed(r.dispersion_index, 2) + " (p = " + fmtSig(r.dispersion_p, 3) + ")";
    });
    add("Note", "note");
    for (const key of Object.keys(rec)) {
      if (!used.has(key)) rows.push([key, fmtRaw(rec[key])]);
    }
    return table("Result", rows, null, "out-epg-table");
  }

  function herdTables(rec) {
    const out = [];
    const c = confLabel(rec.conf) + " CI";
    if ("animals" in rec) {
      const rows = [["Animals", fmtRaw(rec.animals)], ["Positive", fmtRaw(rec.positive)]];
      if ("apparent_prevalence" in rec) {
        rows.push(["Apparent prevalence", fmtPct(rec.apparent_prevalence) +
                   (Array.isArray(rec.apparent_prevalence_ci)
                     ? " (" + c + " " + fmtRange(rec.apparent_prevalence_ci, fmtPct) + ")" : "")]);
      }
      out.push(table("Summary", rows));
    }
    const m = rec.mean;
    if (m && typeof m === "object") {
      const hi = Array.isArray(m.ci) && m.ci[1] === Infinity ? "no upper limit"
                 : (Array.isArray(m.ci) ? fmtFixed(m.ci[1], 0) : "");
      out.push(table("Mean EPG", [
        ["Mean EPG", fmtFixed(m.mean_epg, 0)],
        [c, Array.isArray(m.ci) ? fmtFixed(m.ci[0], 0) + " to " + hi : fmtRaw(m.ci)],
        ["Factor", fmtFixed(m.factor, 1)],
        ["Aggregation k", m.aggregation_k === Infinity ? "none detected"
                                                      : fmtFixed(m.aggregation_k, 2)]
      ]));
    }
    if (Array.isArray(rec.above) && rec.above.length) {
      out.push(table("Fraction of animals at or above thresholds",
        rec.above.map(function (a) {
          return [fmtG(a.threshold), fmtPct(a.lower), fmtPct(a.upper),
                  fmtFixed(a.detection_at_threshold, 2), fmtRaw(a.extrapolated),
                  fmtRaw(a.consistent)];
        }),
        ["Threshold (EPG)", "Lower", "Upper", "Detection at threshold", "Extrapolated",
         "Consistent"]));
    }
    const agg = rec.aggregation;
    if (agg && typeof agg === "object") {
      const rows = [
        ["Infected", fmtPct(agg.prevalence) + (Array.isArray(agg.prevalence_ci)
          ? " (" + fmtRange(agg.prevalence_ci, fmtPct) + ")" : "")],
        ["Mean EPG of infected", fmtFixed(agg.mean_infected_epg, 0)],
        ["Shape", fmtFixed(agg.shape, 2)]
      ];
      (agg.above || []).forEach(function (a) {
        rows.push(["True EPG >= " + fmtG(a.threshold), fmtPct(a.estimate) +
                   (Array.isArray(a.ci) ? " (" + fmtRange(a.ci, fmtPct) + ")" : "")]);
      });
      if (agg.model_check && typeof agg.model_check === "object") {
        rows.push(["Model check", (agg.model_check.ok ? "ok" : "not ok") +
                   " (goodness of fit p = " + fmtFixed(agg.model_check.gof_p, 3) + ")"]);
      }
      out.push(table("Aggregation model", rows));
    }
    return out;
  }

  /* RFC 4180: quoted fields, doubled quotes, CRLF or LF line ends. */
  function parseCsv(text) {
    const rows = [];
    let row = [];
    let field = "";
    let quoted = false;
    for (let i = 0; i < text.length; i++) {
      const ch = text.charAt(i);
      if (quoted) {
        if (ch === '"') {
          if (text.charAt(i + 1) === '"') { field += '"'; i++; } else quoted = false;
        } else field += ch;
      } else if (ch === '"') {
        quoted = true;
      } else if (ch === ",") {
        row.push(field); field = "";
      } else if (ch === "\n" || ch === "\r") {
        if (ch === "\r" && text.charAt(i + 1) === "\n") i++;
        row.push(field); field = "";
        rows.push(row); row = [];
      } else field += ch;
    }
    if (field !== "" || row.length) { row.push(field); rows.push(row); }
    return rows;
  }

  // ------------------------------------------------------------ engine client
  function devPyodideBase() {
    if (LOCAL_HOSTS.indexOf(location.hostname) === -1) return null;
    const base = new URLSearchParams(location.search).get("pyodide");
    return base && /^https?:\/\/\S+\/$/.test(base) ? base : null;
  }

  function setEngine(value) {
    state.engine = value;
    document.body.dataset.engine = value;
    updateRunButtons();
  }

  function setEngineText(text, phase) {
    $("engine-status-text").textContent = text;
    $("engine-phase").textContent = phase || "";
  }

  function startEngine(reasonText) {
    if (state.worker) state.worker.terminate();
    setEngine("loading");
    $("engine-retry").hidden = true;
    setEngineText(reasonText || LOADING_TEXT, "");
    let worker;
    try {
      worker = new Worker("assets/worker.js", { type: "module" });
    } catch (e) {
      fatal(String(e.message || e));
      return;
    }
    state.worker = worker;
    worker.onmessage = function (event) { onWorkerMessage(worker, event.data); };
    worker.onerror = function (event) {
      event.preventDefault();
      onWorkerCrash(worker, event.message);
    };
    worker.postMessage({ id: state.nextId++, type: "init", pyodideBase: devPyodideBase(),
                         config: { PYODIDE_VERSION: CONFIG.PYODIDE_VERSION,
                                   FALLBACK_VERSION: CONFIG.FALLBACK_VERSION } });
  }

  function fatal(message) {
    setEngine("error");
    setEngineText("The Python engine could not be started: " + message.replace(/\.$/, "") +
                  ". Check your connection (the engine files come from cdn.jsdelivr.net) " +
                  "and reload.", "");
    $("engine-retry").hidden = false;
  }

  function onWorkerMessage(worker, msg) {
    if (worker !== state.worker) return;
    if (msg.type === "status") {
      if (msg.phase === "ready") {
        state.engineInfo = msg;
        setEngineText("The Python engine is ready.", "");
        const how = msg.fallback ? "(PyPI release)" : "(built from the repository)";
        $("footer-version").textContent = "mcmaster-epg " + msg.version + " " + how +
          " · Pyodide " + CONFIG.PYODIDE_VERSION + " · Python " + msg.python;
        $("cite-version").textContent = msg.version;
        const banner = $("fallback-banner");
        if (msg.fallback) {
          banner.textContent = "This page is running the PyPI release " + msg.version +
            " because the build from the repository could not be loaded.";
          banner.hidden = false;
        } else {
          banner.hidden = true;
        }
        setEngine("ready");
      } else if (state.engine === "loading") {
        $("engine-phase").textContent = msg.text || "";
      }
    } else if (msg.type === "result") {
      const pending = state.pending;
      if (pending && pending.id === msg.id) {
        state.pending = null;
        pending.resolve(msg);
      }
    } else if (msg.type === "fatal") {
      const pending = state.pending;
      state.pending = null;
      if (pending) pending.reject({ kind: "crash" });
      fatal(msg.message || "unknown error");
    }
  }

  function onWorkerCrash(worker, message) {
    if (worker !== state.worker) return;
    const pending = state.pending;
    state.pending = null;
    if (state.engine !== "ready" && !pending) {
      fatal(message || "the engine stopped while starting");
      return;
    }
    if (pending) pending.reject({ kind: "crash" });
    startEngine("The engine stopped unexpectedly (probably out of memory). Restarting...");
  }

  function callEngine(msg) {
    return new Promise(function (resolve, reject) {
      msg.id = state.nextId++;
      state.pending = { id: msg.id, resolve: resolve, reject: reject };
      state.worker.postMessage(msg);
    });
  }

  function stopJob() {
    if (!state.busy) return;
    const pending = state.pending;
    state.pending = null;
    if (state.worker) state.worker.terminate();
    state.worker = null;
    if (pending) pending.reject({ kind: "stopped" });
    startEngine("Stopped. Restarting the engine...");
  }

  function updateRunButtons() {
    const ready = state.engine === "ready";
    TOOLS.forEach(function (tool) {
      const btn = $("run-" + tool);
      if (!btn) return;
      btn.setAttribute("aria-disabled", ready && !state.busy ? "false" : "true");
      btn.textContent = ready ? "Run" : "Waiting for the engine";
    });
  }

  function setBusy(tool, busy) {
    state.busy = busy;
    state.runningTool = busy ? tool : null;
    const stop = $("stop");
    const bar = $("job-bar");
    if (busy) {
      state.startedAt = performance.now();
      const tick = function () {
        const s = Math.floor((performance.now() - state.startedAt) / 1000);
        $("status-" + tool).textContent = "Running... " + s + " s";
        $("job-bar-text").textContent = "Running " + tool + "... " + s + " s";
      };
      tick();
      state.timer = setInterval(tick, 1000);
      stop.hidden = false;
      bar.hidden = false;
    } else {
      clearInterval(state.timer);
      state.timer = null;
      stop.hidden = true;
      bar.hidden = true;
    }
    updateRunButtons();
  }

  // ------------------------------------------------------------ running a tool
  async function runTool(tool) {
    if (state.engine !== "ready") {
      $("status-" + tool).textContent = "Waiting for the engine";
      return;
    }
    if (state.busy) return;
    clearFieldErrors(tool);
    clearOutput(tool);
    let request;
    if (tool === "sequential") {
      const c = collectSequential();
      if (c.errors.length) { showFieldErrors(tool, c.errors); return; }
      request = { type: "sequential", params: c.params };
    } else {
      const built = await buildArgv(tool);
      if (built.errors.length) { showFieldErrors(tool, built.errors); return; }
      if (state.engine !== "ready" || state.busy) return;
      request = { type: "cli", argv: built.argv, files: built.files, outputs: built.outputs };
    }
    setBusy(tool, true);
    try {
      const first = await callEngine(request);
      const res = first.result;
      await handleResult(tool, request, res);
      const secs = (performance.now() - state.startedAt) / 1000;
      setBusy(tool, false);
      $("status-" + tool).textContent = (res.exit === 0 ? "Done in " : "Finished with an error in ") +
                                        secs.toFixed(1) + " s";
    } catch (e) {
      setBusy(tool, false);
      if (e && e.kind === "stopped") {
        $("status-" + tool).textContent = "Stopped.";
      } else if (e && e.kind === "crash") {
        $("status-" + tool).textContent = "";
        showMessage(tool, "The engine stopped unexpectedly (probably out of memory). " +
                          "Restarting...");
      } else {
        $("status-" + tool).textContent = "";
        showMessage(tool, "error: " + String(e && e.message ? e.message : e));
      }
    }
  }

  async function handleResult(tool, request, res) {
    const card = ["lod", "plan", "survey", "profile", "sequential"].indexOf(tool) !== -1;
    showText(tool, res.stdout, card);
    if (res.exit !== 0) {
      showError(tool, res);
      return;
    }
    showWarnings(tool, res.stderr);
    const tables = $("out-" + tool + "-tables");
    if (tool === "epg" || tool === "herd") {
      const wantsJson = $(tool + "-json").checked;
      const wantsTable = tool === "epg" || $("herd-tables").checked;
      let jsonText = null;
      if (wantsJson) {
        jsonText = res.stdout;
      } else if (wantsTable) {
        const second = await callEngine({ type: "cli", argv: request.argv.concat(["--json"]),
                                          files: request.files, outputs: [] });
        if (second.result.exit === 0) jsonText = second.result.stdout;
      }
      if (jsonText !== null) {
        let rec = null;
        try { rec = parseJson(jsonText); } catch (e) { rec = null; }
        if (rec && typeof rec === "object") {
          if (tool === "epg") tables.appendChild(epgTable(rec));
          else if (wantsJson || wantsTable) herdTables(rec).forEach(function (t) {
            tables.appendChild(t);
          });
          setDownload("dl-" + tool + "-json", "result.json", jsonText, "application/json");
        }
      }
    } else if (tool === "batch") {
      const rows = parseCsv(res.stdout).filter(function (r) {
        return !(r.length === 1 && r[0] === "");
      });
      if (rows.length) {
        const wrap = table("Results", rows.slice(1), rows[0], "out-batch-table");
        tables.appendChild(wrap);
      }
      tables.appendChild(h("details", { className: "csv-text" }, [
        h("summary", { text: "CSV text" }), h("pre", { tabindex: "0", text: res.stdout })
      ]));
      $("out-batch-text").hidden = true;
      setDownload("dl-batch-csv", "results.csv", res.stdout, "text/csv;charset=utf-8");
    } else if (tool === "calibrate" || tool === "profile") {
      const files = res.files || {};
      if (files["profile.json"] !== undefined) {
        state.lastProfile[tool] = files["profile.json"];
        setDownload("dl-" + tool + "-profile", "profile.json", files["profile.json"],
                    "application/json");
        $("use-profile-" + tool).hidden = false;
      }
      if (tool === "calibrate" && files["report.md"] !== undefined) {
        $("out-calibrate-report").textContent = files["report.md"];
        $("calibrate-report-wrap").hidden = false;
        setDownload("dl-calibrate-report", "report.md", files["report.md"],
                    "text/markdown;charset=utf-8");
      }
    }
  }

  // ------------------------------------------------------------ session profile
  function useProfile(tool) {
    const text = state.lastProfile[tool];
    if (text === undefined) return;
    let name = "profile.json";
    try {
      const parsed = parseJson(text);
      if (parsed && parsed.name) name = String(parsed.name);
    } catch (e) { /* keep the file name */ }
    state.sessionProfile = { name: name, text: text };
    $("use-profile-" + tool + "-note").hidden = false;
    TOOLS.forEach(function (t) {
      if (!$(t + "-profile-session-wrap")) return;
      const input = $(t + "-profile");
      if (!(input.files && input.files.length)) setChecked(t + "-profile-source", "session");
    });
    refreshSessionProfile();
  }

  function clearSessionProfile() {
    state.sessionProfile = null;
    refreshSessionProfile();
  }

  function refreshSessionProfile() {
    const box = $("session-profile");
    if (state.sessionProfile) {
      $("session-profile-text").textContent = "Profile in use: " + state.sessionProfile.name;
      box.hidden = false;
    } else {
      box.hidden = true;
    }
    TOOLS.forEach(function (t) {
      if (FORMS[t]) { updateMethodVisibility(t); updateCommand(t); }
    });
  }

  // ------------------------------------------------------------ examples
  function setOverride(fieldId, name, text) {
    state.fileOverrides[fieldId] = { name: name, text: text };
    const input = $(fieldId);
    input.value = "";
    $(fieldId + "-loaded-text").textContent = "Loaded: " + name;
    $(fieldId + "-loaded").hidden = false;
  }

  function clearOverride(fieldId) {
    delete state.fileOverrides[fieldId];
    const loaded = $(fieldId + "-loaded");
    if (loaded) loaded.hidden = true;
  }

  async function loadSpikedExample() {
    const id = "calibrate-csv";
    try {
      const response = await fetch("examples/spiked_example.csv");
      if (!response.ok) throw new Error("HTTP " + response.status);
      setOverride(id, "spiked_example.csv", await response.text());
      clearFieldErrors("calibrate");
    } catch (e) {
      showFieldErrors("calibrate", [{ id: id,
        message: "The example file could not be loaded (" + e.message + ")." }]);
    }
    updateCommand("calibrate");
  }

  function resetForm(tool) {
    const form = $("form-" + tool);
    form.reset();
    form.querySelectorAll('input[type="file"]').forEach(function (input) {
      clearOverride(input.id);
    });
    if (tool === "sequential") {
      state.seqMode = null;
      state.seqConf = null;
      updateSequentialVisibility();
    } else {
      state["prevFactor-" + tool] = null;
      document.querySelectorAll('input[name="' + tool + '-factor-source"]').forEach(function (r) {
        r.disabled = false;
      });
      if (state.sessionProfile) setChecked(tool + "-profile-source", "session");
      updateMethodVisibility(tool);
    }
    clearFieldErrors(tool);
  }

  async function fillExample(tool) {
    resetForm(tool);
    if (tool === "sequential") {
      setChecked("sequential-mode", "record");
      updateSequentialVisibility();
      $("sequential-record_stage").value = "2";
      $("sequential-count").value = "12";
      $("sequential-species").value = "ascaris_suum";
      $("sequential-matrix").value = "pig";
      updateCommand(tool);
      return;
    }
    const ex = EXAMPLES[tool] || {};
    if (ex.factor) setChecked(tool + "-factor-source", ex.factor);
    if (ex.loss) setChecked(tool + "-loss-source", ex.loss);
    for (const [key, value] of Object.entries(ex)) {
      if (key === "factor" || key === "loss") continue;
      const el = $(tool + "-" + key);
      if (el) el.value = value;
    }
    updateMethodVisibility(tool);
    if (tool === "batch") setOverride("batch-csv", "samples_example.csv", BATCH_EXAMPLE);
    if (tool === "calibrate") await loadSpikedExample();
    updateCommand(tool);
  }

  // ------------------------------------------------------------ navigation
  function showTool(tool, focus) {
    state.current = tool;
    TOOLS.forEach(function (t) {
      $("tool-" + t).hidden = t !== tool;
      const link = document.querySelector('nav a[href="#' + t + '"]');
      if (link) {
        if (t === tool) link.setAttribute("aria-current", "page");
        else link.removeAttribute("aria-current");
      }
    });
    if (focus) $("h-" + tool).focus();
  }

  function route(focus) {
    const name = location.hash.replace(/^#/, "");
    if (TOOLS.indexOf(name) !== -1) showTool(name, focus);
    else showTool(state.current, false);
  }

  // ------------------------------------------------------------ wiring
  function wireTool(tool) {
    const form = $("form-" + tool);
    form.addEventListener("submit", function (event) {
      event.preventDefault();
      runTool(tool);
    });
    const refresh = function (event) {
      if (event && event.target && event.target.type === "file" && event.target.files.length) {
        clearOverride(event.target.id);
      }
      if (tool === "sequential") {
        if (event && event.target && event.target.id === "sequential-confidence") {
          state.seqConf = event.target.value;
        }
        updateSequentialVisibility();
      } else updateMethodVisibility(tool);
      updateCommand(tool);
    };
    form.addEventListener("input", refresh);
    form.addEventListener("change", refresh);
    $("example-" + tool).addEventListener("click", function () { fillExample(tool); });
    $("copy-" + tool).addEventListener("click", function () {
      const text = $("cmd-" + tool).textContent;
      const btn = $("copy-" + tool);
      const done = function (ok) {
        btn.textContent = ok ? "Copied" : "Select and copy";
        setTimeout(function () { btn.textContent = "Copy"; }, 1500);
      };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(function () { done(true); },
                                                 function () { done(false); });
      } else {
        done(false);
      }
    });
    form.querySelectorAll(".loaded .link-button").forEach(function (btn) {
      btn.addEventListener("click", function () {
        clearOverride(btn.id.replace(/-loaded-clear$/, ""));
        updateCommand(tool);
      });
    });
  }

  function init() {
    TOOLS.forEach(function (tool) {
      if (tool === "sequential") renderSequential();
      else renderTool(tool);
      wireTool(tool);
    });
    TOOLS.forEach(function (tool) {
      if (tool === "sequential") {
        if (event && event.target && event.target.id === "sequential-confidence") {
          state.seqConf = event.target.value;
        }
        updateSequentialVisibility();
      } else updateMethodVisibility(tool);
      updateCommand(tool);
    });
    $("batch-csv-load-example").addEventListener("click", function () {
      setOverride("batch-csv", "samples_example.csv", BATCH_EXAMPLE);
      clearFieldErrors("batch");
      updateCommand("batch");
    });
    $("calibrate-csv-load-example").addEventListener("click", loadSpikedExample);
    ["dl-epg-json", "dl-herd-json", "dl-batch-csv", "dl-calibrate-profile",
     "dl-calibrate-report", "dl-profile-profile"].forEach(function (id) {
      $(id).addEventListener("click", function () { download(id); });
    });
    $("use-profile-calibrate").addEventListener("click", function () { useProfile("calibrate"); });
    $("use-profile-profile").addEventListener("click", function () { useProfile("profile"); });
    $("session-profile-clear").addEventListener("click", clearSessionProfile);
    $("stop").addEventListener("click", stopJob);
    $("engine-retry").addEventListener("click", function () { startEngine(); });
    $("skip-link").addEventListener("click", function (event) {
      event.preventDefault();
      $("h-" + state.current).focus();
    });
    window.addEventListener("hashchange", function () { route(true); });
    route(false);
    updateRunButtons();
    startEngine();
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
