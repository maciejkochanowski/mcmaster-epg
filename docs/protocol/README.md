# Protocol sources

`protocol.toml` is the single source of the protocol: metadata, text, steps, tables and figure captions. `PROTOCOL.md`, `../../web/protocol.html` and `figures/*.svg` are built from it and committed; do not edit them by hand. Every output shown in the protocol is captured from a run of the package (`outputs/`; commands, exit codes and versions in `outputs/MANIFEST.json`).

From the repository root, with Python 3.11 or later:

```bash
python docs/protocol/tools/capture_outputs.py                        # run every example again, write outputs/
python docs/protocol/tools/build_protocol.py                         # write PROTOCOL.md and web/protocol.html
python docs/protocol/tools/build_protocol.py --deposit dist-protocol # protocols.io package (.docx, step texts, PNG figures)
```

`--check` makes the first two compare instead of write. The deposit package needs python-docx and a Chromium-based browser and is not committed.

Licence: protocol text and figures CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); software MIT (`../../LICENSE`).
