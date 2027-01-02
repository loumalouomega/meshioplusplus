"""The bundled single-file browser viewer and notebook widget.

``viewer.html`` and ``widget.js`` are generated output, not source: they are the
results of ``cd src/viewer && npm run build:embed`` and ``npm run build:widget``,
copied here. See ``src/viewer/README.md``
for how to regenerate it and why it carries no WebAssembly.

This is a package rather than a bare data directory so that the files travel
with ``[tool.scikit-build] wheel.packages`` and linters do not treat the
directory as stray.
"""
