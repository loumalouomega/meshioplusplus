# meshioplusplus-gui

Desktop GUI for [meshio++](https://github.com/loumalouomega/meshioplusplus): a PySide6 window with a VTK viewport and an embedded IPython console. Every action in the window is a Python command run in the console's namespace, so a session can be saved as a macro and replayed, with or without a window.

```sh
pip install meshioplusplus[gui]
meshioplusplus-gui part.vtu
meshioplusplus-gui part.vtu --macro clean_and_remesh.py --headless
```

For parametric solid editing, install `pip install "meshioplusplus-gui[cad]"`. Select **CAD → New** or **CAD → Import**. Save a `.mppcad` file to retain editable features, or export the current shape as STEP or BREP.

See the [GUI documentation](https://github.com/loumalouomega/meshioplusplus/blob/master/doc/gui.md).
