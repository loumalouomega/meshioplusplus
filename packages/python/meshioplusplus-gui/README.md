# meshioplusplus-gui

Desktop GUI for [meshio++](https://github.com/loumalouomega/meshioplusplus): a PySide6 window with a VTK viewport and an embedded IPython console. Every action in the window is a Python command run in the console's namespace, so a session can be saved as a macro and replayed, with or without a window.

```sh
pip install meshioplusplus[gui]
meshioplusplus-gui part.vtu
meshioplusplus-gui part.vtu --macro clean_and_remesh.py --headless
```

For parametric solid editing, install `pip install "meshioplusplus-gui[cad]"`. Select **CAD → New** or **CAD → Import**. Save a `.mppcad` file to retain editable features, or export the current shape as STEP or BREP.

For the [assistant](https://github.com/loumalouomega/meshioplusplus/blob/master/doc/gui.md#the-assistant), a chat about the open meshes on Claude or an OpenAI-compatible endpoint, install `pip install "meshioplusplus-gui[assistant]"`.

See the [GUI documentation](https://github.com/loumalouomega/meshioplusplus/blob/master/doc/gui.md).

## Offline help

**Help → Documentation** opens the bundled VitePress site in your browser. Keep the desktop running while browsing. The web viewer and Doxygen reference are hosted separately.

Building a wheel or source archive from this checkout requires Node.js and npm. The build runs `npm install` in `doc/` when VitePress is missing and then `npm run docs:build`. Published source archives already include the site. Wheel users need no JavaScript build tools. Editable checkouts without bundled help use the published site.
