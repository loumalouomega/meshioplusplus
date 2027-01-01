# Download

Prebuilt **Desktop GUI** applications and Python-free **Native CLI** binaries are published on [GitHub Releases](https://github.com/loumalouomega/meshioplusplus/releases/latest) for every tagged release (`v*`).

All binaries below are built directly by [`.github/workflows/cli.yml`](https://github.com/loumalouomega/meshioplusplus/blob/master/.github/workflows/cli.yml) and smoke-tested on fresh runners before publishing.

<style>
.mio-dl-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(230px, 1fr));
  gap: 1rem;
  margin: 1.25rem 0 1.75rem;
}
.mio-dl-card {
  display: flex;
  flex-direction: column;
  gap: 0.65rem;
  padding: 1.15rem 1.25rem;
  border: 1px solid var(--vp-c-divider);
  border-radius: 12px;
  background: var(--vp-c-bg-soft);
}
.mio-dl-head {
  display: flex;
  align-items: center;
  gap: 0.7rem;
}
.mio-os-icon {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  width: 40px;
  height: 40px;
  border-radius: 10px;
  background: var(--vp-c-bg);
  border: 1px solid var(--vp-c-divider);
  flex-shrink: 0;
}
.mio-os-icon img {
  width: 24px;
  height: 24px;
}
.dark .mio-os-icon img {
  filter: invert(1);
}
.mio-dl-title {
  font-weight: 600;
  font-size: 1.05rem;
  line-height: 1.2;
}
.mio-dl-sub {
  font-size: 0.85rem;
  color: var(--vp-c-text-2);
}
.mio-dl-asset {
  font-family: var(--vp-font-family-mono);
  font-size: 0.8rem;
  color: var(--vp-c-text-2);
  word-break: break-all;
}
.mio-dl-links {
  display: flex;
  flex-wrap: wrap;
  gap: 0.5rem;
  margin-top: auto;
}
.mio-dl-btn {
  display: inline-flex;
  align-items: center;
  padding: 0.4rem 0.85rem;
  border-radius: 8px;
  font-size: 0.88rem;
  font-weight: 500;
  text-decoration: none !important;
  border: 1px solid var(--vp-c-brand-1);
  color: var(--vp-c-brand-1) !important;
  background: var(--vp-c-bg);
  transition: background 0.15s, color 0.15s;
}
.mio-dl-btn:hover {
  background: var(--vp-c-brand-1);
  color: #fff !important;
}
</style>

## Desktop GUI

Standalone desktop application built with PySide6 and VTK — no Python installation required.

<div class="mio-dl-grid">
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-linux.svg" alt="Linux icon" /></span>
      <div>
        <div class="mio-dl-title">Linux</div>
        <div class="mio-dl-sub">x86_64 · AppImage</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-gui-&lt;version&gt;-linux-x86_64.AppImage</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">Download .AppImage</a>
    </div>
  </div>
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-macos.svg" alt="macOS icon" /></span>
      <div>
        <div class="mio-dl-title">macOS</div>
        <div class="mio-dl-sub">arm64 (Apple Silicon) · DMG</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-gui-&lt;version&gt;-macos-arm64.dmg</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">Download .dmg</a>
    </div>
  </div>
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-windows.svg" alt="Windows icon" /></span>
      <div>
        <div class="mio-dl-title">Windows</div>
        <div class="mio-dl-sub">x86_64 · Standalone EXE</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-gui-&lt;version&gt;-windows-x86_64.exe</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">Download .exe</a>
    </div>
  </div>
</div>

::: tip Running unsigned GUI packages
Native GUI release packages are currently unsigned. On **Linux**, run `chmod +x meshioplusplus-gui-*.AppImage` before launching. On **macOS**, drag `meshioplusplus-gui.app` to Applications and right-click → **Open** (or clear quarantine with `xattr -dr com.apple.quarantine /Applications/meshioplusplus-gui.app`). On **Windows**, click **More info → Run anyway** if SmartScreen prompts. Signing and package-manager submission are [not planned](./roadmap_details/non_goals.md) until certificates are available.
:::

## Native CLI

Python-free native `meshioplusplus` binary with the shared C++ format registry, pipeline engine, and terminal viewer.

<div class="mio-dl-grid">
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-linux.svg" alt="Linux icon" /></span>
      <div>
        <div class="mio-dl-title">Linux</div>
        <div class="mio-dl-sub">x86_64 &amp; arm64 · tar.gz</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-cli-&lt;version&gt;-linux-x86_64.tar.gz<br/>meshioplusplus-cli-&lt;version&gt;-linux-aarch64.tar.gz</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">x86_64 .tar.gz</a>
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">arm64 .tar.gz</a>
    </div>
  </div>
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-macos.svg" alt="macOS icon" /></span>
      <div>
        <div class="mio-dl-title">macOS</div>
        <div class="mio-dl-sub">Universal (arm64 + x86_64) · tar.gz</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-cli-&lt;version&gt;-macos-universal.tar.gz</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">Universal .tar.gz</a>
    </div>
  </div>
  <div class="mio-dl-card">
    <div class="mio-dl-head">
      <span class="mio-os-icon"><img src="/icons/os-windows.svg" alt="Windows icon" /></span>
      <div>
        <div class="mio-dl-title">Windows</div>
        <div class="mio-dl-sub">x86_64 · ZIP archive</div>
      </div>
    </div>
    <div class="mio-dl-asset">meshioplusplus-cli-&lt;version&gt;-windows-x86_64.zip</div>
    <div class="mio-dl-links">
      <a class="mio-dl-btn" href="https://github.com/loumalouomega/meshioplusplus/releases/latest">x86_64 .zip</a>
    </div>
  </div>
</div>

### Netgen, MMG and Polyscope

The executables link OpenCASCADE, but neither the LGPL meshers nor anything that needs OpenGL. `meshioplusplus-cli-plugins-<version>-<platform>`, in the same release and for the same four platforms, holds Netgen (`tetrahedralize --backend netgen`) and MMG (`adapt`, `discretize-levelset`, `mesh-domain`) and Polyscope (the window of `view`) as [plugins](./cli.md#provider-plugins): unpack it anywhere and set `MESHIOPLUSPLUS_PLUGIN_PATH` to the folder.

### C library for the language bindings

`meshioplusplus-c-<version>-<platform>`, from v24 on in the same release and for the same four platforms, is the [C library](./c_api.md) that the [Fortran](./fortran.md), [Julia](./julia.md), [R](./r.md), [Octave and MATLAB](./octave.md) and [Rust](./rust.md) bindings use, as an install prefix (`include`, `lib`, and `bin` on Windows) that works wherever it is unpacked. It needs nothing else installed: OpenCASCADE and zlib are inside, and on Linux and Windows the C++ runtime too. Like the executables it is built without HDF5, netCDF and threads, so the formats that need those (CGNS, Exodus, MED, VTKHDF, the HDF form of XDMF) want a [build from source](./c_api.md). The folder's `README.md` says what to set for each language.

### Quick check after extracting

```sh
# Linux / macOS
tar xzf meshioplusplus-cli-[0-9]*-linux-x86_64.tar.gz
./meshioplusplus-cli-[0-9]*/meshioplusplus --version

# Windows (PowerShell)
Expand-Archive meshioplusplus-cli-[0-9]*-windows-x86_64.zip -DestinationPath .
.\meshioplusplus-cli-[0-9]*\meshioplusplus.exe --version
```

See the [CLI reference](./cli.md) for all verbs and pipeline options, and the [Desktop GUI guide](./gui.md) for workspace features.

## Other ways to install

- **Python package:** `pip install meshioplusplus` (add `[gui]` for the desktop application, or `[all]` for optional format dependencies); see [Installation](./installation.md).
- **All release versions & checksums:** [GitHub Releases](https://github.com/loumalouomega/meshioplusplus/releases).
- **Browser viewer / WebAssembly:** open the hosted [Viewer](/viewer/) or see [WebAssembly / JavaScript](./wasm.md).
- **Blender & ParaView:** see [Blender add-on](./blender.md) and [ParaView plugin](./paraview_plugin.md).

---

*The platform icons on this page are original generic geometric icons created for meshio++ (MIT License) rather than trademarked vendor logos. Linux, macOS, and Windows are trademarks of their respective owners.*
