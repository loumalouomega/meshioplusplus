---
layout: home

hero:
  name: meshio++
  text: I/O and operations for many mesh formats
  tagline: One unified mesh data model, more than a hundred file formats, mesh and data operations, a fast C++ core with pure-Python fallbacks, and eight language surfaces over it.
  image:
    src: /logo-icon.svg
    alt: meshio++
  actions:
    - theme: brand
      text: Download
      link: /download
    - theme: alt
      text: Quickstart
      link: /quickstart
    - theme: alt
      text: Architecture
      link: /architecture
    - theme: alt
      text: Supported formats
      link: /formats
    - theme: alt
      text: GitHub
      link: https://github.com/loumalouomega/meshioplusplus

features:
  - icon: 🗂️
    title: More than 100 formats
    details: Read and write the formats of solvers, mesh generators and viewers — VTK, VTU, XDMF, Gmsh, MED, Exodus, CGNS, Abaqus, Nastran, UNV, OpenFOAM, GiD, COMSOL, FLUX and more — through a single API, with per-format options where the format has them.
    link: /formats
  - icon: 🧩
    title: One data model
    details: A single Mesh (points, cell blocks, point and cell data, field data, named regions of points, cells or sides) bridges every format, so conversion is one call and a group survives the round trip.
    link: /mesh_data_model
  - icon: ⚡
    title: Fast C++ core, Python fallbacks
    details: A C++20 core behind a pybind11 extension with zero-copy numpy at the I/O boundary, optional HDF5, netCDF and compression codecs, and a pure-Python reference implementation for every format.
    link: /architecture
  - icon: 🛠️
    title: Mesh and data operations
    details: Quality, skin and surface extraction, reordering, cleaning, cropping, splitting, partitioning, refinement and coarsening, decimation, remeshing, smoothing, slicing, isosurfaces, gradients, interpolation, curvature, normals, repair, shrinkwrap, Sobolev deformation and tensor invariants, on every surface.
    link: /architecture#the-operations-layer
  - icon: 🌐
    title: Eight language surfaces
    details: Python, a pure-C99 API with a versioned ABI, Fortran, Julia, R, Octave/MATLAB, Rust and a WebAssembly package, plus an installable C++ API and a single-header build, all over the same core and the same format registry.
    link: /c_api
  - icon: ⌨️
    title: Two CLIs and a pipeline engine
    details: A Python CLI and a Python-free native binary with the same verbs, a declarative settings.json pipeline that every surface runs, and a sequence driver for transient, multi-file datasets.
    link: /cli
  - icon: 👁️
    title: Viewers, Blender, ParaView
    details: A browser viewer and dataset manager on the WebAssembly build, a Polyscope desktop viewer, a Blender 4.2+ add-on and a ParaView reader plugin.
    link: /viewer
  - icon: 🖥️
    title: Desktop GUI
    details: A PySide6 + VTK application with a ribbon, linked split views, problem set-up and solver-case export, selection sets, an assistant and an IPython console. Every action is a replayable session line.
    link: /gui
  - icon: 🤖
    title: Built for agents and ML
    details: An MCP server exposing every operation as a file-path-based tool, zero-copy interop with PyVista, trimesh, Arrow and pandas, DLPack and CuPy handoff, graph and feature-matrix export, and a PhysicsNeMo adapter.
    link: /mcp
---

## What is meshio++?

meshio++ reads and writes unstructured mesh files. It supports 89 formats through one unified [data model](./mesh_data_model.md), so you can convert between any of them and run the same operations on the result, from the command line or from Python:

```python
import meshioplusplus

mesh = meshioplusplus.read("input.msh")   # format inferred from the extension
mesh.write("output.vtu")
```

```sh
meshioplusplus convert input.msh output.vtu
meshioplusplus info input.xdmf
```

Under the Python API sits one C++ core with the language surfaces on top of it, and the tools — CLIs, viewers, an MCP server, a Blender add-on — are built on those surfaces:

![meshio++ architecture: one C++ core, the language surfaces over it, and the tools built on them](/diagrams/architecture.svg)

See the [Quickstart](./quickstart.md) to get going, the [Architecture](./architecture.md) page for the map, the [Supported formats](./formats.md) table for the full list and per-format options, and the [CLI reference](./cli.md) for the command-line tools.

<style>
.mio-home-dl {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(210px, 1fr));
  gap: 0.9rem;
  margin: 1rem 0 1.25rem;
}
.mio-home-dl-card {
  display: flex;
  align-items: center;
  gap: 0.75rem;
  padding: 0.9rem 1.05rem;
  border: 1px solid var(--vp-c-divider);
  border-radius: 12px;
  background: var(--vp-c-bg-soft);
  text-decoration: none !important;
  color: var(--vp-c-text-1) !important;
  transition: border-color 0.15s;
}
.mio-home-dl-card:hover {
  border-color: var(--vp-c-brand-1);
}
.mio-home-dl-icon {
  display: inline-flex;
  align-items: center;
  justify-content: center;
  width: 38px;
  height: 38px;
  border-radius: 9px;
  background: var(--vp-c-bg);
  border: 1px solid var(--vp-c-divider);
  flex-shrink: 0;
}
.mio-home-dl-icon img {
  width: 22px;
  height: 22px;
}
.dark .mio-home-dl-icon img {
  filter: invert(1);
}
.mio-home-dl-name {
  font-weight: 600;
  line-height: 1.25;
}
.mio-home-dl-meta {
  font-size: 0.82rem;
  color: var(--vp-c-text-2);
}
</style>

## Download

Grab the latest standalone **Desktop GUI** and Python-free **Native CLI** binaries from [GitHub Releases](https://github.com/loumalouomega/meshioplusplus/releases/latest) (see the full [Download page](./download.md) for checksums, asset names, and launch notes):

<div class="mio-home-dl">
  <a class="mio-home-dl-card" href="./download#desktop-gui">
    <span class="mio-home-dl-icon"><img src="/icons/os-linux.svg" alt="Linux icon" /></span>
    <span>
      <div class="mio-home-dl-name">Linux</div>
      <div class="mio-home-dl-meta">GUI: .AppImage · CLI: .tar.gz</div>
    </span>
  </a>
  <a class="mio-home-dl-card" href="./download#desktop-gui">
    <span class="mio-home-dl-icon"><img src="/icons/os-macos.svg" alt="macOS icon" /></span>
    <span>
      <div class="mio-home-dl-name">macOS</div>
      <div class="mio-home-dl-meta">GUI: .dmg · CLI: .tar.gz</div>
    </span>
  </a>
  <a class="mio-home-dl-card" href="./download#desktop-gui">
    <span class="mio-home-dl-icon"><img src="/icons/os-windows.svg" alt="Windows icon" /></span>
    <span>
      <div class="mio-home-dl-name">Windows</div>
      <div class="mio-home-dl-meta">GUI: .exe · CLI: .zip</div>
    </span>
  </a>
</div>

