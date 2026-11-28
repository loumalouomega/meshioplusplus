# meshioplusplus-manifold

The Manifold add-on for [meshio++](https://github.com/loumalouomega/meshioplusplus). It registers [Manifold](https://github.com/elalish/manifold) (Apache-2.0) as the surface boolean provider of the base wheel's shared core, which gives `mesh_boolean` its union, difference and intersection of closed, oriented triangle surfaces.

```
pip install "meshioplusplus[manifold]"
```

The add-on is pinned to the exact base version and is licensed `MIT AND Apache-2.0`; Manifold is linked statically, built by `build/build-manifold.sh` from the pin in `build/deps-pins.sh`, and its licence (`LICENSE-MANIFOLD`) ships in the wheel. See `doc/mesh_boolean.md` in the repository.
