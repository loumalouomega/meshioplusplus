"""Connector elements (springs, dampers, rigid links), their solver
representations and a dependent-DOF conflict check (Qt-free)."""

from dataclasses import dataclass, field

import numpy as np

KINDS = ("spring", "damper", "rigid")
DOFS = ("ux", "uy", "uz", "rx", "ry", "rz")


@dataclass
class Connector:
    name: str
    kind: str
    nodes: tuple  # (a, b) node ids; b may repeat a reference point
    basis: tuple = ((1, 0, 0), (0, 1, 0), (0, 0, 1))  # local x, y, z in global
    released: tuple = ()  # DOF names the connector does not transmit
    value: float = 0.0  # stiffness or damping per transmitted translation
    stage: int = 0
    notes: dict = field(default_factory=dict)

    def validate(self):
        if self.kind not in KINDS:
            raise ValueError(f"unknown connector kind {self.kind!r}")
        if len(self.nodes) != 2 or self.nodes[0] == self.nodes[1]:
            raise ValueError("a connector joins two different nodes")
        bad = [d for d in self.released if d not in DOFS]
        if bad:
            raise ValueError(f"unknown degree of freedom {bad[0]!r}")
        if self.kind != "rigid" and self.value <= 0:
            raise ValueError("a spring or damper needs a positive value")
        b = np.asarray(self.basis, float)
        if b.shape != (3, 3) or not np.allclose(b @ b.T, np.eye(3), atol=1e-6):
            raise ValueError("the local basis must be orthonormal")
        return self

    def transmitted(self):
        """DOFs the connector couples, in the local basis."""
        return [d for d in DOFS if d not in self.released]


def solver_card(conn, solver="calculix"):
    """How a solver represents the connector, as input-deck text."""
    conn.validate()
    a, b = conn.nodes
    if conn.kind == "rigid":
        if solver == "calculix":
            return f"*RIGID BODY, NSET=RB_{conn.name}, REF NODE={a}\n{b}"
        if solver == "abaqus":
            return f"*MPC\nBEAM, {a}, {b}"
        raise ValueError(f"no {solver!r} representation")
    axes = [i for i, d in enumerate(DOFS[:3]) if d not in conn.released]
    if solver == "calculix":
        key = "*SPRING" if conn.kind == "spring" else "*DASHPOT"
        lines = [
            f"*ELEMENT, TYPE={'SPRING2' if conn.kind == 'spring' else 'DASHPOTA'}"
            f", ELSET=C_{conn.name}",
            f"1, {a}, {b}",
        ]
        for ax in axes:
            lines += [
                f"{key}, ELSET=C_{conn.name}",
                f"{ax + 1}, {ax + 1}",
                f"{conn.value:g}",
            ]
        return "\n".join(lines)
    if solver == "abaqus":
        beh = "SPRING" if conn.kind == "spring" else "DASHPOT"
        lines = [
            f"*ELEMENT, TYPE=CONN3D2, ELSET=C_{conn.name}",
            f"1, {a}, {b}",
            f"*CONNECTOR SECTION, ELSET=C_{conn.name}",
            "CARTESIAN",
        ]
        for ax in axes:
            lines += [
                f"*CONNECTOR BEHAVIOR, NAME={conn.name}_{DOFS[ax]}",
                (
                    f"*CONNECTOR ELASTICITY, COMPONENT={ax + 1}"
                    if beh == "SPRING"
                    else f"*CONNECTOR DAMPING, COMPONENT={ax + 1}"
                ),
                f"{conn.value:g}",
            ]
        return "\n".join(lines)
    raise ValueError(f"no {solver!r} representation")


def dof_graph(connectors):
    """Edges ``(node_a, node_b, connector_name)`` of the dependency graph."""
    return [(c.nodes[0], c.nodes[1], c.name) for c in connectors]


def conflicts(connectors, restraints=None):
    """Problems among connectors: duplicate attachments and conflicting
    DOFs.

    ``restraints`` maps node id -> set of fixed DOF names.  A rigid link that
    couples a restrained DOF of both ends, two rigid links on the same pair
    and a node that is the dependent end of several rigid links are flagged.
    Returns a list of ``(kind, connector names, detail)``.
    """
    out = []
    pairs = {}
    for c in connectors:
        c.validate()
        pairs.setdefault(frozenset(c.nodes), []).append(c)
    for pair, group in pairs.items():
        if len(group) > 1:
            out.append(("duplicate", [c.name for c in group], sorted(pair)))
        rig = [c for c in group if c.kind == "rigid"]
        if len(rig) > 1:
            out.append(("duplicate rigid", [c.name for c in rig], sorted(pair)))
    dependent = {}
    for c in connectors:
        if c.kind == "rigid":
            dependent.setdefault(c.nodes[1], []).append(c.name)
    for node, names in dependent.items():
        if len(names) > 1:
            out.append(("over-constrained node", names, node))
    for c in connectors:
        if c.kind != "rigid" or not restraints:
            continue
        a, b = c.nodes
        shared = (set(restraints.get(a, ())) & set(restraints.get(b, ()))) & set(
            c.transmitted()
        )
        if shared:
            out.append(("restraint conflict", [c.name], sorted(shared)))
    return out


def overlay(connectors, positions, scale=0.1):
    """Line segments drawing each connector for the viewport: a line between
    its nodes and its local basis as a tripod at the midpoint, sized
    ``scale`` times the connector length.  ``positions`` maps node id to xyz.
    Returns ``(vertices, segments, missing)`` where ``missing`` lists the
    connectors with a node that has no position."""
    verts, segs, missing = [], [], []
    for c in connectors:
        a, b = c.nodes
        if a not in positions or b not in positions:
            missing.append(c.name)
            continue
        pa, pb = np.asarray(positions[a], float), np.asarray(positions[b], float)
        mid = (pa + pb) / 2
        size = scale * max(float(np.linalg.norm(pb - pa)), 1e-12)
        base = len(verts)
        verts += [pa, pb]
        segs.append((base, base + 1))
        for axis in np.asarray(c.basis, float):
            verts += [mid, mid + axis * size]
            segs.append((len(verts) - 2, len(verts) - 1))
    return (
        np.array(verts, float).reshape(-1, 3),
        np.array(segs, int).reshape(-1, 2),
        missing,
    )


def relative_motion(conn, displacement, rotation=None):
    """Relative motion of a connector's second node against its first, in
    the connector's local basis (the basis rows are local x, y, z).

    ``displacement`` is the ``(n_points, 3)`` nodal displacement (indexed by
    node id); ``rotation`` optionally the matching rotations.  Returns
    ``dict(axial, shear, local)``: ``local`` the three components, ``axial``
    the local x one and ``shear`` the magnitude of the other two.  A released
    DOF is reported as measured, so a free connector shows its stroke."""
    conn.validate()
    a, b = conn.nodes
    basis = np.asarray(conn.basis, float)
    d = np.asarray(displacement, float)
    local = basis @ (d[b] - d[a])
    out = dict(
        local=local.tolist(),
        axial=float(local[0]),
        shear=float(np.hypot(local[1], local[2])),
    )
    if rotation is not None:
        r = np.asarray(rotation, float)
        out["local_rotation"] = (basis @ (r[b] - r[a])).tolist()
    return out


def connector_force(conn, displacement):
    """Force a spring or damper carries from the relative motion: stiffness
    times the local relative displacement on each transmitted translation
    (a damper gives the same value per unit rate, a rigid link carries
    whatever it must, so ``None``).  Returns the local force triple."""
    if conn.kind == "rigid":
        return None
    rel = relative_motion(conn, displacement)["local"]
    on = [d not in conn.released for d in DOFS[:3]]
    return [conn.value * v if o else 0.0 for v, o in zip(rel, on)]


def result_table(connectors, displacement_by_step):
    """One row per connector and step: ``(connector, step, axial, shear)``.
    ``displacement_by_step`` maps a step label to the displacement array, so
    the same definition is traced through the run."""
    rows = []
    for conn in connectors:
        for step in displacement_by_step:
            rel = relative_motion(conn, displacement_by_step[step])
            rows.append((conn.name, step, rel["axial"], rel["shear"]))
    return rows


def channel_series(connectors, displacement_by_step):
    """Each connector's axial and shear relative motion over the steps of a
    run, in step order: ``{connector: {"axial": [...], "shear": [...]}}``."""
    out = {c.name: {"axial": [], "shear": []} for c in connectors}
    for c in connectors:
        for step in displacement_by_step:
            rel = relative_motion(c, displacement_by_step[step])
            out[c.name]["axial"].append(rel["axial"])
            out[c.name]["shear"].append(rel["shear"])
    return out
