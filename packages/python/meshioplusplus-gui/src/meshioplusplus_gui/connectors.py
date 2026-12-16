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
