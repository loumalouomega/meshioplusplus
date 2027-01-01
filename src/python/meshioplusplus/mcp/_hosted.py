"""The MCP server for strangers: ``meshioplusplus-mcp --http --hosted``.

A remote caller has no files here, so it opens a **workspace**: a directory of
its own, named by a secret that every tool takes, filled with ``upload`` and
``fetch_url``, emptied with ``download`` and deleted at a set time. The design
and its reasons are in ``doc/mcp_hosting_plan.md``.

Each workspace's tools run in a process of their own (:mod:`._worker`), which
the kernel lets see that workspace and the installed libraries alone. So a file
that names another one (an include, an XDMF heavy-data path) cannot read past
it, a call that runs too long or grows too large is ended, and a crash ends one
caller's call rather than the server.
"""

from __future__ import annotations

import base64
import binascii
import dataclasses
import functools
import hashlib
import http.client
import inspect
import ipaddress
import json
import os
import secrets
import select
import shutil
import signal
import socket
import ssl
import stat
import subprocess
import sys
import tempfile
import threading
import time
import typing
import urllib.parse
import zipfile
from typing import Any, Dict, Optional

from . import _tools
from ._worker import _MIN_ABI, landlock_abi

_MIB = 1 << 20
#: What an ``upload`` may carry inside the call; more goes through its link.
INLINE_BYTES = _MIB
_MAX_BODY = 4 * _MIB
_MAX_ANSWER = 32 * _MIB
_START_SECONDS = 60

#: Tools a hosted server does not offer, each with the reason. A new tool fails
#: ``tests/python/test_mcp_hosted.py`` until it is here or in :data:`TOOLS`.
NOT_HOSTED = {
    **dict.fromkeys(
        """train_defaults train_start train_status train_list train_stop train_log
        train_metrics train_checkpoints train_mark_best train_predict predict_file
        guard_fit guard_check""".split(),
        "trains or runs a model, for longer than a call may last",
    ),
    **dict.fromkeys(
        """dataset_add dataset_list dataset_update dataset_find dataset_health
        data_export export_dataset""".split(),
        "keeps a dataset of many files, which a workspace does not outlive",
    ),
    "screenshot": "opens a viewer; `render_mesh` draws without one",
}

#: The tools a hosted server offers, by name: what is not listed is not served.
TOOLS = frozenset(
    """
    adapt adapt_surface adapt_volume agglomerate align_datums annulus auto_align
    bake_texture ball bandwidth blend_steps boundary_layer box box_points
    box_surface capsule cast_rays cells_to_sides change_basis check_conformity
    check_curved_jacobian check_quality check_tetrahedra circle clean clean_quads
    clip colorize compute_sdf cone conservative_interpolate constrain_primitives
    contact_pairs convert convert_cells convert_coordinates convert_units
    convex_hull critical_points crop cube_sphere curvature cut_level_set
    cut_quadrature cylinder data_calc data_condition data_convert data_info
    data_integrate data_manage data_preview data_statistics dec_operators decimate
    decimate_volume deform_arap deform_cage deform_ffd deform_rbf delaunay_2d
    delaunay_3d denoise_surface detect deviation deviation_regions diagnose diff
    discretize_levelset disk distance_to_surface edit_regions error_metric
    error_size estimate_error estimate_normals evaluate_cells exaggerate export_cae
    export_gltf extract_skeleton extract_skin extract_surface extrude face_support
    feature_edges fichera fill_holes filter_points find_interface find_intersections
    find_symmetry_plane fit_cad fit_cad_iterate fit_curves fit_primitives
    fix_cell_orientation flip_normals formats fvm_quality geo_sphere
    geodesic_distance geodesic_voronoi gradient graph grid grid_power_spectrum
    grid_resample grid_sample grid_scatter hausdorff helix helmholtz_hodge hessian
    hollow honeycomb icosa_sphere iga_bezier_extract iga_closest_point iga_evaluate
    iga_refine iga_remove_knots iga_sample info interpolate intrinsic_delaunay
    ip_to_cells ip_to_points isosurface laplacian_eigenmodes line locate_points loft
    lshape mass_properties measure med_multi merge merge_partitions mesh_boolean
    mesh_cad_surface mesh_domain mesh_operator metric_from_hessian mirror moebius
    morph mortar_interface move ngon normals octa_sphere octree octree_mesh
    offset_surface optimize_volume parameterize partition periodic pillow_hex pipe
    pipeline plate_with_hole platonic points_to_ip poly_to_tet prepare_metric
    profile_solid project_to_cad provenance_prov proximity_graph quality
    recognize_holes reconstruct_surface rectangle reference_cells reference_triangle
    refine refine_patches region_adjacency regions register_landmarks register_rigid
    remesh remesh_quads remesh_volume remove_degenerate_faces remove_islands
    render_mesh reorder repair repair_ladder resample_sequence
    resolve_self_intersections revolve ro_crate sample_distance sections segment
    select sequence sequence_derivative sequence_dmd sequence_pod
    sequence_statistics sets_data shortest_path shrinkwrap sides_to_cells silhouette
    slice smooth smooth_field sniff sobolev_deform solid_torus spectral_descriptors
    sphere_points spherical_shell split split_interface split_non_manifold stats
    stitch streamlines subdivide subdivide_surface subsample
    surface_watertight_check sweep_hex sweep_path tensor_invariants tessellate
    tet_to_poly tetra_sphere tetrahedralize thicken thickness tile torus
    transfer_operator transform tube undo_green untangle untangle_curved uv_sphere
    vector_field_topology vortex_criteria voxelize wrap write_step_elements
    """.split()
)
#: Served by the server itself: it reads no file.
_NO_WORKSPACE = frozenset({"formats"})

INSTRUCTIONS = """\
meshio++ mesh I/O and processing on files kept in a workspace on this server.
Call `workspace_open` first and pass the `workspace` it returns to every other
tool; keep it secret, since whoever has it has the files. Put files in with
`upload` (or `fetch_url`, where offered), name them by relative paths, run the
tools, and call `download` on a result for a link to it. Everything in a
workspace is deleted at the time `workspace_open` reports. `formats` lists the
supported formats, `info` summarizes a file and `convert` translates it.
"""


@dataclasses.dataclass
class Limits:
    """What one caller can use (``--limit NAME=VALUE``)."""

    minutes: int = 60  #: a workspace's life
    disk_mb: int = 512  #: a workspace's files
    files: int = 5000  #: their number
    upload_mb: int = 200  #: one file put in or fetched
    seconds: int = 60  #: one call
    memory_mb: int = 4096  #: one call's address space
    threads: int = 2  #: one call's threads
    workers: int = 4  #: calls at a time, and processes kept
    workspaces: int = 200  #: open at a time
    client_workspaces: int = 10  #: of them, one client's
    client_requests: int = 4  #: one client's requests at a time
    client_per_minute: int = 120  #: one client's requests

    @classmethod
    def parse(cls, items):
        limits = cls()
        names = [f.name for f in dataclasses.fields(cls)]
        for item in items:
            name, _, value = item.partition("=")
            if name not in names or not value.isdigit() or int(value) < 1:
                raise ValueError(
                    f"meshio++: mcp server: --limit {item}: expected NAME=NUMBER "
                    f"with a NAME of {', '.join(names)}"
                )
            setattr(limits, name, int(value))
        return limits


class HostedError(ValueError):
    """What the caller did or asked for that the server refuses."""


# --------------------------------------------------------------------------- #
# Paths and files                                                             #
# --------------------------------------------------------------------------- #
def _outside(path):
    return HostedError(f"'{path}' is not a relative path inside the workspace")


def _inside(root, path):
    """``path`` below ``root``, with no link on the way to it: only a workspace's
    own process makes links, and none is followed here."""
    path = str(path)
    parts = [p for p in path.split("/") if p not in ("", ".")]
    if not parts or ".." in parts or path.startswith("/") or "\0" in path:
        raise _outside(path)
    target = os.path.join(root, *parts)
    parent = os.path.dirname(target)
    if os.path.realpath(parent) != parent:
        raise _outside(path)
    return target


def _open_inside(root, path, flags=os.O_RDONLY):
    """A descriptor of ``path`` below ``root``, checked again once it is open, so
    that a link put there in between leads nowhere."""
    target = _inside(root, path)
    try:
        if flags & os.O_CREAT:
            os.makedirs(os.path.dirname(target), exist_ok=True)
        fd = os.open(target, flags | os.O_NOFOLLOW | os.O_CLOEXEC, 0o600)
    except OSError as e:
        raise HostedError(f"'{path}': {e.strerror}") from None
    if os.readlink(f"/proc/self/fd/{fd}") != target:
        os.close(fd)
        raise _outside(path)
    return fd


def _usage(root):
    """The bytes and the files below ``root``."""
    size = count = 0
    for folder, _, names in os.walk(root):
        for name in names:
            try:
                size += os.lstat(os.path.join(folder, name)).st_size
                count += 1
            except OSError:
                pass  # removed since it was listed
    return size, count


def _readable_directories():
    """What a worker has to read: the interpreter, the packages already imported
    here, and the system's libraries."""
    found = {sys.prefix, sys.base_prefix, sys.exec_prefix, "/usr", "/lib", "/lib64"}
    found.update(p for p in sys.path if p and os.path.isdir(p))
    found.update(p for p in os.environ.get("LD_LIBRARY_PATH", "").split(":") if p)
    for module in list(sys.modules.values()):
        file = getattr(module, "__file__", None)
        if file:
            found.add(os.path.dirname(os.path.abspath(file)))
    found -= {"/", os.path.expanduser("~")}
    keep = []
    for path in sorted({os.path.realpath(p) for p in found}):
        if not keep or not path.startswith(keep[-1] + "/"):
            keep.append(path)
    return keep + [
        "/etc/ld.so.cache",
        "/etc/localtime",
        "/dev/urandom",
        "/proc/cpuinfo",
        "/proc/meminfo",
        "/sys/devices/system",
    ]


# --------------------------------------------------------------------------- #
# A workspace and its process                                                 #
# --------------------------------------------------------------------------- #
class Workspace:
    def __init__(self, base, client, limits):
        self.id = secrets.token_urlsafe(18)
        self.client = client
        self.limits = limits
        self.home = tempfile.mkdtemp(prefix="ws-", dir=base)
        self.root = os.path.join(self.home, "files")
        self.scratch = os.path.join(self.home, "tmp")
        os.mkdir(self.root)
        os.mkdir(self.scratch)
        self.expires = time.time() + 60 * limits.minutes
        self.used = time.monotonic()
        self.lock = threading.Lock()  # one call at a time
        self.closed = False
        self._process = None
        self._buffer = b""

    # -- the files ----------------------------------------------------------- #
    def room(self):
        """The bytes still free; an error when there are none."""
        size, count = _usage(self.root)
        free = self.limits.disk_mb * _MIB - size
        if free <= 0 or count >= self.limits.files:
            raise HostedError(
                f"the workspace is full ({size} bytes in {count} files; at most "
                f"{self.limits.disk_mb} MiB in {self.limits.files}): remove files "
                "with `workspace_files`"
            )
        return free

    def store(self, path, chunks):
        """Write what ``chunks`` yields to ``path``, within the limits."""
        room = min(self.room(), self.limits.upload_mb * _MIB)
        target = _inside(self.root, path)
        if os.path.isdir(target):
            raise HostedError(f"'{path}' is a directory")
        # Written aside first, so that a refused file leaves the one before it.
        partial = f"{target}.part-{secrets.token_hex(4)}"
        fd = _open_inside(
            self.root,
            os.path.relpath(partial, self.root),
            os.O_WRONLY | os.O_CREAT | os.O_EXCL,
        )
        size, digest = 0, hashlib.sha256()
        try:
            with os.fdopen(fd, "wb") as out:
                for chunk in chunks:
                    size += len(chunk)
                    if size > room:
                        raise HostedError(f"'{path}' is over the {room} bytes allowed")
                    digest.update(chunk)
                    out.write(chunk)
            os.replace(partial, target)
        except BaseException:
            os.unlink(partial)
            raise
        return {"path": path, "bytes": size, "sha256": digest.hexdigest()}

    def listing(self):
        found = []
        for folder, _, names in os.walk(self.root):
            for name in sorted(names):
                full = os.path.join(folder, name)
                try:
                    size = os.lstat(full).st_size
                except OSError:
                    continue
                found.append({"path": os.path.relpath(full, self.root), "bytes": size})
        return sorted(found, key=lambda f: f["path"])

    def remove(self, path):
        target = _inside(self.root, path)
        if os.path.isdir(target) and not os.path.islink(target):
            shutil.rmtree(target, ignore_errors=True)
        elif os.path.lexists(target):
            os.unlink(target)
        else:
            raise HostedError(f"'{path}' is not in the workspace")

    # -- the process --------------------------------------------------------- #
    @property
    def running(self):
        return self._process is not None

    def stop(self):
        process, self._process, self._buffer = self._process, None, b""
        if process is None:
            return
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except OSError:
            pass  # gone already
        process.stdin.close()
        process.stdout.close()
        process.wait()

    def close(self):
        self.closed = True
        self.stop()
        shutil.rmtree(self.home, ignore_errors=True)

    def _start(self):
        keep = ("PATH", "LD_LIBRARY_PATH", "LANG", "LC_ALL")
        env = {k: os.environ[k] for k in keep if k in os.environ}
        env.update(
            HOME=self.scratch,
            TMPDIR=self.scratch,
            OMP_NUM_THREADS=str(self.limits.threads),
            OPENBLAS_NUM_THREADS=str(self.limits.threads),
            PYTHONDONTWRITEBYTECODE="1",
        )
        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_worker.py")
        self._process = subprocess.Popen(
            [sys.executable, "-I", script],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            cwd=self.root,
            env=env,
            start_new_session=True,
        )
        config = {
            "root": self.root,
            "memory": self.limits.memory_mb * _MIB,
            "sys_path": [p for p in sys.path if p],
            "readable": _readable_directories(),
            "writable": [self.root, self.scratch, "/dev/null"],
        }
        answer = self._ask(config, _START_SECONDS)
        if "ready" not in answer:
            self.stop()
            reason = answer.get("fatal") or answer.get("error")
            raise RuntimeError(
                f"meshio++: mcp server: a worker did not start: {reason}"
            )

    def _ask(self, document, seconds):
        """Send one document and wait for its answer, ending the process when the
        time, the disk or the answer itself runs over."""
        process = self._process
        deadline = time.monotonic() + seconds
        try:
            process.stdin.write(json.dumps(document).encode() + b"\n")
            process.stdin.flush()
        except OSError:
            self.stop()
            return _failure("the process running this workspace's tools had ended")
        stdout = process.stdout.fileno()
        checked = time.monotonic()
        while b"\n" not in self._buffer:
            now = time.monotonic()
            if now > deadline:
                self.stop()
                return _failure(f"the call took more than {seconds} seconds", "Timeout")
            if now - checked > 1:
                checked = now
                size, count = _usage(self.home)
                if size > 2 * self.limits.disk_mb * _MIB or (
                    count > 2 * self.limits.files
                ):
                    self.stop()
                    return _failure("the call wrote more than the workspace may hold")
            if not select.select([stdout], [], [], 0.25)[0]:
                continue
            chunk = os.read(stdout, _MIB)
            self._buffer += chunk
            if not chunk or len(self._buffer) > _MAX_ANSWER:
                self.stop()
                return _failure(
                    "the call ended its process: a crash, or more than the "
                    f"{self.limits.memory_mb} MiB of memory a call may use"
                )
        line, _, self._buffer = self._buffer.partition(b"\n")
        return json.loads(line)

    def call(self, name, args):
        """Run one tool. The caller holds :attr:`lock`."""
        self.room()
        if self._process is not None and self._process.poll() is not None:
            self.stop()
        if self._process is None:
            self._start()
        report = self._ask({"name": name, "args": args}, self.limits.seconds)
        self.used = time.monotonic()
        for left in os.listdir(self.scratch):
            path = os.path.join(self.scratch, left)
            if os.path.isdir(path) and not os.path.islink(path):
                shutil.rmtree(path, ignore_errors=True)
            else:
                os.unlink(path)
        return report


def _failure(message, kind="HostedError"):
    return {"error": f"meshio++: mcp: {message}", "error_type": kind}


# --------------------------------------------------------------------------- #
# Fetching                                                                    #
# --------------------------------------------------------------------------- #
class _PinnedConnection(http.client.HTTPSConnection):
    """Connects to the address that was checked, not to a second lookup's."""

    address = None

    def connect(self):
        self.sock = self._context.wrap_socket(
            socket.create_connection((self.address, self.port), self.timeout),
            server_hostname=self.host,
        )


def _public_address(host):
    """An address of ``host`` on the public internet."""
    try:
        found = socket.getaddrinfo(host, 443, type=socket.SOCK_STREAM)
    except OSError as e:
        raise HostedError(f"{host}: {e}") from None
    for *_, where in found:
        if not ipaddress.ip_address(where[0]).is_global:
            raise HostedError(f"{host} is not on the public internet")
    return found[0][4][0]


def _checked_url(url, hosts):
    parts = urllib.parse.urlsplit(url)
    host = (parts.hostname or "").lower()
    if parts.scheme != "https" or parts.username or parts.port not in (None, 443):
        raise HostedError("only plain https:// addresses are fetched")
    if host not in hosts:
        raise HostedError(f"'{host}' is not one of {', '.join(sorted(hosts))}")
    path = urllib.parse.quote(parts.path or "/", safe="/%:@!$&'()*+,;=~")
    return host, path + (f"?{parts.query}" if parts.query else "")


def fetch(url, hosts, seconds):
    """The body of ``url`` in chunks, from ``hosts`` alone, redirects included."""
    deadline = time.monotonic() + seconds
    for _ in range(4):
        host, path = _checked_url(url, hosts)
        connection = _PinnedConnection(
            host, timeout=10, context=ssl.create_default_context()
        )
        connection.address = _public_address(host)
        try:
            connection.request("GET", path, headers={"User-Agent": "meshioplusplus"})
            response = connection.getresponse()
            if response.status in (301, 302, 303, 307, 308):
                url = urllib.parse.urljoin(url, response.headers.get("Location", ""))
                continue
            if response.status != 200:
                raise HostedError(f"{host} answered {response.status}")
            while chunk := response.read(_MIB):
                if time.monotonic() > deadline:
                    raise HostedError(f"the fetch took more than {seconds} seconds")
                yield chunk
            return
        except (OSError, http.client.HTTPException) as e:
            raise HostedError(f"{host}: {e}") from None
        finally:
            connection.close()
    raise HostedError("too many redirects")


# --------------------------------------------------------------------------- #
# The server's side                                                           #
# --------------------------------------------------------------------------- #
class Host:
    """The workspaces, their processes and the links to their files."""

    def __init__(self, limits=None, fetch_hosts=(), public_url="", base=None):
        if landlock_abi() < _MIN_ABI:
            raise RuntimeError(
                "meshio++: mcp server: --hosted needs a Linux kernel with Landlock "
                "(6.2 or later, with it enabled): without it a tool could read any "
                "file the server can"
            )
        self.limits = limits or Limits()
        self.fetch_hosts = frozenset(h.lower() for h in fetch_hosts)
        self.public_url = public_url.rstrip("/")
        self.base = os.path.realpath(tempfile.mkdtemp(prefix="meshiopp-", dir=base))
        self._workspaces: Dict[str, Workspace] = {}
        self._links: Dict[str, tuple] = {}
        self._lock = threading.Lock()
        self._slots = threading.BoundedSemaphore(self.limits.workers)
        self._processes = threading.Lock()
        self._busy = set()  # the workspaces whose call is running
        self._ending = threading.Event()
        threading.Thread(target=self._reap, daemon=True).start()

    # -- life ---------------------------------------------------------------- #
    def _reap(self):
        while not self._ending.wait(10):
            self.expire()

    def expire(self, now=None):
        """Delete the workspaces whose time has come, and the links to them."""
        now = time.time() if now is None else now
        with self._lock:
            old = [w for w in self._workspaces.values() if w.expires <= now]
            for workspace in old:
                del self._workspaces[workspace.id]
            self._links = {
                k: v
                for k, v in self._links.items()
                if v[0].id in self._workspaces and v[3] > now
            }
        for workspace in old:
            with workspace.lock:
                workspace.close()

    def close(self):
        self._ending.set()
        self.expire(float("inf"))
        shutil.rmtree(self.base, ignore_errors=True)

    def open(self, client):
        with self._lock:
            mine = sum(w.client == client for w in self._workspaces.values())
            if mine >= self.limits.client_workspaces:
                raise HostedError(
                    f"{mine} workspaces are open already: close one with "
                    "`workspace_close`"
                )
            if len(self._workspaces) >= self.limits.workspaces:
                raise HostedError("the server is full; try again later")
            workspace = Workspace(self.base, client, self.limits)
            self._workspaces[workspace.id] = workspace
        return workspace

    def get(self, workspace_id):
        workspace = self._workspaces.get(str(workspace_id))
        if workspace is None or workspace.expires <= time.time():
            raise HostedError(
                "no such workspace: it was closed, its time has passed, or "
                "`workspace_open` was not called"
            )
        return workspace

    def remove(self, workspace):
        with self._lock:
            self._workspaces.pop(workspace.id, None)
            self._links = {
                k: v for k, v in self._links.items() if v[0] is not workspace
            }
        with workspace.lock:
            workspace.close()

    # -- calls --------------------------------------------------------------- #
    def call(self, workspace_id, name, args):
        workspace = self.get(workspace_id)
        seconds = self.limits.seconds
        if not workspace.lock.acquire(timeout=seconds):
            raise HostedError("another call is running in this workspace")
        try:
            if not self._slots.acquire(timeout=seconds):
                raise HostedError("the server is busy; try again later")
            try:
                if workspace.closed:
                    raise HostedError("the workspace was closed")
                self._make_room(workspace)
                return workspace.call(name, args)
            finally:
                with self._processes:
                    self._busy.discard(workspace)
                self._slots.release()
        finally:
            workspace.lock.release()

    def _make_room(self, workspace):
        """Count ``workspace`` among those with a process, ending the idle one used
        longest ago when that is one too many."""
        with self._lock:
            all_of_them = list(self._workspaces.values())
        with self._processes:
            self._busy.add(workspace)
            idle = [w for w in all_of_them if w.running and w not in self._busy]
            idle.sort(key=lambda w: w.used)
            excess = len(idle) + len(self._busy) - self.limits.workers
            for other in idle[: max(0, excess)]:
                other.stop()

    # -- links --------------------------------------------------------------- #
    def link(self, workspace, path, writes):
        token = secrets.token_urlsafe(24)
        with self._lock:
            self._links[token] = (workspace, path, writes, workspace.expires)
        name = urllib.parse.quote(os.path.basename(path))
        return f"{self.public_url}/files/{token}/{name}"

    def linked(self, token, writes):
        found = self._links.get(token)
        if found is None or found[2] != writes or found[3] <= time.time():
            return None
        return found[0], found[1]


def _guarded(fn):
    """A refusal is a report, as a tool's own failure is."""

    @functools.wraps(fn)
    def run(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except HostedError as e:
            return _failure(str(e))

    return run


def as_time(seconds):
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(seconds))


class HostedTools:
    """Turns the server's tools into ones that take a workspace, and adds those
    that move files (``create_server(hosted=...)``)."""

    instructions = INSTRUCTIONS

    def __init__(self, host, in_thread, image, client):
        self.host = host
        self._in_thread = in_thread  # async: run a function in a thread
        self._image = image  # the SDK's image content, from bytes
        self._client = client  # who the request being answered is from

    def wrap(self, fn):
        """``fn``'s tool for a workspace, or None when it is not served."""
        name = fn.__name__
        if name not in TOOLS:
            return None
        if name in _NO_WORKSPACE:
            return fn
        host, in_thread = self.host, self._in_thread

        @functools.wraps(fn)
        async def run(workspace, **args):
            report = await in_thread(_guarded(host.call), workspace, name, args)
            picture = str(report.get("output_path") or "")
            if name == "render_mesh" and picture.lower().endswith(".png"):
                data = await in_thread(self._read, workspace, picture)
                return [self._image(data), report]
            return report

        return _with_workspace(run, fn)

    def _read(self, workspace, path):
        fd = _open_inside(self.host.get(workspace).root, path)
        with os.fdopen(fd, "rb") as file:
            return file.read(_MAX_ANSWER)

    def register(self, server):
        """The tools of the workspace itself."""
        host, in_thread, limits = self.host, self._in_thread, self.host.limits

        @server.tool()
        async def workspace_open() -> Dict[str, Any]:
            """Open a workspace: a private directory on this server for the files of
            one piece of work. Returns its ``workspace`` id, which every other tool
            takes (keep it secret: whoever has it has the files), when it is deleted,
            and its limits."""

            client = self._client()

            def open_one():
                workspace = host.open(client)
                return {
                    "workspace": workspace.id,
                    "deleted_at": as_time(workspace.expires),
                    "limits": dataclasses.asdict(limits),
                }

            return await in_thread(_guarded(open_one))

        @server.tool()
        async def workspace_files(
            workspace: str, remove: Optional[typing.List[str]] = None
        ) -> Dict[str, Any]:
            """List a workspace's files with their sizes, after removing the files or
            directories in ``remove``."""

            def files():
                space = host.get(workspace)
                for path in remove or []:
                    space.remove(path)
                found = space.listing()
                return {
                    "files": found,
                    "bytes": sum(f["bytes"] for f in found),
                    "deleted_at": as_time(space.expires),
                }

            return await in_thread(_guarded(files))

        @server.tool()
        async def workspace_close(workspace: str) -> Dict[str, Any]:
            """Delete a workspace and its files now rather than at its time."""

            def close():
                host.remove(host.get(workspace))
                return {"closed": True}

            return await in_thread(_guarded(close))

        @server.tool()
        async def upload(
            workspace: str, path: str, content_base64: Optional[str] = None
        ) -> Dict[str, Any]:
            """Put a file into the workspace at the relative ``path``. Up to 1 MiB can
            be given here as ``content_base64``. Without it the report has an
            ``upload_url``: send the file there with an HTTP PUT, for example
            ``curl -T part.stl URL``. A format of several files or a directory
            (XDMF, OpenFOAM, Zarr) takes one upload per file."""

            def put():
                space = host.get(workspace)
                if content_base64 is None:
                    _inside(space.root, path)
                    return {
                        "path": path,
                        "upload_url": host.link(space, path, True),
                        "method": "PUT",
                        "max_bytes": min(space.room(), limits.upload_mb * _MIB),
                    }
                try:
                    data = base64.b64decode(content_base64, validate=True)
                except (binascii.Error, ValueError):
                    raise HostedError("content_base64 is not base64") from None
                if len(data) > INLINE_BYTES:
                    raise HostedError(
                        f"{len(data)} bytes are too many for content_base64: leave it "
                        "out and send the file to the upload_url"
                    )
                return space.store(path, [data])

            return await in_thread(_guarded(put))

        if host.fetch_hosts:

            async def fetch_url(
                workspace: str, url: str, path: Optional[str] = None
            ) -> Dict[str, Any]:
                def get():
                    space = host.get(workspace)
                    last = urllib.parse.urlsplit(url).path.rsplit("/", 1)[-1]
                    name = path or urllib.parse.unquote(last)
                    _inside(space.root, name)
                    return space.store(
                        name, fetch(url, host.fetch_hosts, limits.seconds)
                    )

                return await in_thread(_guarded(get))

            fetch_url.__doc__ = (
                "Fetch an ``https://`` address into the workspace, at ``path`` or "
                "under the name the address ends in. Only from: "
                + ", ".join(sorted(host.fetch_hosts))
                + "."
            )
            server.tool()(fetch_url)

        @server.tool()
        async def download(
            workspace: str, path: str, inline: bool = False
        ) -> Dict[str, Any]:
            """Get a file out of the workspace: the report has a ``download_url`` that
            works without the workspace id until the workspace is deleted. A directory
            comes as a zip archive. ``inline`` adds the content as
            ``content_base64``, up to 1 MiB."""

            def get():
                space = host.get(workspace)
                name = path.rstrip("/")
                size, folder = _stat_inside(space.root, name)
                out = {"path": path, "bytes": size}
                shown = name + ".zip" if folder else name
                out["download_url"] = host.link(space, name, False)
                if folder:
                    out["download_url"] += ".zip"
                out["name"] = os.path.basename(shown)
                if inline:
                    if folder or size > INLINE_BYTES:
                        raise HostedError(
                            "only one file of up to 1 MiB can be inline: use the "
                            "download_url"
                        )
                    fd = _open_inside(space.root, name)
                    with os.fdopen(fd, "rb") as file:
                        out["content_base64"] = base64.b64encode(file.read()).decode()
                return out

            return await in_thread(_guarded(get))


def _with_workspace(run, fn):
    """Give ``run`` the signature of ``fn`` with a ``workspace`` before it."""
    hints = typing.get_type_hints(fn)
    signature = inspect.signature(fn)
    first = inspect.Parameter(
        "workspace", inspect.Parameter.POSITIONAL_OR_KEYWORD, annotation=str
    )
    run.__signature__ = signature.replace(
        parameters=[
            first,
            *(
                p.replace(annotation=hints.get(p.name, p.annotation))
                for p in signature.parameters.values()
            ),
        ],
        return_annotation=hints.get("return", signature.return_annotation),
    )
    run.__annotations__ = {"workspace": str, **hints}
    del run.__wrapped__  # its own signature, not the one without a workspace
    return run


def _stat_inside(root, path):
    """The size of a file or directory of the workspace, and which it is."""
    fd = _open_inside(root, path)
    try:
        about = os.fstat(fd)
    finally:
        os.close(fd)
    if stat.S_ISDIR(about.st_mode):
        return _usage(os.path.join(root, path))[0], True
    return about.st_size, False


def zip_directory(root, path, out):
    """Write the directory ``path`` of a workspace to ``out`` as a zip archive."""
    top = os.path.join(root, path)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as archive:
        for folder, _, names in os.walk(top):
            for name in sorted(names):
                full = os.path.join(folder, name)
                inside = os.path.relpath(full, root)
                with os.fdopen(_open_inside(root, inside), "rb") as file:
                    with archive.open(os.path.relpath(full, top), "w") as entry:
                        shutil.copyfileobj(file, entry)


def registry_gaps():
    """Tools that are neither served nor excluded for a reason, and the reverse."""
    known = TOOLS | set(NOT_HOSTED)
    return sorted(known ^ set(_tools.TOOL_REGISTRY))
