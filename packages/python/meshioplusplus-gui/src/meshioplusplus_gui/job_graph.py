"""A directed job graph with resource-limited scheduling (no Qt)."""

from __future__ import annotations

RESOURCES = ("cpu", "mem", "scratch", "licence")


def parse_jobs(text):
    """``name: needs a b; cpu 2; mem 4; time 3`` lines -> list of job dicts.

    ``needs`` lists the jobs that must finish first, ``time`` is the
    expected duration (default 1); other words are resource demands."""
    jobs, seen = [], set()
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if ":" not in line:
            raise ValueError(f"line {n}: expected 'name: needs ...; cpu 1'")
        name, rest = (x.strip() for x in line.split(":", 1))
        if not name or name in seen:
            raise ValueError(f"line {n}: job {name!r} is empty or repeated")
        seen.add(name)
        job = dict(name=name, needs=[], time=1.0, demand={})
        for group in rest.split(";"):
            words = group.split()
            if not words:
                continue
            key, args = words[0], words[1:]
            if key == "needs":
                job["needs"] = args
            elif key == "run":
                if len(args) != 2:
                    raise ValueError(f"line {n}: run takes a profile and an input")
                job["run"] = (args[0], args[1])
            elif key == "time" or key in RESOURCES:
                if len(args) != 1:
                    raise ValueError(f"line {n}: {key} takes one number")
                try:
                    value = float(args[0])
                except ValueError:
                    raise ValueError(f"line {n}: {key} must be a number")
                if value < 0 or (key == "time" and value <= 0):
                    raise ValueError(f"line {n}: {key} must be positive")
                if key == "time":
                    job["time"] = value
                else:
                    job["demand"][key] = value
            else:
                raise ValueError(f"line {n}: unknown word {key!r}")
        jobs.append(job)
    if not jobs:
        raise ValueError("no jobs")
    return jobs


def order(jobs):
    """Jobs in dependency order; raises on an unknown input or a cycle."""
    names = {j["name"] for j in jobs}
    for j in jobs:
        for d in j["needs"]:
            if d not in names:
                raise ValueError(f"{j['name']} needs unknown job {d!r}")
    done, out, left = set(), [], list(jobs)
    while left:
        ready = [j for j in left if all(d in done for d in j["needs"])]
        if not ready:
            raise ValueError(
                "dependency cycle among " + ", ".join(j["name"] for j in left)
            )
        for j in ready:
            out.append(j)
            done.add(j["name"])
            left.remove(j)
    return out


def schedule(jobs, limits=None):
    """Start and end times of every job under resource ``limits``.

    Jobs start as soon as their inputs finished and the free resources
    cover their demand. Returns ``(rows, waits)``: rows hold ``start`` and
    ``end``; ``waits`` explains, per job, what held it back."""
    limits = dict(limits or {})
    jobs = order(jobs)
    for j in jobs:
        for k, v in j["demand"].items():
            if k in limits and v > limits[k]:
                raise ValueError(f"{j['name']} needs {k} {v:g} above the limit")
    ends, running, rows, waits = {}, [], {}, {}
    t = 0.0
    pending = list(jobs)
    while pending:
        running = [r for r in running if r["end"] > t]
        used = {k: sum(r["demand"].get(k, 0) for r in running) for k in limits}
        started = False
        for j in list(pending):
            blocked = [d for d in j["needs"] if ends.get(d, float("inf")) > t]
            if blocked:
                waits.setdefault(j["name"], "waits for " + ", ".join(blocked))
                continue
            over = [k for k in limits if used[k] + j["demand"].get(k, 0) > limits[k]]
            if over:
                waits[j["name"]] = "waits for " + ", ".join(over)
                continue
            row = dict(name=j["name"], start=t, end=t + j["time"], demand=j["demand"])
            rows[j["name"]] = row
            ends[j["name"]] = row["end"]
            running.append(row)
            for k in limits:
                used[k] += j["demand"].get(k, 0)
            pending.remove(j)
            started = True
        if not pending:
            break
        later = [e for e in ends.values() if e > t]
        if not later and not started:
            raise ValueError("nothing can start")
        t = min(later) if later else t
    return [rows[j["name"]] for j in jobs], waits


def live_status(jobs, run_status):
    """Where every job stands, given the status of the runs bound to them.

    ``run_status`` maps a job name to its run's status (``queued``, ``running``,
    ``complete``, ``incomplete``, ``failed``, ``cancelled``); a job with no run
    is ``waiting`` while an input is unfinished, ``ready`` once all its inputs
    are ``complete``, and ``blocked`` when an input failed, was cancelled or is
    itself blocked. Returns ``{name: status}`` in dependency order."""
    out = {}
    for job in order(jobs):
        own = run_status.get(job["name"])
        if own is not None:
            out[job["name"]] = own
            continue
        needs = [out[d] for d in job["needs"]]
        if any(s in ("failed", "cancelled", "incomplete", "blocked") for s in needs):
            out[job["name"]] = "blocked"
        elif all(s == "complete" for s in needs):
            out[job["name"]] = "ready"
        else:
            out[job["name"]] = "waiting"
    return out


def progress(statuses):
    """Fraction of jobs complete, and the count per status."""
    counts = {}
    for s in statuses.values():
        counts[s] = counts.get(s, 0) + 1
    total = len(statuses)
    return (counts.get("complete", 0) / total if total else 0.0), counts


def launch_ready(jobs, run_status, submit):
    """Start every ``ready`` job that names a ``run profile input`` command.

    ``submit(profile, input_dir, run_id=name)`` starts one run. Jobs are
    launched in dependency order; a job whose submit fails is reported, not
    raised. Returns ``(launched, failed)``: the names started and a
    ``{name: message}`` map."""
    launched, failed = [], {}
    states = live_status(jobs, run_status)
    for job in order(jobs):
        if states[job["name"]] != "ready" or "run" not in job:
            continue
        profile, source = job["run"]
        try:
            submit(profile, source, run_id=job["name"])
        except Exception as exc:
            failed[job["name"]] = str(exc)
        else:
            launched.append(job["name"])
    return launched, failed


def compare_resource_use(
    estimated: dict[str, dict[str, float]], actual: dict[str, dict[str, float]]
):
    """Compare estimated vs actual resource usage per stage (20.31.5)."""
    report = {}
    for stage in sorted(set(estimated) | set(actual)):
        est = estimated.get(stage) or {}
        act = actual.get(stage) or {}
        row = {}
        for key in sorted(set(est) | set(act)):
            e = est.get(key)
            a = act.get(key)
            ratio = (
                float(a) / float(e)
                if (e is not None and a is not None and e > 0)
                else None
            )
            row[key] = {"estimated": e, "actual": a, "ratio": ratio}
        report[stage] = row
    return report


def save_queue_state(path, statuses: dict[str, str], metadata=None):
    """Persist job queue status for recovery across restarts (20.31.5)."""
    import json
    from pathlib import Path

    payload = {"statuses": dict(statuses), "metadata": dict(metadata or {})}
    Path(path).write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload


def load_queue_state(path):
    """Restore persisted job queue status (20.31.5)."""
    import json
    from pathlib import Path

    return json.loads(Path(path).read_text(encoding="utf-8"))
