"""Small helpers shared by every stage: logging, opening (b)gzip text, running tools."""

from __future__ import annotations

import gzip
import hashlib
import logging
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import IO, Sequence

log = logging.getLogger("vprio")


class PipelineError(RuntimeError):
    """A failure the user can act on: bad input, a missing tool, or a stage that failed."""


def setup_logging(verbose: bool = False, logfile: Path | None = None) -> None:
    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if logfile is not None:
        logfile.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(logfile, mode="w"))
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)-7s %(message)s",
        datefmt="%H:%M:%S",
        handlers=handlers,
        force=True,
    )


def open_text(path: Path | str) -> IO[str]:
    """Open plain or gzip/bgzip text. Decided by magic bytes, because '.vcf' files are often bgzipped."""
    p = Path(path)
    with open(p, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def sha256_file(path: Path | str, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def resolve_tool(name_or_path: str) -> str | None:
    """An executable path for a configured tool name or path, or None when it cannot be found."""
    if not name_or_path:
        return None
    p = Path(name_or_path).expanduser()
    if p.is_file():
        return str(p)
    return shutil.which(name_or_path)


def tail_lines(path: Path, n: int = 20) -> str:
    try:
        return "\n".join(path.read_text(errors="replace").splitlines()[-n:])
    except OSError:
        return ""


def run_cmd(cmd: Sequence[str], log_path: Path, *, cwd: Path | None = None) -> None:
    """Run a command to completion with stdout and stderr in log_path; raise PipelineError on failure."""
    log.info("running: %s", shlex.join(cmd))
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w") as lf:
        lf.write("$ " + shlex.join(cmd) + "\n")
        lf.flush()
        try:
            proc = subprocess.run(list(cmd), stdout=lf, stderr=subprocess.STDOUT, cwd=cwd)
        except OSError as exc:
            raise PipelineError(f"cannot start {cmd[0]}: {exc}") from exc
    if proc.returncode != 0:
        raise PipelineError(
            f"command failed (exit {proc.returncode}): {shlex.join(cmd)}\n"
            f"--- last lines of {log_path} ---\n{tail_lines(log_path)}"
        )


def run_pipeline(cmds: Sequence[Sequence[str]], log_path: Path) -> None:
    """Run `cmd1 | cmd2 | ...`, every stderr in log_path, and fail if any step fails."""
    shown = " | ".join(shlex.join(c) for c in cmds)
    log.info("running: %s", shown)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w") as lf:
        lf.write(f"$ {shown}\n")
        lf.flush()
        procs: list[subprocess.Popen] = []
        try:
            for i, cmd in enumerate(cmds):
                stdin = procs[-1].stdout if procs else None
                stdout = subprocess.PIPE if i < len(cmds) - 1 else lf
                procs.append(subprocess.Popen(list(cmd), stdin=stdin, stdout=stdout, stderr=lf))
                if stdin is not None:
                    stdin.close()  # so the previous step sees SIGPIPE if this one exits early
        except OSError as exc:
            for p in procs:
                p.kill()
            raise PipelineError(f"cannot start {exc.filename or cmds[len(procs)][0]}: {exc}") from exc
        codes = [p.wait() for p in reversed(procs)][::-1]
    if any(codes):
        raise PipelineError(
            f"pipeline failed (exit {' | '.join(map(str, codes))}): {shown}\n"
            f"--- last lines of {log_path} ---\n{tail_lines(log_path)}"
        )


def tool_version(cmd: Sequence[str]) -> str:
    """First line a tool prints for its version flag, or 'unavailable'."""
    try:
        proc = subprocess.run(list(cmd), capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return "unavailable"
    lines = (proc.stdout or proc.stderr or "").strip().splitlines()
    return lines[0].strip() if lines else "unavailable"
