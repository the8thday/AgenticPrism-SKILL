"""Save a staged PZFX as a native project with the local GraphPad Prism desktop app."""

from __future__ import annotations

from contextlib import contextmanager
import errno
import os
from pathlib import Path
import plistlib
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

from .prism_export_model import PrismTable
from .prism_xml_export import write_xml


def _installed_app(prism_app: Path | None) -> Path:
    system = sys.platform
    if system not in {"darwin", "win32"}:
        raise ValueError("Native .prism export needs GraphPad Prism 10+ on macOS or Windows. "
                         "Use a .pzfx destination on this system.")
    if prism_app is not None:
        candidates = [Path(prism_app).expanduser()]
    elif system == "darwin":
        candidates = [
            app for root in (Path("/Applications"), Path.home() / "Applications")
            for pattern in ("Prism*.app", "GraphPad Prism*.app") for app in root.glob(pattern)
        ]
    else:
        candidates = [
            exe for key in ("ProgramFiles", "ProgramFiles(x86)") if os.environ.get(key)
            for exe in (Path(os.environ[key]) / "GraphPad").glob("Prism*/prism.exe")
        ]

    installed = []
    for candidate in candidates:
        if system == "darwin":
            info_path = candidate / "Contents/Info.plist"
            if not info_path.is_file():
                continue
            with info_path.open("rb") as stream:
                info = plistlib.load(stream)
            if str(info.get("CFBundleIdentifier", "")).lower() != "com.graphpad.prism":
                continue
            version = str(info.get("CFBundleShortVersionString", ""))
        else:
            if not candidate.is_file() or candidate.name.lower() != "prism.exe":
                continue
            version = candidate.parent.name
        numbers = tuple(int(s) for s in re.findall(r"\d+", version))
        if numbers and numbers[0] < 10:
            continue
        installed.append((numbers, candidate.resolve()))
    if not installed:
        raise ValueError("Native .prism export requires a licensed local GraphPad Prism 10+ "
                         "desktop installation. Supply --prism-app (the .app on macOS or "
                         "prism.exe on Windows), or use a .pzfx output file.")
    return max(installed, key=lambda item: item[0])[1]


def _script_path(path: Path) -> str:
    value = str(path)
    if any(char in value for char in ('"', '\r', '\n', '\x00')):
        raise ValueError("Temporary path cannot be represented in a Prism script")
    return '"' + value.replace("%", "%%") + '"'


def _script_text(path: Path) -> str:
    """Read a small Prism status file written on macOS or Windows."""
    try:
        with path.open("rb") as stream:
            stream.seek(max(0, os.fstat(stream.fileno()).st_size - 8192))
            data = stream.read()
    except (FileNotFoundError, PermissionError):
        # On Windows the writer may still have the new status file open.
        return ""
    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        return data.decode("utf-16", errors="replace").strip()
    if b"\x00" in data:
        encoding = "utf-16-le" if data[1:2] == b"\x00" else "utf-16-be"
        return data.decode(encoding, errors="replace").strip()
    return data.decode("utf-8-sig", errors="replace").strip()


_DONE = "AgenticPrism completed"
_ERROR = "PROBLEM! Not completed because of error."


def _control_directory() -> Path:
    if sys.platform == "win32":
        return Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData/Local")) / "AgenticPrism"
    return Path.home() / "Library/Caches/AgenticPrism"


def _prism_is_running() -> bool:
    """A failed process inventory cannot establish that an interrupted script has stopped."""
    if sys.platform == "win32":
        tasklist = Path(os.environ.get("SystemRoot", r"C:\Windows")) / "System32/tasklist.exe"
        args = [str(tasklist), "/FI", "IMAGENAME eq prism.exe", "/FO", "CSV", "/NH"]
    else:
        args = ["/bin/ps", "-ax", "-o", "comm="]
    try:
        listing = subprocess.run(args, capture_output=True, timeout=5, check=True).stdout.lower()
    except (OSError, subprocess.SubprocessError):
        return True
    if sys.platform == "win32":
        return b'"prism.exe"' in listing
    return any(b"prism.app/contents/macos/" in line
               or re.search(rb"prism [0-9.]+\.app/contents/macos/", line)
               or line.strip().rsplit(b"/", 1)[-1] in (b"prism", b"graphpad prism")
               for line in listing.splitlines())


@contextmanager
def _desktop_turn(work: Path):
    """Serialize our scripts targeting the same desktop, including across CLI processes."""
    control = _control_directory()
    control.mkdir(mode=0o700, parents=True, exist_ok=True)
    # Keep a stable inode. Closing the handle releases the OS lock, even on a crash.
    # Byte 0 is reserved for the Windows byte-range lock. The rest records a
    # possibly active native script that can outlive the Python process.
    with (control / "native-export.lock").open("a+b") as guard:
        guard.seek(0)
        try:
            if sys.platform == "win32":
                import msvcrt
                msvcrt.locking(guard.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            if exc.errno not in {errno.EACCES, errno.EAGAIN, errno.EDEADLK}:
                raise
            raise RuntimeError("Another AgenticPrism export is using GraphPad Prism. "
                               "Retry after that export finishes.") from exc

        guard.seek(1)
        prior = guard.read().decode("utf-8")
        if prior:
            previous = Path(prior)
            if (previous.is_dir() and _script_text(previous / "completed.txt") != _DONE
                    and not _script_text(previous / "export.log").endswith(_ERROR)
                    and _prism_is_running()):
                raise RuntimeError(f"The previous Prism script in {previous} may still be running. "
                                   "Wait for it to finish or stop that script in Prism. "
                                   "After stopping it, remove its temporary directory and retry.")

        guard.seek(0)
        guard.truncate()
        guard.write(b" " + str(work).encode("utf-8"))
        guard.flush()
        yield  # On interruption, retain the pointer for the next caller.
        guard.seek(0)
        guard.truncate()


def _run_script(app: Path, script: Path, done: Path, timeout: float = 120.0) -> None:
    # Both launchers may return before Prism finishes. Only Prism writes the
    # marker, after Save and Close, into this new invocation's private directory.
    if sys.platform == "win32":
        # Prism documents @"path with spaces", with @ outside the quotes. Send
        # that literal command line directly to CreateProcess, without a shell.
        args = f'"{app}" @"{script}"'
        executable = str(app)
    else:
        args = ["/usr/bin/open", "-a", str(app), str(script)]
        executable = None
    process = subprocess.Popen(args, executable=executable, stdin=subprocess.DEVNULL,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if _script_text(done) == _DONE:
            return
        if _script_text(script.with_suffix(".log")).endswith(_ERROR):
            raise RuntimeError("GraphPad Prism reported an error while opening the staged PZFX "
                               "or saving the native project. Check the Prism script dialog.")
        if process.poll() not in (None, 0):
            raise RuntimeError(f"GraphPad Prism script launcher failed (exit {process.returncode})")
        time.sleep(0.15)
    raise TimeoutError(f"GraphPad Prism did not finish within {timeout:g} seconds. "
                       "Check its license and any modal dialog. The native export was not published. "
                       f"Temporary script and data were retained at {script.parent}.")


def write_native(path: Path, tables: list[PrismTable], *,
                 template: Path | None = None, prism_app: Path | None = None) -> None:
    """Stage input separately and copy the resulting native ZIP to the caller's staging path.

    The caller reads back table contents before publishing its staging file. The
    desktop owns the native serialization, including opaque table digests.
    """
    app = _installed_app(prism_app)
    work = Path(tempfile.mkdtemp(prefix="agentic-prism-save-")).resolve()
    remove_work = True
    try:
        source = work / "input.pzfx"
        saved = work / "saved.prism"
        done = work / "completed.txt"
        script = work / "export.pzc"
        write_xml(source, tables, template=template)
        script.write_text("\n".join([
            "CreateLog", f"Open {_script_path(source)}", f"Save {_script_path(saved)}", "Close",
            f"OpenOutput {_script_path(done)}, clear", 'WText "AgenticPrism completed"',
            "CloseOutput", "",
        ]), encoding="utf-8")
        with _desktop_turn(work):
            try:
                _run_script(app, script, done)
            except (TimeoutError, KeyboardInterrupt):
                # A timed-out desktop can still be processing this script.
                remove_work = False
                raise
            if not saved.is_file() or not zipfile.is_zipfile(saved):
                raise ValueError("GraphPad Prism did not save a native .prism archive. "
                                 "This Prism version may only support .pzfx through scripts.")
            with zipfile.ZipFile(saved) as archive:
                if "document.json" not in archive.namelist():
                    raise ValueError("GraphPad Prism output is missing native document.json")
            shutil.copyfile(saved, path)
    finally:
        if remove_work:
            shutil.rmtree(work, ignore_errors=True)
