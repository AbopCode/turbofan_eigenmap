"""Headless screenshots of the twin (best effort): the offline viewer and the running Dash app.

Uses Google Chrome / Chromium in headless mode if it is installed; otherwise prints SKIP.
Course topic: (extension, not a course topic)
"""
from __future__ import annotations

import os
import shutil
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

CANDIDATES = ("google-chrome", "chromium", "chromium-browser", "chrome",
              "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
              "/Applications/Chromium.app/Contents/MacOS/Chromium")


def find_chrome() -> str | None:
    for c in CANDIDATES:
        p = shutil.which(c) or (c if os.path.isfile(c) else None)
        if p:
            return p
    return None


def shoot(url: str, out: Path, size: str = "1700,1250", budget_ms: int = 60000) -> bool:
    chrome = find_chrome()
    if not chrome:
        return False
    cmd = [chrome, "--headless=new", "--no-sandbox", "--disable-gpu", "--hide-scrollbars", "--window-size=" + size,
           "--virtual-time-budget=%d" % budget_ms, "--screenshot=" + str(out), url]
    try:
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=240)
    except subprocess.TimeoutExpired:
        return False
    return out.exists() and out.stat().st_size > 20000


def free_port() -> int:
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    return port


def app_screenshot(shots: list, root: Path) -> tuple:
    """Start the lab on a free port, check it serves HTTP 200, take screenshots of the given pages, stop it.

    shots: [(query string such as "?tab=live&autostart=1", output path, window size, virtual-time budget ms)].
    Returns (served, list of booleans).
    """
    port = free_port()
    proc = subprocess.Popen([sys.executable, "-m", "twin.app", "--port", str(port)], cwd=root,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    served, ok = False, []
    try:
        for _ in range(90):
            time.sleep(1)
            try:
                with urllib.request.urlopen("http://127.0.0.1:%d/" % port, timeout=5) as r:
                    served = r.status == 200 and b"_dash" in r.read()
                if served:
                    break
            except OSError:
                continue
        for query, out, size, budget in shots:
            ok.append(served and shoot("http://127.0.0.1:%d/%s" % (port, query), out, size=size, budget_ms=budget))
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
    return served, ok
