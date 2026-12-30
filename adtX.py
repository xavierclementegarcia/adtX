#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
adtX-Manager (AutoDock Tools Manager)
=====================================

A cross-platform, dependency-free command-line manager and virtual-screening
front-end for **AutoDock Vina** and **AutoDock-GPU** (Windows / Linux / macOS).

adtX-Manager does NOT ship the docking engines: AutoDock Vina and/or
AutoDock-GPU must already be installed somewhere on your computer (adtX-
Manager will help you locate them, or you can point to them explicitly).

Besides orchestrating the runs, adtX-Manager analyzes the docked complexes
(pure Python, no external tools): hydrogen bonds, hydrophobic contacts, salt
bridges, pi-pi stacking, pi-cation and halogen bonds per pose and replicate;
per-residue interaction frequencies (pocket hotspots); receptor+ligand
complex export (.pdb, ready for PyMOL / LigPlot+ / PLIP / Discovery Studio);
LigPlot-style vector diagrams (.svg, one per ligand, each one the GLOBAL
analysis of that ligand - the consensus of its replicates: union of
residues, mean contact distances, persistence % - drawn over its
best pose across replicates); ligand-efficiency
metrics (LE) and Excel/CSV/PNG reports with automatic charts.

If you use these programs in your work, please cite the original papers:

  AutoDock Vina:
    O. Trott, A. J. Olson,
    "AutoDock Vina: improving the speed and accuracy of docking with a new
    scoring function, efficient optimization and multithreading",
    Journal of Computational Chemistry 31 (2010) 455-461.
    DOI: 10.1002/jcc.21334

    J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli,
    "AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and
    Python Bindings", J. Chem. Inf. Model. 61 (2021) 3891-3898.
    DOI: 10.1021/acs.jcim.1c00203

  AutoDock-GPU:
    D. Santos-Martins, L. Solis-Vasquez, A. F. Tillack, M. F. Sanner,
    A. Koch, S. Forli, "Accelerating AutoDock4 with GPUs and Gradient-Based
    Local Search", J. Chem. Theory Comput. 17 (2021) 1060-1073.
    DOI: 10.1021/acs.jctc.0c01006

  AutoDock4 (scoring used by AutoDock-GPU, and AutoGrid):
    G. M. Morris, R. Huey, W. Lindstrom, M. F. Sanner, R. K. Belew,
    D. S. Goodsell, A. J. Olson, "AutoDock4 and AutoDockTools4: Automated
    docking with selective receptor flexibility", Journal of Computational
    Chemistry 30 (2009) 2785-2791. DOI: 10.1002/jcc.21256

  Virtual screening good practices:
    M. M. Jaghoori, B. Bleijlevens, S. D. Olabarriaga,
    "1001 Ways to run AutoDock Vina for virtual screening",
    J. Comput.-Aided Mol. Des. 30 (2016) 237-249.
    DOI: 10.1007/s10822-016-9900-9

Author and maintainer:
    Xavier Clemente García Cevallos
    B.S. Biology student, University of Cauca (Popayán, Colombia)
    Coordinator, Development Biology & Neural Plasticity Research Seedbed
    Website: https://xavierclementegarcia.github.io/
    GitHub:  https://github.com/xavierclementegarcia
    (LinkedIn, ORCID and CVLAC profiles are linked from the website)

Usage
-----
Interactive wizard (recommended):

    python adtX-Manager.py

Installed with pip (any folder):

    adtx-manager

Command line, AutoDock Vina screening (add --yes to skip confirmation):

    adtx-manager --receptor rec.pdbqt --ligands-dir library/ \
        --out-dir results/ --center-x 0 --center-y 0 --center-z 0 \
        --size-x 24 --size-y 24 --size-z 24 \
        --exhaustiveness 16 --num-modes 9 --seed 2024 --replicates 3

Command line, AutoDock-GPU screening (maps are generated with autogrid):

    adtx-manager --engine gpu --receptor rec.pdbqt \
        --ligands-dir library/ --out-dir results/ \
        --center-x 0 --center-y 0 --center-z 0 --size-x 24 --size-z 24 \
        --nrun 20 --seed 2024

Requirements: Python 3.7+ (standard library only, no third-party packages).
External programs (any of them optional, only when you use them):
    AutoDock Vina, AutoDock-GPU (+ autogrid), Open Babel, Meeko, MGLTools.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import re
import shlex
import shutil
import statistics
import struct
import subprocess
import sys
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

# ============================================================================
# Constants and metadata
# ============================================================================

APP_NAME = "adtX-Manager"
APP_FULL_NAME = "adtX-Manager"
APP_TAGLINE = "AutoDock Vina + AutoDock-GPU virtual screening, managed"
APP_VERSION = "1.0.0"
APP_CONSOLE_SCRIPT = "adtx-manager"
APP_URL = "https://xavierclementegarcia.github.io/"

# ---------------------------------------------------------------------------
# Author and maintainer
# ---------------------------------------------------------------------------
AUTHOR_INFO = {
    "name": "Xavier Clemente García Cevallos",
    "short": "Xavier Clemente García",
    "role": "Author, maintainer and developer",
    "affiliation": ("B.S. Biology student, University of Cauca "
                    "(Universidad del Cauca), Popayán, Colombia"),
    "research": ("Coordinator, Development Biology and Neural Plasticity "
                 "Research Seedbed, University of Cauca"),
    "website": "https://xavierclementegarcia.github.io/",
    "github": "https://github.com/xavierclementegarcia",
    "other": ("LinkedIn, ORCID and CVLAC profiles are linked from the "
              "author's website."),
    "copyright": "© 2026 Xavier Clemente García Cevallos",
}

CITATION_VINA_ORIGINAL = (
    "O. Trott, A. J. Olson, \"AutoDock Vina: improving the speed and accuracy "
    "of docking with a new scoring function, efficient optimization and "
    "multithreading\", Journal of Computational Chemistry 31 (2010) 455-461. "
    "DOI: 10.1002/jcc.21334"
)
CITATION_VINA_12 = (
    "J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli, \"AutoDock "
    "Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python "
    "Bindings\", J. Chem. Inf. Model. 61 (2021) 3891-3898. "
    "DOI: 10.1021/acs.jcim.1c00203"
)
CITATION_GPU = (
    "D. Santos-Martins, L. Solis-Vasquez, A. F. Tillack, M. F. Sanner, "
    "A. Koch, S. Forli, \"Accelerating AutoDock4 with GPUs and "
    "Gradient-Based Local Search\", J. Chem. Theory Comput. 17 (2021) "
    "1060-1073. DOI: 10.1021/acs.jctc.0c01006"
)
CITATION_AD4 = (
    "G. M. Morris, R. Huey, W. Lindstrom, M. F. Sanner, R. K. Belew, "
    "D. S. Goodsell, A. J. Olson, \"AutoDock4 and AutoDockTools4: Automated "
    "docking with selective receptor flexibility\", Journal of Computational "
    "Chemistry 30 (2009) 2785-2791. DOI: 10.1002/jcc.21256"
)
CITATION_1001WAYS = (
    "M. M. Jaghoori, B. Bleijlevens, S. D. Olabarriaga, \"1001 Ways to run "
    "AutoDock Vina for virtual screening\", J. Comput.-Aided Mol. Des. 30 "
    "(2016) 237-249. DOI: 10.1007/s10822-016-9900-9"
)

ALL_CITATIONS = [
    ("AutoDock Vina (original)", CITATION_VINA_ORIGINAL),
    ("AutoDock Vina 1.2", CITATION_VINA_12),
    ("AutoDock-GPU", CITATION_GPU),
    ("AutoDock4 / AutoGrid (used by AutoDock-GPU)", CITATION_AD4),
    ("Virtual screening practices", CITATION_1001WAYS),
]

# ---------------------------------------------------------------------------
# Engines
# ---------------------------------------------------------------------------
# Which docking engine drives the run:
#   "vina" - AutoDock Vina  (single binary "vina"; vina.exe on Windows)
#   "gpu"  - AutoDock-GPU  (autodock_gpu_*wi style binaries; also needs the
#            "autogrid" program to compute affinity maps from the receptor)
ENGINE_LABEL = {
    "vina": "AutoDock Vina",
    "gpu": "AutoDock-GPU",
}
ENGINE_EXE_NAMES = {
    "vina": (["vina", "vina.exe"], "VINA_EXE"),
    "gpu": (["autodock_gpu", "autodock_gpu.exe",
             "autodock_gpu_64wi", "autodock_gpu_32wi", "autodock_gpu_16wi",
             "autodock_gpu_8wi", "autodock_gpu_128wi", "autodock_gpu_256wi",
             "autodock_gpu_64wi.exe", "autodock_gpu_32wi.exe",
             "autodock_gpu_16wi.exe", "autodock_gpu_8wi.exe",
             "autodock_gpu_128wi.exe", "autodock_gpu_256wi.exe",
             "autodock_cpu_64wi", "autodock_cpu_32wi", "autodock_cpu_16wi",
             "autodock_cpu_64wi.exe", "autodock_cpu_32wi.exe",
             "autodock_cpu_16wi.exe"],
            "AUTODOCK_GPU_EXE"),
}
AUTOGRID_EXE_NAMES = (["autogrid", "autogrid4", "autogrid.exe",
                       "autogrid4.exe"], "AUTOGRID_EXE")

CONFIG_FILENAME = ".adtx_manager.json"
LEGACY_CONFIG_FILENAMES = (".adt_manager.json",
                           ".autodock_vina_manager.json")

# Gas constant in kcal/(mol*K) - CODATA 2018 (8.314462618 J/(mol*K))
R_GAS_KCAL = 1.98720425864083e-3

# Two-sided 95% Student-t critical values by degrees of freedom.
T_TABLE_95 = {
    1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
    8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160,
    14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093,
    20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
    26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042,
    31: 2.040, 32: 2.037, 33: 2.035, 34: 2.032, 35: 2.030, 36: 2.028,
    37: 2.026, 38: 2.024, 39: 2.023, 40: 2.021, 45: 2.014, 50: 2.009,
    60: 2.000, 70: 1.994, 80: 1.990, 90: 1.987, 100: 1.984, 120: 1.980,
}

# Default scoring-function weights - exactly as in AutoDock Vina 1.2.x
DEFAULT_WEIGHTS = {
    "vina": {
        "gauss1": -0.035579, "gauss2": -0.005156, "repulsion": 0.840245,
        "hydrophobic": -0.035069, "hydrogen": -0.587439, "rot": 0.05846,
        "glue": 50.0,
    },
    "vinardo": {
        "gauss1": -0.045, "repulsion": 0.8, "hydrophobic": -0.035,
        "hydrogen": -0.600, "rot": 0.05846, "glue": 50.0,
    },
    "ad4": {
        "vdw": 0.1662, "hb": 0.1209, "elec": 0.1406, "dsolv": 0.1322,
        "rot": 0.2983, "glue": 50.0,
    },
}

DEFAULT_SETTINGS = {
    # Docking engine: "vina" or "gpu"
    "engine_sel": "vina",
    # Inputs
    "receptor": "",
    "flex": "",
    "maps": "",
    "ligand": "",
    "ligands_dir": "",
    "out_dir": "",
    # Search space (Vina: --center_*/--size_*; GPU: gridcenter/npts for
    # the autogrid maps, so the SAME questions apply)
    "center_x": 0.0, "center_y": 0.0, "center_z": 0.0,
    "size_x": 0.0, "size_y": 0.0, "size_z": 0.0,
    # AutoDock Vina scoring / search
    "scoring": "vina",
    "exhaustiveness": 8,
    "num_modes": 9,
    "min_rmsd": 1.0,
    "energy_range": 3.0,
    "max_evals": 0,
    # AutoDock-GPU search (LGA parameters)
    "gpu_nrun": 20,             # number of LGA runs (Vina exhaustiveness
                                 # plays a similar role per ligand)
    "gpu_nev": 0,               # 0 = use --heuristics / program default
    "gpu_ngen": 0,              # 0 = program default
    "gpu_lsmet": "ad",          # ad (ADADELTA) | sw (Solis-Wets)
    "gpu_lsit": 300,
    "gpu_psize": 150,
    "gpu_heuristics": 1,
    "gpu_autostop": 1,
    "gpu_devnum": 1,            # OpenCL/Cuda device number (1-based)
    # Technical
    "seed": 0,
    "cpu": 0,
    "spacing": 0.375,
    "verbosity": 1,
    "force_even_voxels": False,
    "autobox": True,
    # Manager-level options
    "engine": "parallel",        # parallel | batch (per-engine native batch)
    "replicates": 1,
    "hit_cutoff": None,          # kcal/mol; None = no early-hit flagging
    "top": 15,                   # rows shown in the console ranking
    "temperature": 298.15,       # K, for the Ki estimation
    "charts": True,              # generate charts (xlsx + png)
    # Interaction analysis and exports (pure Python, no external tools)
    "interactions": True,        # analyze poses vs receptor by distance
    "export_complexes": True,    # write receptor+ligand .pdb complexes
    "complex_dir": "",           # empty = <out_dir>/complexes
    "ligplots": True,            # one LigPlot-style .svg per ligand
                                # (the consensus of ALL its replicates)
    "ligplot_dir": "",           # empty = <out_dir>/ligplots
    # Scoring weights (per scoring function)
    "w_vina": dict(DEFAULT_WEIGHTS["vina"]),
    "w_vinardo": dict(DEFAULT_WEIGHTS["vinardo"]),
    "w_ad4": dict(DEFAULT_WEIGHTS["ad4"]),
}
# ============================================================================
# Application logo - large legible letters (block font, ASCII fallback)
# ============================================================================

_LOGO_FONT = {
    "A": [
        "  ███  ",
        " ██ ██ ",
        "██   ██",
        "███████",
        "██   ██",
        "██   ██",
    ],
    "D": [
        "██████ ",
        "██   ██",
        "██   ██",
        "██   ██",
        "██   ██",
        "██████ ",
    ],
    "T": [
        "████████",
        "   ██   ",
        "   ██   ",
        "   ██   ",
        "   ██   ",
        "   ██   ",
    ],
    "X": [
        "██    ██",
        " ██  ██ ",
        "  ████  ",
        "  ████  ",
        " ██  ██ ",
        "██    ██",
    ],
    "M": [
        "██     ██",
        "███   ███",
        "████ ████",
        "██ ███ ██",
        "██  █  ██",
        "██     ██",
    ],
    "N": [
        "██    ██",
        "███   ██",
        "████  ██",
        "██ ██ ██",
        "██  ████",
        "██   ███",
    ],
    "G": [
        " ██████ ",
        "██    ██",
        "██      ",
        "██   ███",
        "██    ██",
        " ██████ ",
    ],
    "E": [
        "███████",
        "██     ",
        "██     ",
        "██████ ",
        "██     ",
        "███████",
    ],
    "R": [
        "██████ ",
        "██   ██",
        "██   ██",
        "██████ ",
        "██  ██ ",
        "██   ██",
    ],
    " ": [
        "   ",
        "   ",
        "   ",
        "   ",
        "   ",
        "   ",
    ],
}

# Per-row gradient (deep blue -> teal) for the logo.
_LOGO_ROW_COLORS = ["38;5;33", "38;5;38", "38;5;44",
                    "38;5;43", "38;5;48", "38;5;49"]


def _render_logo(text, char="█"):
    """Render text with the block font. Returns a list of plain rows."""
    glyphs = []
    for ch in text.upper():
        glyph = _LOGO_FONT.get(ch)
        if glyph is None:
            glyph = [" " * 4] * 6  # unknown characters become blanks
        glyphs.append([row.replace("█", char) for row in glyph])
    if not glyphs:
        return []
    return [" ".join(g[r] for g in glyphs) for r in range(6)]


def logo_lines():
    """The application logo as colored lines (or plain text fallback)."""
    rows = _render_logo("ADTX MANAGER")
    width_needed = max(len(r) for r in rows) if rows else 40
    term = terminal_width(default=80)
    if rows and term >= width_needed + 1:
        colored = []
        for i, row in enumerate(rows):
            code = _LOGO_ROW_COLORS[i % len(_LOGO_ROW_COLORS)]
            if C.enabled:
                colored.append("\033[%sm%s\033[0m" % (code, row))
            else:
                colored.append(row)
        return colored
    # narrow terminal: plain but still clear
    return [C.bold("ADTX-MANAGER")]


def print_logo():
    for line in logo_lines():
        print(line)
    tail = "%s  %s" % (APP_TAGLINE, C.dim("v%s" % APP_VERSION))
    print(" " + C.dim(tail))
    print(" " + C.dim("by Xavier Clemente García · %s"
                      % APP_URL))
# ============================================================================
# Console look & feel: colors, box-drawing panels, menus
# ============================================================================

class _Palette:
    """ANSI color support with graceful degradation (NO_COLOR honored)."""

    def __init__(self):
        self.enabled = self._detect()

    @staticmethod
    def _detect():
        if os.environ.get("NO_COLOR"):
            return False
        if os.environ.get("TERM") == "dumb":
            return False
        try:
            if not sys.stdout.isatty():
                return False
            if os.name == "nt":
                # Best effort: try both raw WinAPI and the "os.system trick".
                import ctypes
                try:
                    kernel32 = ctypes.windll.kernel32
                    mode = ctypes.c_uint32()
                    handle = kernel32.GetStdHandle(-11)
                    if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
                        kernel32.SetConsoleMode(
                            handle, mode.value | 0x0004)  # VT processing
                        return True
                except Exception:
                    pass
                os.system("")  # reopens console, enabling ANSI on Win10+
            return True
        except Exception:
            return False

    def _wrap(self, code, text):
        if not self.enabled:
            return text
        return "\033[%sm%s\033[0m" % (code, text)

    def _hex(self, code, t):
        return self._wrap("38;5;%d" % code, t)

    # basic
    def cyan(self, t):
        return self._wrap("36", t)

    def blue(self, t):
        return self._wrap("34", t)

    def green(self, t):
        return self._wrap("32", t)

    def yellow(self, t):
        return self._wrap("33", t)

    def red(self, t):
        return self._wrap("31", t)

    def magenta(self, t):
        return self._wrap("35", t)

    def white(self, t):
        return self._wrap("37", t)

    # emphasis
    def bold(self, t):
        return self._wrap("1", t)

    def dim(self, t):
        return self._wrap("2", t)

    def underline(self, t):
        return self._wrap("4", t)

    def italic(self, t):
        return self._wrap("3", t)

    # backgrounds
    def bg_blue(self, t):
        return self._wrap("44", t)

    def bg_cyan(self, t):
        return self._wrap("46", t)

    def bg_green(self, t):
        return self._wrap("42", t)

    def bg_red(self, t):
        return self._wrap("41", t)

    def bg_yellow(self, t):
        return self._wrap("43", t)

    # 256-color accents used by the banner and the charts
    def sea(self, t):       # deep sea blue
        return self._hex(31, t)

    def lagoon(self, t):    # lagoon teal
        return self._hex(44, t)

    def reef(self, t):      # reef green
        return self._hex(71, t)

    def sun(self, t):       # sun amber
        return self._hex(214, t)

    def coral(self, t):     # coral red
        return self._hex(203, t)

    def ink(self, t):       # muted ink
        return self._hex(245, t)


C = _Palette()


def _can_unicode():
    """True if stdout can render box-drawing / block characters."""
    try:
        enc = getattr(sys.stdout, "encoding", None) or ""
        for ch in "\u2500\u2588\u00b5":
            ch.encode(enc)
        return True
    except Exception:
        return False


USE_UNICODE = _can_unicode()

# Box-drawing characters with ASCII fallbacks.
BOX = {
    "h": "\u2500" if USE_UNICODE else "-",
    "v": "\u2502" if USE_UNICODE else "|",
    "tl": "\u256d" if USE_UNICODE else "+",
    "tr": "\u256e" if USE_UNICODE else "+",
    "bl": "\u2570" if USE_UNICODE else "+",
    "br": "\u256f" if USE_UNICODE else "+",
    "dot": "\u00b7" if USE_UNICODE else "-",
    "block": "\u2588" if USE_UNICODE else "#",
}

# ANSI escape sequence (SGR) pattern, used to measure/truncate the VISIBLE
# length of colored strings: slicing a colored string directly can cut an
# escape sequence in half and leave the terminal in a broken color state.
_ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")


def _visible_len(text):
    """Length of *text* as seen on screen (ANSI escapes excluded)."""
    return len(_ANSI_RE.sub("", str(text)))


def _visible_truncate(text, width):
    """
    Truncate *text* to *width* VISIBLE characters, never cutting an ANSI
    escape sequence; any open style is closed with a final reset.
    """
    text = str(text)
    if _visible_len(text) <= width:
        return text
    out = []
    vis = 0
    i = 0
    while i < len(text):
        m = _ANSI_RE.match(text, i)
        if m:
            out.append(m.group(0))
            i = m.end()
            continue
        if vis >= width:
            break
        out.append(text[i])
        vis += 1
        i += 1
    out.append("\033[0m")
    return "".join(out)


def info(msg):
    print(msg)


def ok(msg):
    print(C.green("  [OK] ") + msg)


def warn(msg):
    print(C.yellow("  [!!]  ") + msg)


def err(msg):
    print(C.red("  [XX]  ") + msg)


def hr(char=None, width=None):
    w = width if width is not None else min(terminal_width(), 78)
    ch = char if char is not None else (BOX["h"] if USE_UNICODE else "-")
    print(C.dim(ch * w))


def rule(title="", width=None):
    """A horizontal rule with an optional embedded title: ── Title ────."""
    w = width if width is not None else min(terminal_width(), 78)
    if not title:
        return hr()
    if len(title) + 6 > w:
        print(C.bold(title))
        return
    pad_after = w - len(title) - 4
    line = ("%s %s %s" % (BOX["h"] * 2, title, BOX["h"] * pad_after))
    print(C.dim(line[:w]))


def panel(title, lines=None, width=None, color=None):
    """
    Draw a rounded panel with an embedded title.

    lines: list of already-colored strings (no left padding needed).
    """
    w = width if width is not None else min(terminal_width(), 78)
    lines = lines or []
    colorfn = color or (lambda t: C.bold(C.cyan(t)))
    top = "%s%s %s %s" % (BOX["tl"], BOX["h"], title,
                          BOX["h"] * max(1, w - len(title) - 6))
    print(colorfn(top[:w]))
    for ln in lines:
        for sub in ln.split("\n"):
            sub = _visible_truncate(sub, w - 4)
            body = "%s %s%s %s" % (BOX["v"], sub,
                                   " " * max(0, w - 4 - _visible_len(sub)),
                                   BOX["v"])
            print(body)
    print(colorfn("%s%s" % (BOX["bl"], BOX["h"] * (w - 1))))


def kv_rows(pairs, width=None, key_w=26):
    """Render (key, value) pairs as padded rows for use inside panels."""
    return ["%s %s" % (C.bold(k.ljust(key_w)[:key_w]), v)
            for k, v in pairs]


def fmt_cmd(cmd):
    """Render a command list as a user-readable string."""
    if os.name == "nt":
        return subprocess.list2cmdline([str(c) for c in cmd])
    return " ".join(shlex.quote(str(c)) for c in cmd)


def terminal_width(default=80):
    try:
        return shutil.get_terminal_size((default, 24)).columns
    except Exception:
        return default


def print_kv(pairs, key_w=27):
    for k, v in pairs:
        print("  " + C.bold(k.ljust(key_w)[:key_w]) + str(v))


def ask_menu(title, items, footer="0) Back", prompt="Choose an option",
             width=None):
    """
    Draw an interactive numbered menu and return the chosen key.

    items: list of (key, label, hint) tuples - hint may be "".
    """
    w = width if width is not None else min(terminal_width(), 78)
    top = "%s%s %s %s" % (BOX["tl"], BOX["h"], title,
                          BOX["h"] * max(1, w - len(title) - 6))
    print()
    print(C.bold(C.cyan(top[:w])))
    n_w = max(3, len(str(len(items))) + 2)
    for i, (key, label, hint) in enumerate(items, 1):
        num = C.bold(C.green("[%d]" % i).ljust(n_w))
        row = " %s %s %s" % (BOX["v"], num, label)
        if hint:
            pad = max(1, w - len(label) - n_w - 9)
            row += " " + _visible_truncate(C.dim(hint), pad + 2)
        print(_visible_truncate(row, w + 8))
    print(C.bold(C.cyan("%s%s" % (BOX["bl"], BOX["h"] * (w - 1)))))
    if footer:
        print("  " + C.dim(footer))
    while True:
        choice = ask("%s" % prompt, "1")
        if not choice:
            choice = "1"
        if choice == "0":
            # the footer promises "0) Back": honor it when the menu has
            # a back/exit item (its key is returned); otherwise warn
            last_key = str(items[-1][0]).lower() if items else ""
            if last_key in ("back", "exit"):
                return items[-1][0]
            warn("This menu has no 0/back option: type a number between "
                 "1 and %d (or press Ctrl+C to exit)." % len(items))
            continue
        if choice.isdigit():
            idx = int(choice)
            if 1 <= idx <= len(items):
                return items[idx - 1][0]
        # accept direct keys too
        for key, _label, _hint in items:
            if choice.lower() == str(key).lower():
                return key
        warn("Invalid option: type a number between 1 and %d, the option "
             "key, or 0 to go back." % len(items))


# ============================================================================
# Interactive input helpers (used by the wizard)
# ============================================================================

class InputClosed(Exception):
    pass


def _read_line():
    try:
        return input()
    except EOFError:
        raise InputClosed()


def clean_path(raw):
    """Normalize a user-typed path: strip quotes and resolve ~."""
    raw = (raw or "").strip().strip('"').strip("'")
    if raw:
        return str(Path(raw).expanduser())
    return ""


def ask(prompt, default=None, required=False):
    """Ask for free text. Empty answer returns the default."""
    if default is not None and str(default) != "":
        prompt = "%s [%s]: " % (prompt, default)
    else:
        prompt = "%s: " % prompt
    while True:
        sys.stdout.write(prompt)
        sys.stdout.flush()
        val = _read_line().strip()
        if val:
            return val
        if default is not None and str(default) != "":
            return default
        if not required:
            return "" if default is None else default
        warn("A value is required.")


def ask_float(prompt, default, lo=None, hi=None):
    while True:
        raw = ask(prompt, default)
        try:
            val = float(raw)
        except ValueError:
            warn("Please enter a number.")
            continue
        if lo is not None and val < lo:
            warn("Value must be >= %g." % lo)
            continue
        if hi is not None and val > hi:
            warn("Value must be <= %g." % hi)
            continue
        return val


def ask_int(prompt, default, lo=None, hi=None):
    while True:
        raw = ask(prompt, default)
        try:
            val = int(raw)
        except ValueError:
            warn("Please enter an integer.")
            continue
        if lo is not None and val < lo:
            warn("Value must be >= %d." % lo)
            continue
        if hi is not None and val > hi:
            warn("Value must be <= %d." % hi)
            continue
        return val


def ask_choice(prompt, choices, default):
    """choices: list of allowed strings (lowercase)."""
    shown = "/".join(choices)
    while True:
        raw = ask("%s (%s)" % (prompt, shown), default).lower()
        if raw in choices:
            return raw
        warn("Please choose one of: %s" % shown)


def ask_yes_no(prompt, default=True):
    d = "Y/n" if default else "y/N"
    while True:
        raw = ask("%s [%s]" % (prompt, d)).lower()
        if not raw:
            return default
        if raw in ("y", "yes", "si", "sí"):
            return True
        if raw in ("n", "no"):
            return False
        warn("Please answer y or n.")


def ask_path(prompt, default="", kind="any", must_exist=True):
    """Ask for a filesystem path. kind: file | dir | any."""
    while True:
        raw = clean_path(ask(prompt, default if default else None))
        if not raw:
            if kind in ("file", "dir"):
                warn("A path is required here (or restart with Ctrl+C).")
                continue
            return ""
        p = Path(raw)
        if must_exist and not p.exists():
            warn("Path does not exist: %s" % raw)
            continue
        if kind == "file" and must_exist and not p.is_file():
            warn("Not a file: %s" % raw)
            continue
        if kind == "dir" and must_exist and not p.is_dir():
            warn("Not a directory: %s" % raw)
            continue
        return str(p)


# ============================================================================
# Science helpers: Ki estimation and replicate statistics
# ============================================================================

def ki_molar(dg_kcal, temperature=298.15):
    """
    Estimated inhibition constant from a binding score.

    Ki = exp(dG / (R*T)) with dG in kcal/mol, R = 1.9872e-3 kcal/(mol*K).
    Assumes dG equals the (empirical) docking score - see the README.
    """
    return math.exp(dg_kcal / (R_GAS_KCAL * temperature))


def ki_readable(molar, ascii_only=False):
    """Format a molar Ki with a sensible unit (M/mM/uM/nM/pM)."""
    micro = "uM" if ascii_only else "\u00b5M"
    if molar >= 1.0:
        return "%.2f M" % molar
    steps = [(1e-3, "mM"), (1e-6, micro), (1e-9, "nM"), (1e-12, "pM")]
    for threshold, unit in steps:
        if molar >= threshold:
            return "%.2f %s" % (molar / threshold, unit)
    return "%.2e M" % molar


def t_crit(df):
    if df in T_TABLE_95:
        return T_TABLE_95[df]
    # normal-approximation fallback for very large df
    if df > 120:
        return 1.960
    # interpolate between the two nearest tabulated values
    keys = sorted(T_TABLE_95)
    lo = max(k for k in keys if k <= df)
    hi = min(k for k in keys if k >= df)
    if lo == hi:
        return T_TABLE_95[lo]
    w = (df - lo) / float(hi - lo)
    return T_TABLE_95[lo] * (1.0 - w) + T_TABLE_95[hi] * w


def replicate_stats(values):
    """
    Mean, sample SD, SEM and 95% CI of a list of replicate scores
    (commonly the best score of each independent docking run).
    """
    n = len(values)
    if n == 0:
        return {"n": 0, "mean": None, "sd": None, "sem": None,
                "ci_lo": None, "ci_hi": None, "cv": None}
    mean = statistics.mean(values)
    out = {"n": n, "mean": mean, "sd": None, "sem": None,
           "ci_lo": None, "ci_hi": None, "cv": None}
    if n >= 2:
        sd = statistics.stdev(values)
        sem = sd / math.sqrt(n)
        t = t_crit(n - 1)
        out.update({
            "sd": sd, "sem": sem,
            "ci_lo": mean - t * sem, "ci_hi": mean + t * sem,
            "cv": (abs(sd / mean) * 100.0) if mean != 0 else None,
        })
    return out
def _xml_escape(text):
    return (str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def _col_letter(index):
    """1-based column index -> A, B, ... AA style letters."""
    letters = ""
    while index > 0:
        index, rem = divmod(index - 1, 26)
        letters = chr(65 + rem) + letters
    return letters


class XlsxWriter:
    """
    A tiny but valid .xlsx (SpreadsheetML) writer.

    Supports: multiple sheets, bold header on colored fill, per-column number
    formats, frozen first row, autofilter, column widths, and a "hit"
    highlight style. Enough for clean, professional result tables without
    any third-party dependency.
    """

    STYLE_F3 = "f3"        # 0.000
    STYLE_SCI = "sci"      # 0.00E+00
    STYLE_F2 = "f2"        # 0.00
    STYLE_HIT = "hit"      # green bold on light green fill
    STYLE_BOLD = "bold"
    STYLE_HEADER = "header"    # bold white on the dark blue fill

    def __init__(self):
        self.sheets = []   # (name, header, rows, col_styles, hit_col)
        self.charts = []   # per-sheet chart definitions (see add_chart)

    def add_sheet(self, name, header, rows, col_styles=None,
                  hit_col=None, autofilter=True):
        name = re.sub(r'[\[\]:*?/\\"]', "_", name)[:31]
        self.sheets.append({
            "name": name, "header": header,
            "rows": rows, "col_styles": col_styles or [],
            "hit_col": hit_col, "autofilter": autofilter,
        })

    def add_chart(self, sheet_name, kind, title, anchor, series,
                  x_title=None, y_title=None, size=(8, 15),
                  grouping="clustered", legend=None):
        """
        Attach a native chart to a sheet.

        kind: "barh" (horizontal bars) | "col" (vertical bars, histogram)
              | "scatter"
        grouping: "clustered" (default) | "stacked" (bar charts only;
              multi-series bar charts become stacked bars, as used for
              the per-ligand interaction breakdown)
        legend: None = automatic (shown when the chart has more than one
              series); True/False forces it on/off.
        anchor: (col, row) 0-based top-left cell for the chart.
        series: list of dicts:
          {"name": str, "cat": [..strings..] or None,
           "val": [..numbers..], "x": [..], "y": [..],
           "err_plus": [..], "err_minus": [..],
           "cat_ref": "'Sheet'!$A$2:$A$16", "val_ref": ...,
           "color": "RRGGBB"}
        size: (cols, rows) the chart occupies on the sheet.
        """
        sheet_idx = None
        for i, s in enumerate(self.sheets):
            if s["name"] == sheet_name:
                sheet_idx = i
                break
        if sheet_idx is None:
            raise ValueError("unknown sheet: %s" % sheet_name)
        self.charts.append({
            "sheet_idx": sheet_idx, "kind": kind, "title": title,
            "anchor": anchor, "series": series,
            "x_title": x_title, "y_title": y_title, "size": size,
            "grouping": grouping, "legend": legend,
        })

    # -- internals ----------------------------------------------------------

    @staticmethod
    def _style_id(tag):
        return {"header": 1, "f3": 2, "sci": 3, "f2": 4, "bold": 5,
                "hit": 6}.get(tag, 0)

    def _cell_xml(self, row, col, value, style):
        ref = "%s%d" % (_col_letter(col), row)
        s = self._style_id(style)
        s_attr = ' s="%d"' % s if s else ""
        if value is None or value == "":
            return ""
        if isinstance(value, bool):
            value = "YES" if value else "NO"
        if isinstance(value, (int, float)):
            if isinstance(value, float) and (math.isnan(value) or
                                              math.isinf(value)):
                return ""          # NaN/inf cells are left blank
            return '<c r="%s"%s><v>%r</v></c>' % (ref, s_attr, value)
        return ('<c r="%s"%s t="inlineStr"><is><t xml:space="preserve">'
                '%s</t></is></c>' % (ref, s_attr, _xml_escape(value)))

    def _sheet_xml(self, sheet):
        header = sheet["header"]
        rows = sheet["rows"]
        n_cols = len(header)
        n_rows = len(rows) + 1

        # column widths from content
        widths = []
        for c in range(n_cols):
            cells = [str(header[c])] + [
                str(r[c]) if c < len(r) else "" for r in rows]
            width = max(len(x) for x in cells) + 2
            widths.append(max(9, min(46, width)))

        cols_xml = "".join(
            '<col min="%d" max="%d" width="%.1f" customWidth="1"/>'
            % (i + 1, i + 1, w) for i, w in enumerate(widths))

        parts = []
        header_cells = []
        for c, h in enumerate(header, 1):
            header_cells.append(self._cell_xml(1, c, h, self.STYLE_HEADER))
        parts.append('<row r="1">%s</row>' % "".join(header_cells))

        col_styles = sheet["col_styles"]
        hit_col = sheet["hit_col"]
        for r_idx, row in enumerate(rows, 2):
            cells = []
            for c in range(n_cols):
                value = row[c] if c < len(row) else None
                style = col_styles[c] if c < len(col_styles) else None
                if hit_col is not None and c == hit_col and \
                        str(value or "").upper().startswith("YES"):
                    style = self.STYLE_HIT
                cells.append(self._cell_xml(r_idx, c + 1, value, style))
            parts.append('<row r="%d">%s</row>' % (r_idx, "".join(cells)))

        filter_xml = ""
        if sheet["autofilter"] and n_rows > 1 and n_cols > 0:
            ref = "A1:%s%d" % (_col_letter(n_cols), n_rows)
            filter_xml = '<autoFilter ref="%s"/>' % ref

        drawing_xml = sheet.get("drawing_rid")
        drawing = ('<drawing r:id="%s"/>' % drawing_xml
                   if drawing_xml else "")

        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<worksheet xmlns="http://schemas.openxmlformats.org/'
            'spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/'
            '2006/relationships">'
            '<sheetViews><sheetView workbookViewId="0">'
            '<pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" '
            'state="frozen"/></sheetView></sheetViews>'
            '<cols>%s</cols>'
            '<sheetData>%s</sheetData>%s%s'
            '</worksheet>' % (cols_xml, "".join(parts), filter_xml,
                             drawing)
        )

    def _styles_xml(self):
        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<styleSheet xmlns="http://schemas.openxmlformats.org/'
            'spreadsheetml/2006/main">'
            '<numFmts count="2">'
            '<numFmt numFmtId="164" formatCode="0.000"/>'
            '<numFmt numFmtId="165" formatCode="0.00E+00"/>'
            '</numFmts>'
            '<fonts count="4">'
            '<font><sz val="11"/><name val="Calibri"/></font>'
            '<font><b/><sz val="11"/><color rgb="FFFFFFFF"/>'
            '<name val="Calibri"/></font>'
            '<font><b/><sz val="11"/><color rgb="FF006100"/>'
            '<name val="Calibri"/></font>'
            '<font><b/><sz val="11"/><name val="Calibri"/></font>'
            '</fonts>'
            '<fills count="4">'
            '<fill><patternFill patternType="none"/></fill>'
            '<fill><patternFill patternType="gray125"/></fill>'
            '<fill><patternFill patternType="solid">'
            '<fgColor rgb="FF1F4E79"/><bgColor indexed="64"/>'
            '</patternFill></fill>'
            '<fill><patternFill patternType="solid">'
            '<fgColor rgb="FFC6EFCE"/><bgColor indexed="64"/>'
            '</patternFill></fill>'
            '</fills>'
            '<borders count="1">'
            '<border><left/><right/><top/><bottom/><diagonal/></border>'
            '</borders>'
            '<cellStyleXfs count="1">'
            '<xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>'
            '</cellStyleXfs>'
            '<cellXfs count="7">'
            '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
            '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" '
            'applyFont="1" applyFill="1"/>'
            '<xf numFmtId="164" fontId="0" fillId="0" borderId="0" xfId="0" '
            'applyNumberFormat="1"/>'
            '<xf numFmtId="165" fontId="0" fillId="0" borderId="0" xfId="0" '
            'applyNumberFormat="1"/>'
            '<xf numFmtId="2" fontId="0" fillId="0" borderId="0" xfId="0" '
            'applyNumberFormat="1"/>'
            '<xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" '
            'applyFont="1"/>'
            '<xf numFmtId="0" fontId="2" fillId="3" borderId="0" xfId="0" '
            'applyFont="1" applyFill="1"/>'
            '</cellXfs>'
            '<cellStyles count="1">'
            '<cellStyle name="Normal" xfId="0" builtinId="0"/>'
            '</cellStyles>'
            '</styleSheet>'
        )

    # ------------------------------------------------------------------
    # Native chart support (drawingml chart XML)
    # ------------------------------------------------------------------

    @staticmethod
    def _pt_cache(vals, numeric=True, fmt="0.00"):
        vals = [v for v in vals]
        parts = ['<c:ptCount val="%d"/>' % len(vals)]
        for i, v in enumerate(vals):
            if v is None:
                continue
            if numeric:
                parts.append('<c:pt idx="%d"><c:v>%s</c:v></c:pt>'
                             % (i, ("%.6g" % v)))
            else:
                parts.append('<c:pt idx="%d"><c:v>%s</c:v></c:pt>'
                             % (i, _xml_escape(str(v))))
        return "".join(parts)

    @staticmethod
    def _rich_title(title, size=1200):
        return (
            '<c:title><c:tx><c:rich><a:bodyPr/><a:lstStyle/>'
            '<a:p><a:pPr><a:defRPr sz="%d" b="1">'
            '<a:solidFill><a:srgbClr val="333333"/></a:solidFill>'
            '</a:defRPr></a:pPr>'
            '<a:r><a:rPr lang="en-US" sz="%d" b="1">'
            '<a:solidFill><a:srgbClr val="333333"/></a:solidFill>'
            '</a:rPr><a:t>%s</a:t></a:r></a:p></c:rich></c:tx>'
            '<c:overlay val="0"/></c:title>'
            % (size, size, _xml_escape(title))
        )

    @staticmethod
    def _axis_title(title):
        if not title:
            return ""
        return (
            '<c:title><c:tx><c:rich><a:bodyPr/><a:lstStyle/>'
            '<a:p><a:r><a:rPr lang="en-US" sz="1000" b="1">'
            '<a:solidFill><a:srgbClr val="595959"/></a:solidFill>'
            '</a:rPr><a:t>%s</a:t></a:r></a:p></c:rich></c:tx>'
            '<c:overlay val="0"/></c:title>' % _xml_escape(title)
        )

    def _bar_ser_xml(self, ser, color, horizontal, idx=0):
        out = ['<c:idx val="%d"/><c:order val="%d"/>' % (idx, idx)]
        name = ser.get("name", "")
        out.append(
            '<c:tx><c:strRef><c:f>%s</c:f><c:strCache>%s</c:strCache>'
            '</c:strRef></c:tx>'
            % (_xml_escape(ser.get("name_ref", 'Charts!$A$1')),
               self._pt_cache([name], numeric=False)))
        out.append(
            '<c:spPr><a:solidFill><a:srgbClr val="%s"/></a:solidFill>'
            '<a:ln><a:noFill/></a:ln></c:spPr>' % color)
        out.append('<c:invertIfNegative val="0"/>')
        # custom error bars (mean +/- SD); Excel renders the whiskers,
        # LibreOffice currently shows plain bars (SD stays in the data)
        if ser.get("err_plus") is not None and \
                ser.get("err_minus") is not None:
            out.append(
                '<c:errBars><c:errDir val="y"/><c:errBarType val="both"/>'
                '<c:errValType val="cust"/><c:noEndCap val="0"/>'
                '<c:plus><c:numRef><c:f>%s</c:f><c:numCache>%s'
                '</c:numCache></c:numRef></c:plus>'
                '<c:minus><c:numRef><c:f>%s</c:f><c:numCache>%s'
                '</c:numCache></c:numRef></c:minus>'
                '<c:spPr><a:ln w="15875"><a:solidFill>'
                '<a:srgbClr val="595959"/></a:solidFill></a:ln></c:spPr>'
                '</c:errBars>'
                % (_xml_escape(ser.get("err_plus_ref", "")),
                   self._pt_cache(ser["err_plus"]),
                   _xml_escape(ser.get("err_minus_ref", "")),
                   self._pt_cache(ser["err_minus"])))
        cats = ser.get("cat")
        if cats is not None:
            out.append(
                '<c:cat><c:strRef><c:f>%s</c:f><c:strCache>%s'
                '</c:strCache></c:strRef></c:cat>'
                % (_xml_escape(ser.get("cat_ref", "")),
                   self._pt_cache(cats, numeric=False)))
        out.append(
            '<c:val><c:numRef><c:f>%s</c:f><c:numCache>'
            '<c:formatCode>0.00</c:formatCode>%s</c:numCache>'
            '</c:numRef></c:val>'
            % (_xml_escape(ser.get("val_ref", "")),
               self._pt_cache(ser.get("val", []))))
        return "<c:ser>%s</c:ser>" % "".join(out)

    def _chart_xml(self, chart, chart_id):
        kind = chart["kind"]
        ax1, ax2 = 1000000 + chart_id * 10, 1000001 + chart_id * 10
        series_xml = []
        palette = ["1F4E79", "2E9E8F", "E97132", "7B50A0",
                   "C00000", "BF8F00", "3178C6", "548235"]
        for i, ser in enumerate(chart["series"]):
            color = ser.get("color") or palette[i % len(palette)]
            if kind in ("barh", "col"):
                series_xml.append(self._bar_ser_xml(ser, color,
                                                     kind == "barh", i))
            else:  # scatter
                series_xml.append(self._scatter_ser_xml(ser, color))
        body = "".join(series_xml)

        if kind in ("barh", "col"):
            gap = "40"
            grouping = chart.get("grouping") or "clustered"
            overlap = ('<c:overlap val="100"/>' if grouping == "stacked"
                       else "")
            chart_el = (
                '<c:barChart><c:barDir val="%s"/>'
                '<c:grouping val="%s"/><c:varyColors val="0"/>'
                '%s<c:gapWidth val="%s"/>%s'
                '<c:axId val="%d"/><c:axId val="%d"/></c:barChart>'
                % ("bar" if kind == "barh" else "col", grouping, body, gap,
                   overlap, ax1, ax2))
            cat_pos = "l" if kind == "barh" else "b"
            val_pos = "b" if kind == "barh" else "l"
            # category axis title / value axis title, depending on the
            # orientation: barh -> values run horizontally
            cat_title = chart.get("y_title") if kind == "barh" \
                else chart.get("x_title")
            val_title = chart.get("x_title") if kind == "barh" \
                else chart.get("y_title")
            axes = (
                '<c:catAx><c:axId val="%d"/>'
                '<c:scaling><c:orientation val="%s"/></c:scaling>'
                '<c:delete val="0"/><c:axPos val="%s"/>'
                '<c:majorGridlines/>%s'
                '<c:numFmt formatCode="General" sourceLinked="1"/>'
                '<c:majorTickMark val="none"/><c:minorTickMark val="none"/>'
                '<c:tickLblPos val="nextTo"/>'
                '<c:spPr><a:ln w="9525"><a:solidFill>'
                '<a:srgbClr val="BFBFBF"/></a:solidFill></a:ln></c:spPr>'
                '<c:crossAx val="%d"/><c:crosses val="autoZero"/>'
                '<c:lblAlgn val="ctr"/><c:lblOffset val="100"/></c:catAx>'
                '<c:valAx><c:axId val="%d"/>'
                '<c:scaling><c:orientation val="minMax"/></c:scaling>'
                '<c:delete val="0"/><c:axPos val="%s"/>'
                '<c:majorGridlines/>%s'
                '<c:numFmt formatCode="0.0" sourceLinked="0"/>'
                '<c:majorTickMark val="none"/><c:minorTickMark val="none"/>'
                '<c:tickLblPos val="nextTo"/>'
                '<c:crossAx val="%d"/><c:crosses val="autoZero"/>'
                '<c:crossBetween val="between"/></c:valAx>'
                % (ax1, "maxMin" if kind == "barh" else "minMax",
                   cat_pos, self._axis_title(cat_title), ax2, ax2,
                   val_pos, self._axis_title(val_title), ax1))
        else:  # scatter
            chart_el = (
                '<c:scatterChart><c:scatterStyle val="lineMarker"/>'
                '<c:varyColors val="0"/>%s'
                '<c:axId val="%d"/><c:axId val="%d"/></c:scatterChart>'
                % (body, ax1, ax2))
            axes = (
                '<c:valAx><c:axId val="%d"/>'
                '<c:scaling><c:orientation val="minMax"/></c:scaling>'
                '<c:delete val="0"/><c:axPos val="b"/>'
                '<c:majorGridlines/>%s'
                '<c:numFmt formatCode="General" sourceLinked="1"/>'
                '<c:majorTickMark val="none"/><c:minorTickMark val="none"/>'
                '<c:tickLblPos val="nextTo"/>'
                '<c:crossAx val="%d"/><c:crosses val="autoZero"/></c:valAx>'
                '<c:valAx><c:axId val="%d"/>'
                '<c:scaling><c:orientation val="minMax"/></c:scaling>'
                '<c:delete val="0"/><c:axPos val="l"/>'
                '<c:majorGridlines/>%s'
                '<c:numFmt formatCode="0.00" sourceLinked="0"/>'
                '<c:majorTickMark val="none"/><c:minorTickMark val="none"/>'
                '<c:tickLblPos val="nextTo"/>'
                '<c:crossAx val="%d"/><c:crosses val="autoZero"/></c:valAx>'
                % (ax1, self._axis_title(chart.get("x_title")), ax2,
                   ax2, self._axis_title(chart.get("y_title")), ax1))

        show_legend = chart.get("legend")
        if show_legend is None:
            show_legend = len(chart["series"]) > 1
        legend_xml = ""
        if show_legend:
            legend_xml = ('<c:legend><c:legendPos val="r"/>'
                          '<c:overlay val="0"/>'
                          '<c:txPr><a:bodyPr/><a:lstStyle/><a:p><a:pPr>'
                          '<a:defRPr sz="900"/></a:pPr><a:endParaRPr '
                          'lang="en-US"/></a:p></c:txPr></c:legend>')

        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<c:chartSpace xmlns:c="http://schemas.openxmlformats.org/'
            'drawingml/2006/chart" xmlns:a="http://schemas.openxmlformats.'
            'org/drawingml/2006/main" xmlns:r="http://schemas.openxmlformats.'
            'org/officeDocument/2006/relationships">'
            '<c:date1904 val="0"/><c:lang val="en-US"/>'
            '<c:roundedCorners val="0"/>'
            '<c:chart>%s<c:autoTitleDeleted val="0"/><c:plotArea>'
            '<c:layout/>%s%s</c:plotArea>%s'
            '<c:plotVisOnly val="1"/><c:dispBlanksAs val="gap"/>'
            '</c:chart>'
            '<c:spPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill>'
            '<a:ln><a:noFill/></a:ln></c:spPr>'
            '</c:chartSpace>'
            % (self._rich_title(chart["title"]), chart_el,
               axes, legend_xml)
        )

    def _scatter_ser_xml(self, ser, color):
        out = ['<c:idx val="0"/><c:order val="0"/>']
        out.append(
            '<c:tx><c:strRef><c:f>%s</c:f><c:strCache>%s</c:strCache>'
            '</c:strRef></c:tx>'
            % (_xml_escape(ser.get("name_ref", 'Charts!$A$1')),
               self._pt_cache([ser.get("name", "")], numeric=False)))
        out.append(
            '<c:spPr><a:ln w="19050"><a:noFill/></a:ln></c:spPr>')
        out.append(
            '<c:marker><c:symbol val="circle"/><c:size val="6"/>'
            '<c:spPr><a:solidFill><a:srgbClr val="%s"/></a:solidFill>'
            '<a:ln><a:solidFill><a:srgbClr val="%s"/></a:solidFill></a:ln>'
            '</c:spPr></c:marker>' % (color, color))
        out.append(
            '<c:xVal><c:numRef><c:f>%s</c:f><c:numCache>%s</c:numCache>'
            '</c:numRef></c:xVal>'
            % (_xml_escape(ser.get("x_ref", "")),
               self._pt_cache(ser.get("x", []))))
        out.append(
            '<c:yVal><c:numRef><c:f>%s</c:f><c:numCache>'
            '<c:formatCode>0.00</c:formatCode>%s</c:numCache>'
            '</c:numRef></c:yVal>'
            % (_xml_escape(ser.get("y_ref", "")),
               self._pt_cache(ser.get("y", []))))
        out.append('<c:smooth val="0"/>')
        return "<c:ser>%s</c:ser>" % "".join(out)

    def _drawing_xml(self, anchors):
        """anchors: list of (rid, col, row, cols, rows)."""
        frames = []
        for i, (rid, col, row, ncols, nrows) in enumerate(anchors, 1):
            frames.append(
                '<xdr:twoCellAnchor editAs="oneCell">'
                '<xdr:from><xdr:col>%d</xdr:col><xdr:colOff>0</xdr:colOff>'
                '<xdr:row>%d</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:from>'
                '<xdr:to><xdr:col>%d</xdr:col><xdr:colOff>0</xdr:colOff>'
                '<xdr:row>%d</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:to>'
                '<xdr:graphicFrame macro="">'
                '<xdr:nvGraphicFramePr>'
                '<xdr:cNvPr id="%d" name="Chart %d"/>'
                '<xdr:cNvGraphicFramePr/></xdr:nvGraphicFramePr>'
                '<xdr:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/>'
                '</xdr:xfrm>'
                '<a:graphic><a:graphicData uri="http://schemas.'
                'openxmlformats.org/drawingml/2006/chart">'
                '<c:chart xmlns:c="http://schemas.openxmlformats.org/'
                'drawingml/2006/chart" xmlns:r="http://schemas.'
                'openxmlformats.org/officeDocument/2006/relationships" '
                'r:id="%s"/></a:graphicData></a:graphic>'
                '</xdr:graphicFrame><xdr:clientData/>'
                '</xdr:twoCellAnchor>'
                % (col, row, col + ncols, row + nrows, i + 1, i, rid))
        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            '<xdr:wsDr xmlns:xdr="http://schemas.openxmlformats.org/'
            'drawingml/2006/spreadsheetDrawing" xmlns:a="http://schemas.'
            'openxmlformats.org/drawingml/2006/main">%s</xdr:wsDr>'
            % "".join(frames))

    def save(self, path, title="adtX-Manager results"):
        import zipfile
        path = Path(path)
        n = len(self.sheets)
        now = datetime.now().strftime("%Y-%m-%dT%H:%M:%SZ")

        workbook_sheets = "".join(
            '<sheet name="%s" sheetId="%d" r:id="rId%d"/>'
            % (_xml_escape(s["name"]), i + 1, i + 1)
            for i, s in enumerate(self.sheets))
        rels = "".join(
            '<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/'
            'officeDocument/2006/relationships/worksheet" '
            'Target="worksheets/sheet%d.xml"/>' % (i + 1, i + 1)
            for i in range(n))
        rels += ('<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org'
                 '/officeDocument/2006/relationships/styles" '
                 'Target="styles.xml"/>' % (n + 1))
        overrides = "".join(
            '<Override PartName="/xl/worksheets/sheet%d.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.'
            'spreadsheetml.worksheet+xml"/>' % (i + 1)
            for i in range(n))

        # ---- chart plumbing: one drawing per sheet, one part per chart ---
        by_sheet = {}
        for ch in self.charts:
            by_sheet.setdefault(ch["sheet_idx"], []).append(ch)
        drawing_rids = {}   # sheet_idx -> rid referenced by the worksheet
        chart_parts = []    # (part_name, xml)
        content_overrides = []
        chart_seq = 0
        drawing_seq = 0
        sheet_rels = {}     # sheet_idx -> rels xml body
        for s_idx, chs in sorted(by_sheet.items()):
            drawing_seq += 1
            rid = "rIdDrw%d" % drawing_seq
            drawing_rids[s_idx] = rid
            anchors = []
            d_rels = []
            for ch in chs:
                chart_seq += 1
                chart_parts.append((
                    "xl/charts/chart%d.xml" % chart_seq,
                    self._chart_xml(ch, chart_seq)))
                d_rels.append(
                    '<Relationship Id="rIdC%d" Type="http://schemas.'
                    'openxmlformats.org/officeDocument/2006/relationships/'
                    'chart" Target="../charts/chart%d.xml"/>'
                    % (chart_seq, chart_seq))
                col, row = ch["anchor"]
                ncols, nrows = ch["size"]
                anchors.append(("rIdC%d" % chart_seq, col, row,
                                ncols, nrows))
            chart_parts.append((
                "xl/drawings/drawing%d.xml" % drawing_seq,
                self._drawing_xml(anchors)))
            chart_parts.append((
                "xl/drawings/_rels/drawing%d.xml.rels" % drawing_seq,
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                '<Relationships xmlns="http://schemas.openxmlformats.org/'
                'package/2006/relationships">%s</Relationships>'
                % "".join(d_rels)))
            sheet_rels[s_idx] = (
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                '<Relationships xmlns="http://schemas.openxmlformats.org/'
                'package/2006/relationships">'
                '<Relationship Id="%s" Type="http://schemas.'
                'openxmlformats.org/officeDocument/2006/relationships/'
                'drawing" Target="../drawings/drawing%d.xml"/>'
                '</Relationships>' % (rid, drawing_seq))
            content_overrides.append(
                '<Override PartName="/xl/drawings/drawing%d.xml" '
                'ContentType="application/vnd.openxmlformats-officedocument.'
                'drawing+xml"/>' % drawing_seq)
            content_overrides.append(
                '<Override PartName="/xl/worksheets/_rels/sheet%d.xml.rels"'
                ' ContentType="application/vnd.openxmlformats-package.'
                'relationships+xml"/>' % (s_idx + 1))
        for i in range(1, chart_seq + 1):
            content_overrides.append(
                '<Override PartName="/xl/charts/chart%d.xml" '
                'ContentType="application/vnd.openxmlformats-officedocument.'
                'drawingml.chart+xml"/>' % i)
        overrides += "".join(content_overrides)

        with zipfile.ZipFile(str(path), "w", zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("[Content_Types].xml",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<Types xmlns="http://schemas.openxmlformats.org/'
                        'package/2006/content-types">'
                        '<Default Extension="rels" ContentType="application/'
                        'vnd.openxmlformats-package.relationships+xml"/>'
                        '<Default Extension="xml" ContentType="application/xml"/>'
                        '<Override PartName="/xl/workbook.xml" ContentType='
                        '"application/vnd.openxmlformats-officedocument.'
                        'spreadsheetml.sheet.main+xml"/>'
                        + overrides +
                        '<Override PartName="/xl/styles.xml" ContentType='
                        '"application/vnd.openxmlformats-officedocument.'
                        'spreadsheetml.styles+xml"/>'
                        '<Override PartName="/docProps/core.xml" ContentType='
                        '"application/vnd.openxmlformats-package.'
                        'core-properties+xml"/>'
                        '<Override PartName="/docProps/app.xml" ContentType='
                        '"application/vnd.openxmlformats-officedocument.'
                        'extended-properties+xml"/>'
                        '</Types>')
            zf.writestr("_rels/.rels",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<Relationships xmlns="http://schemas.openxmlformats.'
                        'org/package/2006/relationships">'
                        '<Relationship Id="rId1" Type="http://schemas.'
                        'openxmlformats.org/officeDocument/2006/'
                        'relationships/officeDocument" Target="xl/workbook.xml"/>'
                        '<Relationship Id="rId2" Type="http://schemas.'
                        'openxmlformats.org/package/2006/relationships/'
                        'metadata/core-properties" Target="docProps/core.xml"/>'
                        '<Relationship Id="rId3" Type="http://schemas.'
                        'openxmlformats.org/officeDocument/2006/'
                        'relationships/extended-properties" '
                        'Target="docProps/app.xml"/>'
                        '</Relationships>')
            zf.writestr("docProps/core.xml",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<cp:coreProperties xmlns:cp="http://schemas.'
                        'openxmlformats.org/package/2006/metadata/'
                        'core-properties" xmlns:dc="http://purl.org/dc/'
                        'elements/1.1/" xmlns:dcterms="http://purl.org/dc/'
                        'terms/" xmlns:xsi="http://www.w3.org/2001/'
                        'XMLSchema-instance">'
                        '<dc:title>%s</dc:title>'
                        '<dc:creator>%s</dc:creator>'
                        '<cp:lastModifiedBy>%s</cp:lastModifiedBy>'
                        '<dcterms:created xsi:type="dcterms:W3CDTF">%s'
                        '</dcterms:created></cp:coreProperties>'
                        % (_xml_escape(title),
                           _xml_escape(AUTHOR_INFO["name"]),
                           _xml_escape(AUTHOR_INFO["name"]), now))
            zf.writestr("docProps/app.xml",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<Properties xmlns="http://schemas.openxmlformats.org'
                        '/officeDocument/2006/extended-properties">'
                        '<Application>%s</Application></Properties>'
                        % _xml_escape(APP_NAME))
            zf.writestr("xl/workbook.xml",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<workbook xmlns="http://schemas.openxmlformats.org/'
                        'spreadsheetml/2006/main" xmlns:r="http://schemas.'
                        'openxmlformats.org/officeDocument/2006/'
                        'relationships"><sheets>%s</sheets></workbook>'
                        % workbook_sheets)
            zf.writestr("xl/_rels/workbook.xml.rels",
                        '<?xml version="1.0" encoding="UTF-8" '
                        'standalone="yes"?>\n'
                        '<Relationships xmlns="http://schemas.openxmlformats.'
                        'org/package/2006/relationships">%s</Relationships>'
                        % rels)
            for i, sheet in enumerate(self.sheets, 1):
                sheet = dict(sheet)
                if (i - 1) in drawing_rids:
                    sheet["drawing_rid"] = drawing_rids[i - 1]
                zf.writestr("xl/worksheets/sheet%d.xml" % i,
                            self._sheet_xml(sheet))
                if (i - 1) in sheet_rels:
                    zf.writestr("xl/worksheets/_rels/sheet%d.xml.rels" % i,
                                sheet_rels[i - 1])
            for part_name, part_xml in chart_parts:
                zf.writestr(part_name, part_xml)
            zf.writestr("xl/styles.xml", self._styles_xml())
        return str(path)

# ============================================================================
# Vina executable discovery and verification
# ============================================================================

class VinaInfo(object):
    def __init__(self, path, version_str, version_tuple, note=""):
        self.path = str(path)
        self.version_str = version_str
        self.version_tuple = version_tuple   # e.g. (1, 2, 5) or None
        self.note = note

    @property
    def supports_batch(self):
        # --batch / --dir / --scoring / weights arrived in 1.2.0
        return self.version_tuple is None or self.version_tuple >= (1, 2, 0)

    @property
    def supports_autobox(self):
        # --autobox (score-only: box computed around each ligand) arrived
        # in the forlilab fork v1.2.3 (Nov 2021); v1.2.0-1.2.2 and 1.1.x
        # reject it with "unrecognised option". An unparseable version
        # (None) is NOT assumed to have it: --score_only works without
        # any box on every Vina, so omitting the flag is always safe.
        return self.version_tuple is not None and \
            self.version_tuple >= (1, 2, 3)

    def label(self):
        v = self.version_str if self.version_str else "unknown version"
        return "%s  (%s)" % (v, self.path)


class GpuInfo(object):
    """A verified AutoDock-GPU executable and its supported flags."""

    def __init__(self, path, version_str, flags, note=""):
        self.path = str(path)
        self.version_str = version_str
        self.flags = set(flags)          # set of "--flag" strings
        self.note = note

    def has(self, flag):
        return flag in self.flags

    @property
    def supports_batch(self):
        return self.has("--filelist")

    def label(self):
        v = self.version_str if self.version_str else "unknown version"
        return "AutoDock-GPU %s  (%s)" % (v, self.path)


def run_probe(exe_path, args, timeout=20):
    """Run a probe command; return (returncode, combined output).

    stdin is closed so that a mistakenly probed interactive program
    (any script that starts a wizard) exits immediately on EOF instead
    of blocking the detection forever. The path is resolved to its
    ABSOLUTE form first: str(Path('./x')) strips the './' and
    subprocess would then search PATH instead of the current folder,
    wrongly rejecting a working relative executable.
    """
    try:
        exe = str(Path(exe_path).resolve())
        proc = subprocess.run(
            [exe] + list(args),
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=timeout)
        out = proc.stdout.decode("utf-8", "replace")
        return proc.returncode, out
    except Exception as exc:      # not executable, missing, blocked, ...
        return 127, "%s: %s" % (type(exc).__name__, exc)


def run_version_probe(exe_path, timeout=20):
    """Run `<vina> --version` and return (returncode, combined output)."""
    return run_probe(exe_path, ["--version"], timeout=timeout)


def parse_vina_version(output):
    """Extract the version tuple from `AutoDock Vina 1.2.5` style output."""
    match = re.search(r"vina\s*v?(\d+)\.(\d+)(?:\.(\d+))?", output,
                      re.IGNORECASE)
    if not match:
        return None, ""
    nums = [int(match.group(i)) for i in (1, 2)]
    if match.group(3):
        nums.append(int(match.group(3)))
    version_str = ".".join(str(x) for x in nums)
    return tuple(nums), version_str


def verify_vina(path):
    """
    Verify that *path* really is an AutoDock Vina executable.
    Returns VinaInfo or None.
    """
    # resolve() also fixes relative paths (./vina, vina in the current
    # folder): VinaInfo.path is then absolute and every later
    # subprocess call works no matter the CWD
    path = Path(path).resolve()
    if not path.exists():
        return None
    if path.is_dir():
        return None
    rc, out = run_version_probe(path)
    if rc != 0:
        return None
    if "vina" not in out.lower():
        return None
    version_tuple, version_str = parse_vina_version(out)
    note = ""
    if version_tuple is None:
        note = "version could not be parsed; assuming Vina 1.2.x options"
    return VinaInfo(path, version_str or "unknown", version_tuple, note)


def common_vina_locations():
    """Platform-specific folders where Vina binaries are often placed."""
    candidates = []
    home = Path.home()
    if os.name == "nt":
        roots = [home / "Downloads", home / "Desktop", home / "Documents",
                  home / "bin"]
        for env in ("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if base:
                roots.append(Path(base))
                roots.append(Path(base) / "Programs")
    elif sys.platform == "darwin":
        roots = [Path("/usr/local/bin"), Path("/opt/homebrew/bin"),
                 Path("/opt/local/bin"), home / "bin", home / "Downloads",
                 Path("/Applications")]
    else:
        roots = [Path("/usr/local/bin"), Path("/usr/bin"), Path("/opt/vina"),
                 home / "bin", home / "Downloads"]
    for root in roots:
        try:
            if not root.is_dir():
                continue
            for entry in root.iterdir():
                name = entry.name.lower()
                if name.startswith("vina") and "vinagre" not in name:
                    candidates.append(entry)
                elif entry.is_dir() and name.startswith(("autodock",
                                                         "vina")):
                    try:
                        for sub in entry.iterdir():
                            if sub.name.lower().startswith("vina"):
                                candidates.append(sub)
                    except OSError:
                        pass
        except OSError:
            continue
    # The folder containing this script (vina next to the manager)
    try:
        here = Path(__file__).resolve().parent
        for entry in here.iterdir():
            if entry.name.lower().startswith("vina") and \
                    "vinagre" not in entry.name.lower():
                candidates.append(entry)
    except OSError:
        pass
    return candidates


def path_scan_candidates():
    """Scan every PATH directory for files named vina* (deduplicated)."""
    found = []
    seen = set()
    for dir_name in os.environ.get("PATH", "").split(os.pathsep):
        if not dir_name.strip():
            continue
        try:
            for entry in Path(dir_name).iterdir():
                low = entry.name.lower()
                if low.startswith("vina") and "vinagre" not in low:
                    key = str(entry).lower()
                    if key not in seen:
                        seen.add(key)
                        found.append(entry)
        except OSError:
            continue
    return found


def detect_vina_candidates(config):
    """
    Return a list of verified (path, VinaInfo) candidates, best first.
    Order: env var, saved config, plain `vina` on PATH, PATH scan,
    common locations.
    """
    raw_candidates = []
    env_exe = os.environ.get("VINA_EXE", "").strip().strip('"')
    if env_exe:
        raw_candidates.append(Path(env_exe))
    if config.get("vina_path"):
        raw_candidates.append(Path(config["vina_path"]))
    for name in ("vina", "vina.exe"):
        which = shutil.which(name)
        if which:
            raw_candidates.append(Path(which))
    raw_candidates.extend(path_scan_candidates())
    raw_candidates.extend(common_vina_locations())

    verified = []
    seen = set()
    for cand in raw_candidates:
        key = str(cand).lower()
        if key in seen:
            continue
        seen.add(key)
        info = verify_vina(cand)
        if info is not None:
            verified.append((info.path, info))
    return verified


# ============================================================================
# External helper tools (optional): Open Babel and Meeko
# ============================================================================

def find_tool(names):
    for name in names:
        path = shutil.which(name)
        if path:
            return path
    return None


def detect_tools(config):
    """
    Detect every optional external helper used for input preparation.

    Keys returned:
      obabel       - Open Babel (format conversion, receptor prep)
      meeko        - Meeko ligand preparation (mk_prepare_ligand)
      meeko_receptor - Meeko receptor preparation (mk_prepare_receptor)
      mgltools    - MGLTools / AutoDockTools scripts (prepare_receptor4.py)
      autogrid     - AutoGrid map engine (needed by AutoDock-GPU)
    """
    tools = {
        "obabel": find_tool(["obabel", "obabel.exe"]),
        "meeko": find_tool(["mk_prepare_ligand", "mk_prepare_ligand.py"]),
        "meeko_receptor": find_tool(["mk_prepare_receptor",
                                      "mk_prepare_receptor.py"]),
        "mgltools": find_tool(["prepare_receptor4.py", "prepare_receptor4"]),
        "autogrid": find_tool(list(AUTOGRID_EXE_NAMES[0])),
    }
    overrides = {
        "obabel": "obabel_path", "meeko": "meeko_path",
        "meeko_receptor": "meeko_receptor_path",
        "mgltools": "mgltools_path", "autogrid": "autogrid_path",
    }
    for key, cfg_key in overrides.items():
        stored = config.get(cfg_key)
        if stored and Path(stored).exists():
            tools[key] = stored
    for key, env in (("autogrid", "AUTOGRID_EXE"),):
        env_exe = os.environ.get(env, "").strip().strip('"')
        if env_exe and Path(env_exe).exists():
            tools[key] = env_exe
    return tools


CONVERTIBLE_EXTS = {
    ".sdf": "sdf", ".sd": "sdf", ".mol2": "mol2", ".mol": "mol",
    ".pdb": "pdb", ".smi": "smi", ".smiles": "smi", ".can": "smi",
}


def conversion_tool_for(ext, tools):
    """Return the tool name that can convert *ext* to PDBQT, or None."""
    kind = CONVERTIBLE_EXTS.get(ext)
    if kind is None:
        return None
    if kind in ("sdf", "sd") and ext in (".sdf", ".sd"):
        if tools.get("meeko"):
            return "meeko"
        if tools.get("obabel"):
            return "obabel"
        return None
    if tools.get("obabel"):
        return "obabel"
    return None


# ============================================================================
# Persistent configuration
# ============================================================================

def config_path():
    if os.environ.get("ADT_CONFIG"):
        return Path(os.environ["ADT_CONFIG"])
    if os.environ.get("AVM_CONFIG"):     # legacy override, still honored
        return Path(os.environ["AVM_CONFIG"])
    return Path.home() / CONFIG_FILENAME


def legacy_config_paths():
    """Older configuration files that are migrated automatically."""
    paths = []
    for name in LEGACY_CONFIG_FILENAMES:
        if os.environ.get("AVM_CONFIG") and \
                name == LEGACY_CONFIG_FILENAMES[-1]:
            paths.append(Path(os.environ["AVM_CONFIG"]))
        else:
            paths.append(Path.home() / name)
    return paths


def load_config():
    path = config_path()
    if not path.exists():
        # transparently migrate old ADT Manager / AutoDock Vina Manager
        # configs (newest legacy name first)
        for old in legacy_config_paths():
            if str(old) == str(path):
                continue
            try:
                if not old.exists():
                    continue
                with open(str(old), "r", encoding="utf-8") as fh:
                    data = json.load(fh)
                if isinstance(data, dict):
                    info("Migrating previous settings from %s" % old.name)
                    # persist the migrated settings under the new name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    with open(str(path), "w", encoding="utf-8") as fh:
                        json.dump(data, fh, indent=2, ensure_ascii=False)
                    return data
            except Exception:
                pass
        return {}
    try:
        with open(str(path), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        return data if isinstance(data, dict) else {}
    except Exception:
        warn("Could not read the configuration file: %s" % path)
        return {}


def save_config(config):
    path = config_path()
    # atomic write (tmp + replace): a crash or disk-full mid-write can
    # never leave a truncated config behind
    tmp = path.with_name(path.name + ".tmp")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(str(tmp), "w", encoding="utf-8") as fh:
            json.dump(config, fh, indent=2, ensure_ascii=False)
        os.replace(str(tmp), str(path))
        return True
    except Exception as exc:
        warn("Could not save the configuration file (%s): %s" % (path, exc))
        return False


def merge_settings(base, overrides):
    """
    Merge a partial settings dict on top of a complete one.

    Values whose type does not match the default (a hand-edited or
    poisoned config file) are dropped with a warning instead of
    crashing the run later from deep inside the pipeline.
    """
    merged = dict(base)
    for key, value in overrides.items():
        if key not in DEFAULT_SETTINGS:
            continue
        default = DEFAULT_SETTINGS[key]
        if isinstance(default, dict):
            if isinstance(value, dict):
                merged[key] = dict(base.get(key, default))
                merged[key].update(value)
            else:
                warn("Ignoring the saved setting %r: expected an object, "
                     "got %s." % (key, type(value).__name__))
            continue
        if default is None:
            # the only None default is hit_cutoff: None or a number
            if value is None or (isinstance(value, (int, float)) and
                                 not isinstance(value, bool)):
                merged[key] = value
            else:
                warn("Ignoring the saved setting %r: expected a number "
                     "or null." % key)
        elif isinstance(default, bool) or isinstance(value, bool):
            if isinstance(default, bool) and isinstance(value, bool):
                merged[key] = value
            else:
                warn("Ignoring the saved setting %r: expected %s, got %s."
                     % (key, type(default).__name__,
                        type(value).__name__))
        elif isinstance(value, type(default)) or value is None:
            merged[key] = value
        else:
            warn("Ignoring the saved setting %r: expected %s, got %s."
                 % (key, type(default).__name__, type(value).__name__))
    return merged


def settings_from_config(config):
    last = config.get("last_settings")
    if not isinstance(last, dict):
        if last is not None:
            warn("Ignoring the saved settings: expected an object, got %s."
                 % type(last).__name__)
        last = {}
    return merge_settings(DEFAULT_SETTINGS, last)


def persist_last_settings(config, settings):
    storable = merge_settings(DEFAULT_SETTINGS, settings)
    config["last_settings"] = storable
    save_config(config)


# ============================================================================
# AutoDock-GPU executable discovery and verification
# ============================================================================

def verify_gpu(path):
    """
    Verify that *path* is an AutoDock-GPU binary.

    AutoDock-GPU prints its usage (including --ffile / --lfile) when invoked
    without arguments, so we use that as the capability probe.
    Returns GpuInfo or None.
    """
    # resolve(): absolute path (see verify_vina), never a bare name
    path = Path(path).resolve()
    try:
        if not path.is_file():
            return None
    except OSError:
        return None
    low = path.name.lower()
    if not low.startswith("autodock_"):
        return None
    if low.endswith(".py") or "manager" in low:
        return None        # never run scripts/managers as engines
    rc, out = run_probe(path, [])
    if "ffile" not in out.lower() and "lfile" not in out.lower():
        return None
    flags = set()
    for match in re.finditer(r"--[a-z_][a-z0-9_]*", out):
        flags.add(match.group(0))
    version_str = ""
    vmatch = re.search(r"[Vv]ersion[:\s=]*\s*v?(\d+(?:\.\d+)+)", out)
    if vmatch:
        version_str = vmatch.group(1)
    return GpuInfo(path, version_str, flags)


def common_gpu_locations():
    """Platform-specific folders where AutoDock-GPU binaries often live."""
    candidates = []
    home = Path.home()
    if os.name == "nt":
        roots = [home / "Downloads", home / "Desktop", home / "Documents",
                 home / "bin", home / "AutoDock-GPU"]
        for env in ("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if base:
                roots.append(Path(base))
                roots.append(Path(base) / "AutoDock-GPU")
    elif sys.platform == "darwin":
        roots = [Path("/usr/local/bin"), Path("/opt/homebrew/bin"),
                 Path("/opt/local/bin"), home / "bin", home / "Downloads",
                 home / "AutoDock-GPU", Path("/Applications")]
    else:
        roots = [Path("/usr/local/bin"), Path("/usr/bin"),
                 Path("/opt/autodock-gpu"), home / "bin", home / "Downloads",
                 home / "AutoDock-GPU", home / "autodock-gpu"]
    for root in roots:
        try:
            if not root.is_dir():
                continue
            for entry in root.iterdir():
                low = entry.name.lower()
                if low.startswith("autodock_"):
                    if entry.is_file():
                        candidates.append(entry)
                    elif entry.is_dir() and low.endswith(("bin", "gpu")):
                        for sub in entry.iterdir():
                            if sub.name.lower().startswith("autodock_"):
                                candidates.append(sub)
        except OSError:
            continue
    # The repo-style bin/ folder next to this script (never .py files or
    # other managers: a file like autodock_vina_manager.py is NOT an engine)
    try:
        here = Path(__file__).resolve().parent
        for sub in (here, here / "bin"):
            try:
                for entry in sub.iterdir():
                    low = entry.name.lower()
                    if low.startswith("autodock_") and \
                            not low.endswith(".py") and \
                            "manager" not in low:
                        candidates.append(entry)
            except OSError:
                pass
    except OSError:
        pass
    return candidates


def detect_gpu_candidates(config):
    """
    Verified (path, GpuInfo) candidates, best first:
    env var, saved config, PATH executables, PATH scan, common locations.
    """
    raw_candidates = []
    env_exe = os.environ.get("AUTODOCK_GPU_EXE", "").strip().strip('"')
    if env_exe:
        raw_candidates.append(Path(env_exe))
    if config.get("gpu_path") and Path(config["gpu_path"]).exists():
        raw_candidates.append(Path(config["gpu_path"]))
    for name in ENGINE_EXE_NAMES["gpu"][0]:
        which = shutil.which(name)
        if which:
            raw_candidates.append(Path(which))
    for dir_name in os.environ.get("PATH", "").split(os.pathsep):
        if not dir_name.strip():
            continue
        try:
            for entry in Path(dir_name).iterdir():
                low = entry.name.lower()
                if low.startswith("autodock_") and \
                        not low.endswith(".py") and "manager" not in low:
                    raw_candidates.append(entry)
        except OSError:
            continue
    raw_candidates.extend(common_gpu_locations())

    verified = []
    seen = set()
    for cand in raw_candidates:
        key = str(cand).lower()
        if key in seen:
            continue
        seen.add(key)
        info = verify_gpu(cand)
        if info is not None:
            verified.append((info.path, info))
    return verified


# ============================================================================
# Settings validation
# ============================================================================

def validate_settings(s, mode):
    """Return a list of human-readable problems (empty list = OK)."""
    problems = []
    engine = s.get("engine_sel", "vina")

    if engine not in ("vina", "gpu"):
        problems.append("Unknown engine: %s (use vina or gpu)." % engine)

    # --- scoring function (Vina only) ---------------------------------------
    if engine == "vina":
        if s["scoring"] not in ("vina", "vinardo", "ad4"):
            problems.append("Unknown scoring function: %s "
                            "(use vina, vinardo or ad4)." % s["scoring"])

    # --- receptor / maps ----------------------------------------------------
    has_receptor = bool(s["receptor"])
    has_maps = bool(s["maps"])
    if not has_receptor and not has_maps:
        problems.append("A receptor PDBQT (or affinity maps) is required.")
    # Vina rejects both at once; for AutoDock-GPU the maps are derived
    # from the receptor, so declaring both (maps win) is fine.
    if engine == "vina" and has_receptor and has_maps:
        problems.append("Use either --receptor or --maps, not both.")
    if engine == "vina" and s["scoring"] == "ad4":
        if has_receptor:
            problems.append("The ad4 scoring function requires affinity "
                            "maps (--maps) instead of a receptor PDBQT.")
        if not has_maps:
            problems.append("The ad4 scoring function requires affinity "
                            "maps (--maps).")
    if engine == "gpu":
        # AutoDock-GPU always runs on precomputed affinity maps: either the
        # user provides a .maps.fld or autogrid must be available to build
        # them from the receptor PDBQT.
        if has_receptor and Path(s["receptor"]).suffix.lower() != ".pdbqt":
            problems.append("The GPU engine needs a receptor PDBQT "
                            "(prepare it first, or pass a .maps.fld).")
        if not has_maps and has_receptor and not s.get("_autogrid_ok"):
            problems.append(
                "AutoDock-GPU needs affinity maps: pass a .maps.fld with "
                "--maps, or install autogrid so adtX-Manager can compute "
                "them from your receptor (see the user guide).")
    for label, key in (("Receptor", "receptor"), ("Flexible residues", "flex"),
                       ("Affinity maps", "maps")):
        if s[key] and not Path(s[key]).is_file():
            problems.append("%s file not found: %s" % (label, s[key]))

    # --- ligands ------------------------------------------------------------
    if mode == "single" and not s["ligand"]:
        problems.append("A ligand PDBQT is required (--ligand).")
    if mode == "vs" and not s["ligands_dir"]:
        problems.append("A ligands directory is required (--ligands-dir).")
    if mode == "score" and not s["ligand"] and not s["ligands_dir"]:
        problems.append("A pose file (or folder of poses) is required to "
                        "rescore.")
    if s["ligand"] and not Path(s["ligand"]).is_file():
        problems.append("Ligand file not found: %s" % s["ligand"])
    if s["ligands_dir"] and not Path(s["ligands_dir"]).is_dir():
        problems.append("Ligands folder not found: %s" % s["ligands_dir"])

    # --- grid ---------------------------------------------------------------
    needs_grid = (mode != "score") or not s["autobox"]
    if needs_grid and not has_maps:
        # a center of (0, 0, 0) is perfectly valid, so only the box
        # dimensions are checked here
        bad_sizes = [k for k in ("size_x", "size_y", "size_z")
                     if s[k] <= 0]
        if bad_sizes:
            problems.append(
                "Grid size is required (Angstrom), e.g. --size-x 24 "
                "--size-y 24 --size-z 24; got %s."
                % ", ".join("%s=%g" % (k, s[k]) for k in bad_sizes))

    # --- numeric ranges ------------------------------------------------------
    if engine == "vina":
        if s["exhaustiveness"] < 1:
            problems.append("Exhaustiveness must be >= 1.")
        if s["num_modes"] < 1:
            problems.append("Number of poses (num_modes) must be >= 1.")
        if s["min_rmsd"] <= 0:
            problems.append("min_rmsd must be positive.")
        if s["energy_range"] <= 0:
            problems.append("energy_range must be positive.")
    if engine == "gpu":
        if s["gpu_nrun"] < 1:
            problems.append("GPU: --nrun (LGA runs) must be >= 1.")
        if s["gpu_psize"] < 2:
            problems.append("GPU: population size must be >= 2.")
        if s["gpu_lsit"] < 0:
            problems.append("GPU: local-search iterations must be >= 0.")
        if s["gpu_nev"] < 0 or s["gpu_ngen"] < 0:
            problems.append("GPU: --nev/--ngen must be >= 0 (0 = default).")
        if s["gpu_lsmet"] not in ("ad", "sw"):
            problems.append("GPU: local-search method must be ad or sw.")
        if s["gpu_devnum"] < 1:
            problems.append("GPU: device number must be >= 1.")
        # autogrid cannot write maps with more than 256 points per axis
        if not has_maps and mode != "score":
            spacing = s["spacing"] if s["spacing"] > 0 else 0.375
            for axis in ("size_x", "size_y", "size_z"):
                npts = int(round(s[axis] / spacing)) + 1
                if npts > 256:
                    problems.append(
                        "GPU: %s = %g A needs %d grid points, but autogrid "
                        "supports at most 256 per axis (max %.0f A at this "
                        "spacing). Use a smaller box or precomputed maps."
                        % (axis, s[axis], npts, 255 * spacing))
    if s["replicates"] < 1:
        problems.append("Number of replicates must be >= 1.")
    if s["temperature"] <= 0:
        problems.append("Temperature must be positive (Kelvin).")
    if s["hit_cutoff"] is not None and s["hit_cutoff"] > 0:
        warn("Hit cutoff is normally negative (e.g. -7.0 kcal/mol); "
             "got %g." % s["hit_cutoff"])
    if max(s["size_x"], s["size_y"], s["size_z"]) > 80 and \
            mode != "score" and not has_maps:
        warn("Very large grid box (> 80 A). Docking time grows with box "
             "volume; consider a box centered on the binding site "
             "(e.g. 20-30 A per side).")
    return problems

# ============================================================================
# Ligand collection and (optional) conversion to PDBQT
# ============================================================================

def collect_ligand_files(s):
    """
    Return the list of input ligand files (single file or directory).
    Raises ValueError with a clear message when nothing usable is found.
    """
    if s["ligand"]:
        return [Path(s["ligand"])]
    folder = Path(s["ligands_dir"])
    files = sorted(p for p in folder.iterdir() if p.is_file())
    usable = [p for p in files if p.suffix.lower() == ".pdbqt" or
             p.suffix.lower() in CONVERTIBLE_EXTS]
    if not usable:
        raise ValueError(
            "No ligands found in %s.\n"
            "  Accepted inputs: .pdbqt (docked directly) or %s "
            "(converted when Open Babel / Meeko is available)."
            % (folder, ", ".join(sorted(CONVERTIBLE_EXTS))))
    skipped_ext = sorted({p.suffix.lower() for p in files
                          if p not in usable})
    if skipped_ext:
        warn("Ignoring unsupported file types in the ligands folder: %s"
             % ", ".join(skipped_ext))
    return usable


def convert_one_ligand(src, dst, tools, log_lines):
    """Convert src (non-PDBQT) to dst (.pdbqt). Returns True on success."""
    tool = conversion_tool_for(src.suffix.lower(), tools)
    if tool is None:
        log_lines.append("no converter available for %s "
                         "(install Open Babel or Meeko)" % src.name)
        return False
    try:
        if tool == "meeko":
            cmd = [tools["meeko"], "-i", str(src), "-o", str(dst)]
        else:
            kind = CONVERTIBLE_EXTS[src.suffix.lower()]
            obabel_fmt = {"sdf": "sdf", "mol2": "mol2", "mol": "mol",
                          "pdb": "pdb", "smi": "smi"}[kind]
            cmd = [tools["obabel"], "-i" + obabel_fmt, str(src),
                   "-opdbqt", "-O", str(dst)]
            if kind == "smi":
                cmd.append("--gen3d")      # SMILES carry no 3D coordinates
        proc = subprocess.run(cmd, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, timeout=600)
        out = proc.stdout.decode("utf-8", "replace")
        if proc.returncode != 0 or not dst.exists():
            log_lines.append("conversion failed for %s:\n    %s"
                             % (src.name, out.strip()[:400]))
            return False
        log_lines.append("converted %s -> %s (via %s)"
                         % (src.name, dst.name, tool))
        return True
    except Exception as exc:
        log_lines.append("conversion error for %s: %s" % (src.name, exc))
        return False


def stage_ligands(files, stage_dir, tools):
    """
    Copy/convert every input ligand into stage_dir as <stem>.pdbqt.
    Returns (staged list of {stem, path}, skipped list of (name, reason)).
    """
    stage_dir.mkdir(parents=True, exist_ok=True)
    staged, skipped, log_lines = [], [], []
    used_stems = {}
    for src in files:
        stem = src.stem
        if stem in used_stems:
            used_stems[stem] += 1
            stem = "%s_%d" % (stem, used_stems[stem])
        else:
            used_stems[stem] = 1
        dst = stage_dir / ("%s.pdbqt" % stem)
        if src.suffix.lower() == ".pdbqt":
            try:
                shutil.copy2(str(src), str(dst))
                staged.append({"stem": stem, "path": str(dst)})
            except OSError as exc:
                skipped.append((src.name, "could not copy the file (%s)"
                                % exc))
        else:
            if convert_one_ligand(src, dst, tools, log_lines):
                staged.append({"stem": stem, "path": str(dst)})
            else:
                skipped.append((src.name, "conversion failed or "
                                "no converter available"))
    return staged, skipped, log_lines


# ============================================================================
# Vina command construction
# ============================================================================

def seed_for_replicate(base_seed, rep_index):
    """
    Seed for replicate *rep_index* (1-based).

    With base_seed = 0 (the default) no explicit seed is passed, so every
    run is a truly independent random replicate. With an explicit seed,
    replicate i uses seed + (i - 1): fully reproducible and still independent
    across replicates (recommended for publication-grade statistics).
    """
    if base_seed == 0:
        return None
    return base_seed + (rep_index - 1)


# ============================================================================
# Ligand molecular weight from PDBQT atom types (no dependencies)
# ============================================================================

# Atomic weights (g/mol) for the AutoDock4 atom types commonly found in
# ligand PDBQT files (as written by Meeko / Open Babel).
_AD4_TYPE_MASS = {
    "C": 12.011, "A": 12.011,
    "N": 14.007, "NA": 14.007, "NS": 14.007,
    "O": 15.999, "OA": 15.999, "OS": 15.999,
    "S": 32.06, "SA": 32.06,
    "H": 1.008, "HD": 1.008, "HS": 1.008,
    "F": 18.998, "CL": 35.45, "CL2": 35.45,
    "BR": 79.904, "BR2": 79.904, "I": 126.904,
    "P": 30.974, "SE": 78.971,
    "SI": 28.085,
    "MG": 24.305, "MN": 54.938, "ZN": 65.38, "CA": 40.078,
    "FE": 55.845, "CU": 63.546, "NI": 58.693, "CD": 112.41,
    "E": 0.0,     # dummy electron type used by Meeko for extra points
    "D": 2.014,   # deuterium
}


def _pdbqt_line_type(line):
    """
    AutoDock atom type of one ATOM/HETATM line (blank-tail safe).

    Standard layout: type from column 78 on; short (non-standard)
    lines fall back to the last whitespace token. A long line whose
    tail is blank has NO type: returning "" instead of an IndexError
    (some tools right-pad records with spaces; the last token would be
    the partial charge, not a type).
    """
    if len(line) > 77:
        tail = line[77:].strip()
        return tail.split()[0] if tail else ""
    tokens = line.split()
    return tokens[-1] if tokens else ""


def pdbqt_molecular_weight(path):
    """
    Estimate the molecular weight of a PDBQT ligand from its AutoDock
    atom types. Returns None when no atoms could be parsed.

    Multi-model files (docked poses) are measured on the FIRST model
    only: the other models are the same molecule in other conformations
    and would inflate the mass.
    """
    total = 0.0
    atoms = 0
    seen_model = False
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("MODEL"):
                    if seen_model:
                        break            # second model: stop here
                    seen_model = True
                    continue
                if line.startswith("ENDMDL") and seen_model:
                    break
                if not (line.startswith(("ATOM", "HETATM"))):
                    continue
                atype = _pdbqt_line_type(line)
                atype = atype.upper()
                mass = _AD4_TYPE_MASS.get(atype)
                if mass is None:
                    # fallback: bare element symbol (first one/two chars)
                    mass = _AD4_TYPE_MASS.get(atype[:1], 0.0)
                total += mass or 0.0
                atoms += 1
    except OSError:
        return None
    if atoms == 0:
        return None
    return round(total, 3)


def pdbqt_atom_types(path):
    """Set of AutoDock atom types used by a PDBQT file (ligand or receptor)."""
    types = set()
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                atype = _pdbqt_line_type(line)
                if atype:
                    types.add(atype.upper())
    except OSError:
        pass
    return types


def pdbqt_heavy_atom_count(path):
    """
    Number of heavy (non-hydrogen) atoms in a PDBQT file.

    Hydrogens (H/HD/HS), deuterium and dummy extra points (as written by
    Meeko for the Gasteiger models) are excluded, so the count matches
    the N used by the ligand-efficiency literature (LE = -dG / N_heavy).
    Multi-model files (docked poses) are measured on the FIRST model
    only (same molecule, other conformations). Returns None when no
    heavy atom could be parsed.
    """
    heavy = 0
    seen_model = False
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("MODEL"):
                    if seen_model:
                        break            # second model: stop here
                    seen_model = True
                    continue
                if line.startswith("ENDMDL") and seen_model:
                    break
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                atype = _pdbqt_line_type(line)
                if atype.upper() in _PDBQT_SKIP_TYPES:
                    continue
                heavy += 1
    except OSError:
        return None
    return heavy or None


def ligand_efficiency(affinity_kcal, heavy_atoms):
    """
    Ligand efficiency LE = -dG / N_heavy (kcal/mol per heavy atom).

    A size-independent read of the docking score: Hopkins et al. ("Ligand
    efficiency: a useful metric for lead selection", Drug Discov. Today 9
    (2004) 430-431). As a rough guide for drug-like molecules:
      LE >= 0.45  excellent per-atom binding
      0.30-0.45   good
      0.20-0.30   moderate
      < 0.20      the size is not paying for itself
    Returns None when the heavy-atom count is unknown or zero.
    """
    if heavy_atoms is None or not heavy_atoms or affinity_kcal is None:
        return None
    return -affinity_kcal / float(heavy_atoms)


# ============================================================================
# Pose RMSD (computed by the manager, no dependencies)
# ============================================================================
# Vina reports, per output mode, the RMSD to the best mode - which is by
# definition 0.0/0.0 for the best mode itself, so it says nothing about the
# position of the best pose. AutoDock-GPU writes an RMSD table (cluster RMSD
# and reference RMSD per run) that is worth surfacing. To give both engines a
# comparable metric, the manager computes its own in-place heavy-atom RMSD
# between each docked pose and the INPUT ligand conformation (the classic
# "how far did the docking move the ligand?" / re-docking accuracy measure),
# plus the spread of the best poses across replicates.

_PDBQT_SKIP_TYPES = {"H", "HD", "HS", "D", "E"}   # H, isotopes, dummies


def pdbqt_models_coords(path):
    """
    Parse a (possibly multi-model) PDBQT into per-model coordinate lists.

    Returns a list of models; each model is a list of (x, y, z) tuples for
    the heavy atoms (hydrogens and extra points are skipped). Files without
    MODEL records yield a single model.

    Flexible-residue side chains (the BEGIN_RES ... END_RES blocks that
    Vina and AutoDock-GPU append to the docked ligand inside each MODEL
    when --flex / --flexres was used) are receptor atoms, NOT ligand
    atoms: they are skipped so that the atom list stays comparable with
    the input ligand file (otherwise every flex run would report a fake
    atom-count mismatch and a blank RMSD).
    """
    models = []
    current = None
    in_flex = False
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("MODEL"):
                    current = []
                    in_flex = False
                    models.append(current)
                    continue
                if line.startswith("ENDMDL"):
                    current = None
                    in_flex = False
                    continue
                if line.startswith("BEGIN_RES"):
                    in_flex = True
                    continue
                if line.startswith("END_RES"):
                    in_flex = False
                    continue
                if in_flex:
                    continue
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                atype = _pdbqt_line_type(line)
                if atype.upper() in _PDBQT_SKIP_TYPES:
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                if current is None:
                    current = []
                    models.append(current)
                current.append((x, y, z))
    except OSError:
        return []
    return [m for m in models if m]


def rmsd_inplace(ref_coords, pose_coords):
    """
    In-place RMSD (Angstrom) between two poses of the SAME ligand.

    No alignment is performed (the receptor frame is fixed during docking,
    so this is the docking convention). Atoms are paired 1-to-1 in file
    order; None is returned when the atom counts differ.

    No symmetry correction is applied (a symmetric ligand docked in an
    equivalent but flipped orientation reports a large value); use the
    AutoDock-GPU engine-reported RMSD (symmetry-aware via --hsym) when
    that matters.
    """
    if not ref_coords or not pose_coords or \
            len(ref_coords) != len(pose_coords):
        return None
    total = 0.0
    for (ax, ay, az), (bx, by, bz) in zip(ref_coords, pose_coords):
        total += (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
    return (total / len(ref_coords)) ** 0.5


def gpu_run_rmsd(ranking, run):
    """(cluster_rmsd, ref_rmsd) reported by AutoDock-GPU for one LGA run."""
    for row in ranking or []:
        if row.get("run") == run:
            return row.get("cluster_rmsd"), row.get("ref_rmsd")
    return None, None


def annotate_jobs_rmsd(jobs):
    """
    Attach pose-RMSD metrics to each job in place. Call once, after the
    jobs finished (or were re-parsed) and before aggregate_results().

    Per job:
      job["pose_rmsd_input"] - list (one value per pose): RMSD between the
          pose and the input ligand conformation. AutoDock-GPU: the
          engine-reported reference RMSD when the DLG table has it, else
          the manager-computed value.
      job["rmsd_input"]      - the same value for the best pose.
      job["best_coords"]    - heavy-atom coords of the best pose (used for
          cross-replicate RMSD).
    Returns (jobs_with_rmsd, jobs_with_poses) for reporting.
    """
    n_with = 0
    n_poses = 0
    for job in jobs:
        poses = job.get("poses") or []
        job.setdefault("pose_rmsd_input", None)
        job.setdefault("rmsd_input", None)
        job.setdefault("best_coords", None)
        if not poses:
            continue
        n_poses += 1
        best_idx = min(range(len(poses)), key=lambda i: poses[i][0])
        # input ligand coordinates (first model). ligand_in=None means
        # "same as path"; an empty string means "no input available"
        # (e.g. --report-only on a folder without the staged ligands) -
        # the RMSD columns then stay blank instead of reporting a fake 0.0
        in_path = job.get("ligand_in")
        if in_path is None:
            in_path = job.get("path") or ""
        ref_models = pdbqt_models_coords(in_path) if in_path else []
        ref = ref_models[0] if ref_models else None
        # per-pose coordinates from the output file
        out_models = pdbqt_models_coords(job.get("out") or "") \
            if job.get("out") else []
        pose_runs = job.get("pose_runs") or []
        ranking = job.get("dlg_ranking") or []
        pose_rmsd = []
        for i in range(len(poses)):
            value = None
            computed = None
            if ref is not None and i < len(out_models):
                computed = rmsd_inplace(ref, out_models[i])
            if pose_runs:
                # AutoDock-GPU: prefer the engine-reported reference RMSD
                if i < len(pose_runs):
                    _clu, eng = gpu_run_rmsd(ranking, pose_runs[i])
                    value = eng if eng is not None else computed
            else:
                value = computed
            pose_rmsd.append(value)
        job["pose_rmsd_input"] = pose_rmsd
        job["rmsd_input"] = pose_rmsd[best_idx] \
            if best_idx < len(pose_rmsd) else None
        job["best_coords"] = out_models[best_idx] \
            if best_idx < len(out_models) else None
        if job["rmsd_input"] is not None:
            n_with += 1
    return n_with, n_poses


def build_vina_args(vina_path, s, ligand, out_path, seed, cpu, mode,
                    vina_info):
    """Build the full Vina command line for ONE docking/scoring job."""
    cmd = [str(vina_path)]
    modern = vina_info is None or vina_info.supports_batch

    # --- receptor / flex / maps ---------------------------------------------
    if s["maps"]:
        cmd += ["--maps", str(s["maps"])]
    else:
        cmd += ["--receptor", str(s["receptor"])]
    if s["flex"]:
        cmd += ["--flex", str(s["flex"])]

    # --- ligand ---------------------------------------------------------------
    cmd += ["--ligand", str(ligand)]
    if mode == "score":
        cmd += ["--score_only"]
    else:
        cmd += ["--out", str(out_path)]

    # --- search space ---------------------------------------------------------
    if mode == "score":
        if not s["autobox"]:
            cmd += ["--center_x", "%.4f" % s["center_x"],
                    "--center_y", "%.4f" % s["center_y"],
                    "--center_z", "%.4f" % s["center_z"],
                    "--size_x", "%.4f" % s["size_x"],
                    "--size_y", "%.4f" % s["size_y"],
                    "--size_z", "%.4f" % s["size_z"]]
        elif vina_info is not None and vina_info.supports_autobox:
            # --score_only accepts a box-less call on EVERY Vina version;
            # --autobox only exists since v1.2.3 (forlilab fork). Passing
            # it to an older binary aborts the whole rescoring run with
            # "unrecognised option", so the flag is gated on the probed
            # version and simply omitted otherwise.
            cmd += ["--autobox"]
    elif not s["maps"]:
        cmd += ["--center_x", "%.4f" % s["center_x"],
                "--center_y", "%.4f" % s["center_y"],
                "--center_z", "%.4f" % s["center_z"],
                "--size_x", "%.4f" % s["size_x"],
                "--size_y", "%.4f" % s["size_y"],
                "--size_z", "%.4f" % s["size_z"]]

    # --- search parameters ------------------------------------------------------
    cmd += ["--exhaustiveness", str(int(s["exhaustiveness"]))]
    cmd += ["--num_modes", str(int(s["num_modes"]))]
    cmd += ["--min_rmsd", "%g" % s["min_rmsd"]]
    cmd += ["--energy_range", "%g" % s["energy_range"]]
    if s["max_evals"] > 0:
        cmd += ["--max_evals", str(int(s["max_evals"]))]
    if seed is not None:
        cmd += ["--seed", str(int(seed))]
    if cpu:
        cmd += ["--cpu", str(int(cpu))]
    if modern:
        if s["scoring"] != "vina":
            cmd += ["--scoring", s["scoring"]]
        if abs(s["spacing"] - 0.375) > 1e-9:
            cmd += ["--spacing", "%g" % s["spacing"]]
        if s["force_even_voxels"]:
            cmd += ["--force_even_voxels"]
        # non-default scoring weights for the active scoring function
        weights = s["w_%s" % s["scoring"]]
        for name, value in sorted(weights.items()):
            if abs(value - DEFAULT_WEIGHTS[s["scoring"]][name]) > 1e-9:
                cmd += ["--weight_%s" % name, "%g" % value]
    if s["verbosity"] != 1:
        cmd += ["--verbosity", str(int(s["verbosity"]))]
    return cmd


# ============================================================================
# Job execution engines
# ============================================================================

# ============================================================================
# AutoDock-GPU backend: maps (GPF + autogrid), commands, DLG parsing
# ============================================================================

def build_gpf(s, ligand_types, out_path):
    """
    Write an AutoGrid .gpf for the user's grid box and atom types.

    AutoDock-GPU docks on precomputed affinity maps. The maps are produced
    by autogrid, which needs a grid parameter file like the one AutoDockTools
    writes - we generate it internally from the SAME grid questions asked
    for Vina (center + size), so both engines stay consistent.

    Returns the .maps.fld path that autogrid will produce.
    """
    spacing = s["spacing"] if s["spacing"] > 0 else 0.375
    npts = []
    for axis in ("size_x", "size_y", "size_z"):
        n = int(round(s[axis] / spacing)) + 1   # (npts-1)*spacing = edge
        if s.get("force_even_voxels"):
            # GPU voxel alignment: autogrid requires an EVEN number of
            # points per axis; round to the nearest even value (Vina's
            # --force_even_voxels does the same for its internal grid).
            n = int(round(n / 2.0)) * 2
        npts.append(max(2, n))

    receptor_types = sorted(pdbqt_atom_types(s["receptor"]))
    if not receptor_types:
        receptor_types = ["A", "C", "HD", "N", "NA", "OA", "SA"]
    lig_types = sorted(ligand_types)
    if not lig_types:
        lig_types = ["A", "C", "HD", "N", "NA", "OA", "SA"]

    out_path = Path(out_path)
    stem = out_path.name[:-4] if out_path.suffix == ".gpf" else out_path.name
    lines = [
        "npts %d %d %d" % tuple(npts),
        "gridfld %s.maps.fld" % stem,
        "spacing %.6f" % spacing,
        "receptor_types %s" % " ".join(receptor_types),
        "ligand_types %s" % " ".join(lig_types),
        "receptor %s" % Path(s["receptor"]).resolve(),
        "gridcenter %.4f %.4f %.4f" % (s["center_x"], s["center_y"],
                                       s["center_z"]),
        "smooth 0.5",
    ]
    for t in lig_types:
        lines.append("map %s.%s.map" % (stem, t))
    lines.append("dielectric -0.1465")

    with open(str(out_path), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return str(out_path.parent / ("%s.maps.fld" % stem))


def run_autogrid(autogrid_exe, gpf_path, timeout=900):
    """
    Run autogrid on a .gpf. Maps are written next to the .gpf.
    Returns (ok, log_text, fld_path).
    """
    gpf_path = Path(gpf_path).resolve()
    # resolve the executable BEFORE the subprocess changes its working
    # directory to the maps folder: a relative --autogrid path (or a
    # relative AUTOGRID_EXE) would be looked up in the wrong folder
    exe = str(Path(autogrid_exe).resolve())
    stem = gpf_path.name[:-4] if gpf_path.name.lower().endswith(".gpf") \
        else gpf_path.stem
    fld = gpf_path.parent / ("%s.maps.fld" % stem)
    try:
        proc = subprocess.run(
            [exe, "-p", str(gpf_path)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=timeout, cwd=str(gpf_path.parent))
        out = proc.stdout.decode("utf-8", "replace")
        ok = proc.returncode == 0 and fld.exists()
        return ok, out, str(fld)
    except Exception as exc:
        return False, "%s: %s" % (type(exc).__name__, exc), str(fld)


def _maps_fingerprint(gpf_text, receptor_path):
    """
    Fingerprint of everything the affinity maps depend on: the .gpf content
    (grid box, spacing, atom types, receptor path) plus the receptor file
    content. Stored next to the maps so a later run can tell whether the
    existing maps are still valid or were computed for a different
    box/receptor (in which case they must be regenerated, never reused).
    """
    h = hashlib.sha256()
    h.update(gpf_text.encode("utf-8"))
    try:
        with open(str(receptor_path), "rb") as fh:
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                h.update(chunk)
    except OSError:
        h.update(b"<receptor-unreadable>")
    return h.hexdigest()


def prepare_gpu_maps(s, tools, maps_dir, staged, log_lines):
    """
    Make sure affinity maps exist for the GPU engine.

    * If the user passed a .maps.fld (--maps), use it as-is.
    * Otherwise build one .gpf (union of the ligands' atom types) and run
      autogrid once; every ligand then reuses the same maps.

    Returns (fld_path, error_message).
    """
    maps_dir = Path(maps_dir)
    maps_dir.mkdir(parents=True, exist_ok=True)
    if s.get("maps"):
        return str(Path(s["maps"]).resolve()), None

    autogrid = tools.get("autogrid")
    if not autogrid:
        return None, ("autogrid was not found. AutoDock-GPU needs affinity "
                      "maps: either pass a precomputed .maps.fld with "
                      "--maps, or install autogrid (it ships with the "
                      "AutoDock suite: https://github.com/ccsb-scripps/"
                      "autogrid) and retry.")

    ligand_types = set()
    for item in staged:
        ligand_types |= pdbqt_atom_types(item["path"])
    if s.get("flex"):
        ligand_types |= pdbqt_atom_types(s["flex"])

    gpf_path = maps_dir / "receptor.gpf"
    fp_path = maps_dir / "maps_fingerprint.txt"
    expected_fld = build_gpf(s, ligand_types, gpf_path)
    try:
        gpf_text = Path(gpf_path).read_text(encoding="utf-8")
    except OSError:
        gpf_text = ""
    fingerprint = _maps_fingerprint(gpf_text, s["receptor"])
    maps_valid = False
    if Path(expected_fld).exists() and fp_path.exists():
        try:
            stored = fp_path.read_text(encoding="utf-8").strip()
        except OSError:
            stored = ""
        maps_valid = stored == fingerprint
    if maps_valid:
        # maps already computed for exactly this receptor + box + types
        log_lines.append("reusing affinity maps: %s" % expected_fld)
        return expected_fld, None
    if Path(expected_fld).exists() and fp_path.exists():
        log_lines.append("the grid box or receptor changed since the maps "
                         "were computed - regenerating them")
    elif Path(expected_fld).exists():
        log_lines.append("existing maps were not produced by adtX-Manager "
                         "(no fingerprint) - regenerating them")

    log_lines.append("computing affinity maps with autogrid "
                     "(%s types: %s)" % (len(ligand_types),
                                         " ".join(sorted(ligand_types))))
    ok, out, fld = run_autogrid(autogrid, gpf_path)
    with open(str(maps_dir / "autogrid.log"), "w",
              encoding="utf-8") as fh:
        fh.write(out)
    if not ok:
        tail = "\n".join(out.strip().splitlines()[-12:])
        return None, ("autogrid failed to compute the maps "
                      "(see %s):\n%s" % (maps_dir / "autogrid.log", tail))
    try:
        with open(str(fp_path), "w", encoding="utf-8") as fh:
            fh.write(fingerprint + "\n")
    except OSError:
        pass        # the fingerprint only enables map reuse, nothing more
    return fld, None


def build_gpu_args(gpu_exe, s, ligand_path, resnam, seed):
    """
    Command line for one AutoDock-GPU docking job.

    The DLG (and XML) outputs are written into the current working
    directory, so the caller runs the process with cwd = output dir.
    """
    cmd = [str(gpu_exe)]
    cmd += ["--ffile", str(s["_maps_fld"])]
    cmd += ["--lfile", str(ligand_path)]
    if s.get("flex"):
        cmd += ["--flexres", str(s["flex"])]
    cmd += ["--resnam", str(resnam)]
    cmd += ["--nrun", str(int(s["gpu_nrun"]))]
    if seed is not None:
        cmd += ["--seed", str(int(seed))]
    if s.get("gpu_devnum", 1) != 1:
        cmd += ["--devnum", str(int(s["gpu_devnum"]))]
    if s.get("gpu_lsmet") and s["gpu_lsmet"] != "ad":
        cmd += ["--lsmet", str(s["gpu_lsmet"])]
    if s.get("gpu_lsit") and int(s["gpu_lsit"]) != 300:
        cmd += ["--lsit", str(int(s["gpu_lsit"]))]
    if s.get("gpu_psize") and int(s["gpu_psize"]) != 150:
        cmd += ["--psize", str(int(s["gpu_psize"]))]
    if s.get("gpu_nev"):
        cmd += ["--nev", str(int(s["gpu_nev"]))]
    if s.get("gpu_ngen"):
        cmd += ["--ngen", str(int(s["gpu_ngen"]))]
    if int(s.get("gpu_heuristics", 1)) != 1:
        cmd += ["--heuristics", str(int(s["gpu_heuristics"]))]
    if int(s.get("gpu_autostop", 1)) != 1:
        cmd += ["--autostop", str(int(s["gpu_autostop"]))]
    return cmd


def build_gpu_filelist(s, staged, batch_file):
    """
    Write an AutoDock-GPU --filelist batch file (shared maps variant):
    one ffile line followed by lfile/resnam pairs. All paths absolute
    because the engine runs with its own working directory.
    """
    lines = [str(Path(s["_maps_fld"]).resolve())]
    for item in staged:
        lines.append(str(Path(item["path"]).resolve()))
        lines.append(item["stem"])
    with open(str(batch_file), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return str(batch_file)


# --- DLG parsing ------------------------------------------------------------
# An AutoDock-GPU DLG contains one "DOCKED: MODEL" block per LGA run with
# "Estimated Free Energy of Binding" lines, and (clustering enabled) an RMSD
# TABLE whose rows end with the grep-friendly token "RANKING".

_DLG_ENERGY_RE = re.compile(
    r"Estimated Free Energy of Binding\s*=\s*"
    r"(-?\d+\.?\d*)(?![\d,]\d)")
_DLG_RUN_RE = re.compile(r"Run\s*=\s*(\d+)")
_DLG_RANKING_RE = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+"
    r"(-?\d+\.\d+)\s+RANKING\s*$")


def parse_dlg(path):
    """
    Parse an AutoDock-GPU .dlg.

    Returns (poses, ranking):
      poses   - [{"model": n, "run": n, "energy": float}] best pose per
                LGA run, in DLG order
      ranking - [{"rank", "subrank", "run", "energy", "cluster_rmsd",
                  "ref_rmsd"}] from the RMSD table (may be empty when
                clustering was disabled)
    """
    poses = []
    ranking = []
    model = None
    run = None
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.rstrip("\n")
                if line.startswith("DOCKED: MODEL"):
                    model = None
                    run = None
                    try:
                        model = int(line.split()[-1])
                    except ValueError:
                        model = None
                    continue
                if line.startswith("DOCKED: USER"):
                    m = _DLG_RUN_RE.search(line)
                    if m:
                        run = int(m.group(1))
                    m = _DLG_ENERGY_RE.search(line)
                    if m and model is not None:
                        poses.append({"model": model,
                                      "run": run if run is not None else model,
                                      "energy": float(m.group(1))})
                    continue
                if "RANKING" in line:
                    m = _DLG_RANKING_RE.match(line)
                    if m:
                        ranking.append({
                            "rank": int(m.group(1)),
                            "subrank": int(m.group(2)),
                            "run": int(m.group(3)),
                            "energy": float(m.group(4)),
                            "cluster_rmsd": float(m.group(5)),
                            "ref_rmsd": float(m.group(6)),
                        })
    except OSError:
        return [], []
    return poses, ranking


def extract_dlg_pose_pdbqt(dlg_path, out_path):
    """
    Extract the docked models from a DLG into a standard multi-model
    PDBQT file (this is what AutoDockTools' "Load DLG" does, minus the GUI).
    """
    out_lines = []
    inside = False
    try:
        with open(str(dlg_path), "r", encoding="utf-8", errors="replace") \
                as fh:
            for raw in fh:
                line = raw.rstrip("\n")
                if line.startswith("DOCKED:"):
                    body = line[len("DOCKED:"):].lstrip()
                    out_lines.append(body)
                    if body.startswith("MODEL"):
                        inside = True
                    elif body.startswith("ENDMDL"):
                        inside = False
                elif inside and line.startswith("ROOT"):
                    # torsion tree lines outside DOCKED blocks are not
                    # expected; safety only
                    continue
    except OSError:
        return False
    if not out_lines:
        return False
    with open(str(out_path), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out_lines) + "\n")
    return True


def gpu_best_pose(poses):
    """The lowest-energy pose from parse_dlg() output."""
    if not poses:
        return None
    return min(poses, key=lambda p: p["energy"])


def gpu_top_poses(poses, num_modes):
    """Lowest-energy poses, at most num_modes (like Vina's --num_modes)."""
    ranked = sorted(poses, key=lambda p: p["energy"])[:max(1, num_modes)]
    return ranked
_ACTIVE_PROCS = []
_PROC_LOCK = threading.Lock()   # guards _ACTIVE_PROCS across the
                                  # worker threads and Ctrl+C handling


def _proc_register(proc):
    """Track a live engine process (thread-safe)."""
    with _PROC_LOCK:
        _ACTIVE_PROCS.append(proc)


def _proc_unregister(proc):
    """Stop tracking an engine process (thread-safe, never raises)."""
    with _PROC_LOCK:
        try:
            _ACTIVE_PROCS.remove(proc)
        except ValueError:
            pass


def _proc_snapshot():
    """Copy of the live-process list (thread-safe)."""
    with _PROC_LOCK:
        return list(_ACTIVE_PROCS)


def _run_one_job(ctx, job):
    """Run one docking job (one ligand, one replicate) on any engine."""
    engine = ctx["engine"]
    s = ctx["s"]
    mode = ctx["mode"]
    if engine == "vina":
        log_path = Path(ctx["log_dir"]) / ("%s_rep%d.log"
                                           % (job["stem"], job["rep"]))
        cmd = build_vina_args(ctx["exe"], s, job["path"], job["out"],
                              job["seed"], job.get("cpu", 1), mode,
                              ctx["info"])
        job["cmd"] = cmd
        with open(str(log_path), "wb") as log_fh:
            try:
                proc = subprocess.Popen(cmd, stdout=log_fh,
                                       stderr=subprocess.STDOUT)
                _proc_register(proc)
                try:
                    rc = proc.wait()
                finally:
                    _proc_unregister(proc)
            except Exception as exc:
                log_fh.write(("\n[manager] could not launch the engine: "
                              "%s\n" % exc).encode("utf-8", "replace"))
                rc = 127
        job["rc"] = rc
        job["log"] = str(log_path)
        if mode == "score":
            job["score"] = parse_score_only_log(log_path)
            job["poses"] = []
        else:
            # parse whatever was written, even on a non-zero exit code
            # (a Vina that already wrote a valid output before failing
            # must not be silently erased from the reports - the job
            # status, log and manifest still show the failure; the
            # native batch collector below does exactly the same)
            job["poses"] = parse_vina_pdbqt(job["out"]) \
                if job.get("out") else []
            job["score"] = None
        return job

    # ---- AutoDock-GPU ----------------------------------------------------
    dock_dir = Path(job["dock_dir"])
    dock_dir.mkdir(parents=True, exist_ok=True)
    log_path = dock_dir / ("%s.log" % job["stem"])
    cmd = build_gpu_args(ctx["exe"], s, Path(job["path"]).resolve(),
                         job["stem"], job["seed"])
    job["cmd"] = cmd
    with open(str(log_path), "wb") as log_fh:
        try:
            proc = subprocess.Popen(cmd, stdout=log_fh,
                                   stderr=subprocess.STDOUT,
                                   cwd=str(dock_dir))
            _proc_register(proc)
            try:
                rc = proc.wait()
            finally:
                _proc_unregister(proc)
        except Exception as exc:
            log_fh.write(("\n[manager] could not launch AutoDock-GPU: "
                          "%s\n" % exc).encode("utf-8", "replace"))
            rc = 127
    job["rc"] = rc
    job["log"] = str(log_path)
    job["dlg"] = str(dock_dir / ("%s.dlg" % job["stem"]))
    job["poses"] = []
    job["score"] = None
    # parse whatever DLG was written, even on non-zero exit codes
    poses, ranking = parse_dlg(job["dlg"])
    if poses:
        job["poses"] = [(p["energy"], None, None) for p in poses]
        job["pose_runs"] = [p["run"] for p in poses]
        job["dlg_ranking"] = ranking
        pose_out = dock_dir / ("%s_out.pdbqt" % job["stem"])
        if extract_dlg_pose_pdbqt(job["dlg"], pose_out):
            job["out"] = str(pose_out)
    return job


def terminate_active_procs():
    for proc in _proc_snapshot():
        try:
            proc.terminate()
        except Exception:
            pass


def _print_job_line(done, total, job):
    has_result = bool(job["poses"]) or job["score"] is not None
    if job["rc"] == 0 and has_result:
        tag = C.green("OK")
    elif has_result:
        # AutoDock-GPU may write a usable DLG and still exit non-zero
        # (e.g. autostop after a timeout): the results are kept, but the
        # user should see that something was off.
        tag = C.yellow("OK*")
    else:
        tag = C.red("!!")
    best = None
    if job["poses"]:
        best = min(p[0] for p in job["poses"])
    elif job["score"] is not None:
        best = job["score"]
    if best is not None:
        hit = ""
        cutoff = job.get("_hit_cutoff")
        if cutoff is not None:
            hit = C.green("  hit") if best <= cutoff else C.dim("")
        print("  %s [%3d/%d] %-30s rep%-2d best: %s kcal/mol%s"
              % (tag, done, total, job["stem"][:30], job["rep"],
                 C.bold("%.1f" % best) if best is not None else "?", hit))
    else:
        print("  %s [%3d/%d] %-30s rep%-2d FAILED (log: %s)"
              % (tag, done, total, job["stem"][:30], job["rep"],
                 Path(job["log"]).name))


def run_parallel(ctx, jobs):
    """
    Run jobs concurrently: one engine process per ligand/replicate,
    distributed across the available CPU cores.
    """
    s = ctx["s"]
    engine = ctx["engine"]
    if engine == "vina":
        total_cpu = s["cpu"] if s["cpu"] and s["cpu"] > 0 else \
            (os.cpu_count() or 1)
        workers = max(1, min(total_cpu, len(jobs)))
        # spread the cores across the concurrent engine processes
        per_proc_cpu = max(1, total_cpu // workers)
        for job in jobs:
            job["cpu"] = per_proc_cpu
        info("Engine: parallel - %d AutoDock Vina job(s) on %d worker "
             "slot(s) (--cpu %d per Vina process)"
             % (len(jobs), workers, per_proc_cpu))
    else:
        # one AutoDock-GPU process per ligand; the GPU is shared, so a
        # modest number of concurrent jobs avoids device saturation
        workers = s["cpu"] if s["cpu"] and s["cpu"] > 0 else \
            min(4, os.cpu_count() or 1)
        workers = max(1, min(workers, len(jobs)))
        info("Engine: parallel - %d AutoDock-GPU job(s), up to %d "
             "concurrent process(es) sharing the device"
             % (len(jobs), workers))
    cutoff = s.get("hit_cutoff")
    for job in jobs:
        job["_hit_cutoff"] = cutoff
    done = 0
    futures = {}
    pool = ThreadPoolExecutor(max_workers=workers)
    try:
        # NOTE: no with-block here. The with-block would drain the
        # whole queue (every submitted job docks to the end) before
        # letting the KeyboardInterrupt handler run, making Ctrl+C
        # unable to actually stop a screening.
        futures = {pool.submit(_run_one_job, ctx, job): job
                   for job in jobs}
        for future in as_completed(futures):
            job = future.result()
            done += 1
            _print_job_line(done, len(jobs), job)
    except KeyboardInterrupt:
        err("Interrupted by user - terminating docking processes ...")
        # cancel everything not started yet, kill the running engines,
        # then detach from the pool instead of waiting for the queue
        for future in futures:
            future.cancel()
        terminate_active_procs()
        pool.shutdown(wait=False)
        print("\nStopped. Partial outputs are kept in %s" % s["out_dir"])
        raise SystemExit(130)
    else:
        pool.shutdown(wait=True)
    return jobs


def run_native_batch_vina(ctx, staged):
    """Vina's native --batch mode: one process, all ligands per replicate."""
    vina_path = ctx["exe"]
    s = ctx["s"]
    log_dir = Path(s["out_dir"]) / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    stage_dir = staged[0]["path"]
    # staging dir (all ligands live in the same folder)
    stage_dir = Path(stage_dir).parent
    jobs = []
    for rep in range(1, s["replicates"] + 1):
        rep_dir = Path(s["out_dir"]) if s["replicates"] == 1 else \
            Path(s["out_dir"]) / ("rep%d" % rep)
        rep_dir.mkdir(parents=True, exist_ok=True)
        seed = seed_for_replicate(s["seed"], rep)
        cmd = [str(vina_path)]
        if s["maps"]:
            cmd += ["--maps", str(s["maps"])]
        else:
            cmd += ["--receptor", str(s["receptor"])]
        if s["flex"]:
            cmd += ["--flex", str(s["flex"])]
        cmd += ["--batch", str(stage_dir), "--dir", str(rep_dir)]
        if not s["maps"]:
            cmd += ["--center_x", "%.4f" % s["center_x"],
                    "--center_y", "%.4f" % s["center_y"],
                    "--center_z", "%.4f" % s["center_z"],
                    "--size_x", "%.4f" % s["size_x"],
                    "--size_y", "%.4f" % s["size_y"],
                    "--size_z", "%.4f" % s["size_z"]]
        cmd += ["--exhaustiveness", str(int(s["exhaustiveness"])),
                "--num_modes", str(int(s["num_modes"])),
                "--min_rmsd", "%g" % s["min_rmsd"],
                "--energy_range", "%g" % s["energy_range"]]
        if s["max_evals"] > 0:
            cmd += ["--max_evals", str(int(s["max_evals"]))]
        if seed is not None:
            cmd += ["--seed", str(int(seed))]
        if s["cpu"]:
            cmd += ["--cpu", str(int(s["cpu"]))]
        if s["scoring"] != "vina":
            cmd += ["--scoring", s["scoring"]]
        if abs(s["spacing"] - 0.375) > 1e-9:
            cmd += ["--spacing", "%g" % s["spacing"]]
        if s["force_even_voxels"]:
            cmd += ["--force_even_voxels"]
        if s["verbosity"] != 1:
            cmd += ["--verbosity", str(int(s["verbosity"]))]

        log_path = log_dir / ("batch_rep%d.log" % rep)
        info("Engine: native batch (replicate %d/%d) - output: %s"
             % (rep, s["replicates"], rep_dir))
        print("  " + fmt_cmd(cmd))
        rc = 0
        try:
            with open(str(log_path), "wb") as log_fh:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT)
                _proc_register(proc)
                try:
                    for line in iter(proc.stdout.readline, b""):
                        log_fh.write(line)
                        try:
                            text = line.decode("utf-8", "replace").rstrip()
                            if text:
                                print("    | " + text)
                        except BrokenPipeError:
                            pass    # stdout closed (piped to head): keep logging
                    rc = proc.wait()
                finally:
                    # never leave the engine running (or registered)
                    # when the tee loop breaks (e.g. BrokenPipeError
                    # when piping the output to head)
                    _proc_unregister(proc)
                    if proc.poll() is None:
                        terminate_active_procs()
        except KeyboardInterrupt:
            err("Interrupted by user - terminating the engine ...")
            terminate_active_procs()
            print("\nStopped. Partial outputs are kept in %s" % s["out_dir"])
            raise SystemExit(130)
        if rc != 0:
            warn("The native batch run exited with code %d (replicate %d); "
                 "check %s for the engine's error message."
                 % (rc, rep, log_path))

        # collect per-ligand outputs written by vina's batch mode
        ligand_in = {item["stem"]: item["path"] for item in staged}
        for entry in sorted(rep_dir.glob("*.pdbqt")):
            stem = entry.stem
            stem = re.sub(r"_out$", "", stem)
            stem = re.sub(r"_instance\d+$", "", stem)
            # parse whatever was written, even if vina exited non-zero
            # (it skips bad ligands and keeps docking the rest)
            poses = parse_vina_pdbqt(entry)
            jobs.append({
                "stem": stem, "rep": rep,
                # input ligand when we staged it (molecular weight,
                # manifest and RMSD reference come from it), else the
                # output file so the job is still traceable
                "path": ligand_in.get(stem, str(entry)),
                "ligand_in": ligand_in.get(stem, ""),
                "out": str(entry), "seed": seed, "cpu": s["cpu"] or 0,
                "rc": 0 if poses else 1, "poses": poses, "score": None,
                "log": str(log_path), "cmd": cmd,
            })
    return jobs


def run_native_batch_gpu(ctx, staged):
    """
    AutoDock-GPU native batch mode: one process per replicate with a
    --filelist batch file (shared maps), DLGs written to the run folder.
    """
    gpu_exe = ctx["exe"]
    s = ctx["s"]
    log_dir = Path(s["out_dir"]) / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for rep in range(1, s["replicates"] + 1):
        rep_dir = Path(s["out_dir"]) if s["replicates"] == 1 else \
            Path(s["out_dir"]) / ("rep%d" % rep)
        rep_dir.mkdir(parents=True, exist_ok=True)
        seed = seed_for_replicate(s["seed"], rep)
        batch_file = (rep_dir / ("batch_rep%d.list" % rep)).resolve()
        build_gpu_filelist(s, staged, batch_file)
        cmd = [str(gpu_exe), "--filelist", str(batch_file),
               "--nrun", str(int(s["gpu_nrun"]))]
        if seed is not None:
            cmd += ["--seed", str(int(seed))]
        if s.get("gpu_devnum", 1) != 1:
            cmd += ["--devnum", str(int(s["gpu_devnum"]))]
        if s.get("gpu_lsmet") and s["gpu_lsmet"] != "ad":
            cmd += ["--lsmet", str(s["gpu_lsmet"])]
        if s.get("gpu_lsit") and int(s["gpu_lsit"]) != 300:
            cmd += ["--lsit", str(int(s["gpu_lsit"]))]
        if s.get("gpu_psize") and int(s["gpu_psize"]) != 150:
            cmd += ["--psize", str(int(s["gpu_psize"]))]
        if s.get("gpu_nev"):
            cmd += ["--nev", str(int(s["gpu_nev"]))]
        if s.get("gpu_ngen"):
            cmd += ["--ngen", str(int(s["gpu_ngen"]))]
        if int(s.get("gpu_heuristics", 1)) != 1:
            cmd += ["--heuristics", str(int(s["gpu_heuristics"]))]
        if int(s.get("gpu_autostop", 1)) != 1:
            cmd += ["--autostop", str(int(s["gpu_autostop"]))]

        log_path = log_dir / ("batch_rep%d.log" % rep)
        info("Engine: AutoDock-GPU batch (replicate %d/%d) - output: %s"
             % (rep, s["replicates"], rep_dir))
        print("  " + fmt_cmd(cmd))
        rc = 0
        try:
            with open(str(log_path), "wb") as log_fh:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT,
                                         cwd=str(rep_dir))
                _proc_register(proc)
                try:
                    for line in iter(proc.stdout.readline, b""):
                        log_fh.write(line)
                        try:
                            text = line.decode("utf-8", "replace").rstrip()
                            if text:
                                print("    | " + text)
                        except BrokenPipeError:
                            pass    # stdout closed (piped to head): keep logging
                    rc = proc.wait()
                finally:
                    # never leave AutoDock-GPU running (or registered)
                    # when the tee loop breaks
                    _proc_unregister(proc)
                    if proc.poll() is None:
                        terminate_active_procs()
        except KeyboardInterrupt:
            err("Interrupted by user - terminating AutoDock-GPU ...")
            terminate_active_procs()
            print("\nStopped. Partial outputs are kept in %s" % s["out_dir"])
            raise SystemExit(130)
        if rc != 0:
            warn("AutoDock-GPU exited with code %d (replicate %d); "
                 "check %s - DLGs written so far are still collected."
                 % (rc, rep, log_path))

        # collect the DLGs written next to the batch file
        for item in staged:
            dlg_path = rep_dir / ("%s.dlg" % item["stem"])
            poses, ranking = parse_dlg(dlg_path)
            pose_out = rep_dir / ("%s_out.pdbqt" % item["stem"])
            if poses:
                extract_dlg_pose_pdbqt(dlg_path, pose_out)
            jobs.append({
                "stem": item["stem"], "rep": rep, "path": item["path"],
                "out": str(pose_out) if pose_out.exists() else "",
                "seed": seed, "cpu": 0,
                "rc": 0 if poses else 1,
                "poses": [(p["energy"], None, None) for p in poses],
                "pose_runs": [p["run"] for p in poses],
                "dlg_ranking": ranking, "score": None,
                "log": str(log_path), "cmd": cmd,
                "dlg": str(dlg_path), "dock_dir": str(rep_dir),
            })
    return jobs


# ============================================================================
# Output parsing (Vina)
# ============================================================================
def parse_vina_pdbqt(path):
    """
    Parse `REMARK VINA RESULT:` records from an output PDBQT.
    Returns a list of (affinity, rmsd_lb, rmsd_ub) tuples, pose order.
    """
    poses = []
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("REMARK VINA RESULT:"):
                    parts = line.split(":", 1)[1].split()
                    if len(parts) >= 3:
                        try:
                            poses.append((float(parts[0]), float(parts[1]),
                                          float(parts[2])))
                        except ValueError:
                            continue
    except OSError:
        return []
    return poses


def parse_score_only_log(log_path):
    """Extract the binding score from a --score_only log."""
    try:
        text = Path(log_path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = re.search(
        r"Estimated Free Energy of Binding\s*:\s*"
        r"(-?\d+(?:\.\d+)?)(?![\d,]\d)",
        text)
    if match:
        return float(match.group(1))
    match = re.search(r"^Estimated Free Energy of Binding.*?"
                      r"(-?\d+\.\d+)(?![\d,]\d)", text, re.MULTILINE)
    return float(match.group(1)) if match else None


# ============================================================================
# Aggregation and ranking (replicate statistics)
# ============================================================================

def aggregate_results(jobs, temperature, hit_cutoff):
    """
    Build the ranked ligand table from job records.

    Per ligand, statistics are computed over the best score of each
    successful replicate run (mean, sample SD, SEM, 95% CI, CV), as is
    common practice for stochastic docking studies.
    """
    by_ligand = {}
    for job in jobs:
        rep_scores = [p[0] for p in job["poses"]]
        if rep_scores:
            best_pose = min(job["poses"], key=lambda p: p[0])
        elif job["score"] is not None:
            best_pose = (job["score"], None, None)
        else:
            continue                      # failed run
        entry = by_ligand.setdefault(
            job["stem"], {"replicates": [], "poses_total": 0,
                          "best_pose": None, "outputs": [], "mw": None,
                          "heavy": None, "ligand_path": ""})
        if entry.get("mw") is None:
            mw = pdbqt_molecular_weight(job.get("path", ""))
            entry["mw"] = mw
        if entry.get("heavy") is None:
            entry["heavy"] = pdbqt_heavy_atom_count(job.get("path", ""))
        if not entry.get("ligand_path"):
            entry["ligand_path"] = job.get("path", "")
        entry["replicates"].append({
            "rep": job["rep"], "score": best_pose[0],
            "rmsd_input": job.get("rmsd_input"),
            "seed": job.get("seed"), "out": job.get("out", ""),
            "poses": job["poses"],
            "best_coords": job.get("best_coords"),
        })
        entry["poses_total"] += len(job["poses"])
        if best_pose[0] < (entry["best_pose"][0]
                           if entry["best_pose"] else 1e9):
            entry["best_pose"] = best_pose
            entry["best_out"] = job.get("out", "")
            entry["best_rmsd"] = job.get("rmsd_input")
            entry["best_coords"] = job.get("best_coords")
            entry["best_rep"] = job.get("rep")
        entry["outputs"].append(job.get("out", ""))

    rows = []
    for stem, entry in by_ligand.items():
        scores = [r["score"] for r in entry["replicates"]]
        stats = replicate_stats(scores)
        best = entry["best_pose"][0]
        # RMSD of the replicate best poses to the global best pose
        # (reproducibility across independent runs; only meaningful
        # when more than one replicate succeeded). rmsd_inplace can
        # return None when a replicate output could not be compared
        # (atom-count mismatch, unreadable file): those replicates are
        # excluded instead of poisoning sum()/max(). The replicate that
        # HOLDS the global best pose is excluded from the mean (its
        # self-RMSD of 0 would bias the spread down; the max is
        # unaffected because the self term is always 0).
        best_coords = entry.get("best_coords")
        best_rep = entry.get("best_rep")
        if len(entry["replicates"]) > 1 and best_coords:
            rep_rmsds = [r for r in (
                rmsd_inplace(best_coords, rep["best_coords"])
                for rep in entry["replicates"]
                if rep.get("best_coords") and rep["rep"] != best_rep)
                if r is not None]
        else:
            rep_rmsds = []
        row = {
            "ligand": stem,
            "best": best,
            "mean": stats["mean"],
            "sd": stats["sd"], "sem": stats["sem"],
            "ci_lo": stats["ci_lo"], "ci_hi": stats["ci_hi"],
            "cv": stats["cv"],
            "n_ok": stats["n"],
            "n_poses": entry["poses_total"],
            "rmsd_input": entry.get("best_rmsd"),
            "rep_rmsd_mean": (round(sum(rep_rmsds) / len(rep_rmsds), 3)
                             if rep_rmsds else None),
            "rep_rmsd_max": (round(max(rep_rmsds), 3)
                              if rep_rmsds else None),
            "best_out": entry.get("best_out", ""),
            "mw": entry.get("mw"),
            "heavy_atoms": entry.get("heavy"),
            "le": ligand_efficiency(best, entry.get("heavy")),
            "le_mean": ligand_efficiency(stats["mean"],
                                         entry.get("heavy"))
            if stats["mean"] is not None else None,
            "ligand_path": entry.get("ligand_path", ""),
            "ki_best": ki_molar(best, temperature),
            "ki_mean": ki_molar(stats["mean"], temperature)
            if stats["mean"] is not None else None,
            "hit": ("YES" if hit_cutoff is not None and best <= hit_cutoff
                    else "no"),
        }
        rows.append(row)
    rows.sort(key=lambda r: (r["mean"], r["best"]))
    for i, row in enumerate(rows, 1):
        row["rank"] = i
    return rows


# ============================================================================
# Reports: console ranking, CSV, XLSX and manifest
# ============================================================================

def fmt_val(value, spec):
    return "" if value is None else format(value, spec)


def print_ranking_console(rows, s, mode):
    """Early prioritization: print the ranking to the terminal."""
    temp = s["temperature"]
    engine = ENGINE_LABEL.get(s.get("engine_sel", "vina"), "AutoDock Vina")
    print()
    rule("EARLY PRIORITIZATION - ranked by mean affinity")
    print("  Engine: %s · best pose of each replicate" % engine)
    if s["hit_cutoff"] is not None:
        print("  Hit criterion: best affinity <= %g kcal/mol"
              " (column 'Hit' = YES)" % s["hit_cutoff"])
    print("  Ki estimated as exp(dG/RT), R = %.6g kcal/(mol*K), T = %g K"
          % (R_GAS_KCAL, temp))
    if not rows:
        warn("No successful results to rank.")
        return

    top = max(1, int(s["top"]))
    shown = rows[:top]
    if mode == "score":
        header = "  %-4s %-28s %12s %14s %6s" % ("Rank", "Ligand", "Score",
                                                "Ki", "LE")
        print(C.bold(C.cyan(header)))
        print("  " + C.dim("-" * 78))
        for r in shown:
            le = ("%.2f" % r["le"]) if r.get("le") is not None else "  -"
            print("  %-4d %-28s %12.2f %14s %6s"
                  % (r["rank"], r["ligand"][:28], r["best"],
                     ki_readable(r["ki_best"], ascii_only=True), le))
    else:
        header = "  %-4s %-20s %8s %14s %16s %6s %5s %5s" % (
            "Rank", "Ligand", "Best", "Mean+/-SD", "Ki (best)",
            "LE", "RMSD", "Hit")
        print(C.bold(C.cyan(header)))
        print("  " + C.dim("-" * 86))
        for r in shown:
            mean_sd = ("%.2f" % r["mean"]) if r["sd"] is None else \
                ("%.2f +/- %.2f" % (r["mean"], r["sd"]))
            rmsd = ("%.2f" % r["rmsd_input"]) \
                if r.get("rmsd_input") is not None else "  -"
            le = ("%.2f" % r["le"]) if r.get("le") is not None else "  -"
            hit = C.green("YES") if r["hit"] == "YES" else C.dim("no")
            print("  %-4d %-20s %8.2f %14s %16s %6s %5s %5s"
                  % (r["rank"], r["ligand"][:20], r["best"], mean_sd,
                     ki_readable(r["ki_best"], ascii_only=True), le, rmsd,
                     hit))
    print(C.dim("  RMSD = best pose vs input ligand conformation (A); "
                "LE = -dG / heavy atoms (kcal/mol/HA)"))
    print(C.dim("  LE guide (drug-like): >= 0.45 excellent, 0.30-0.45 "
                "good, 0.20-0.30 moderate, < 0.20 poor"))
    print(C.dim("  see reports for replicate RMSD and per-pose details"))
    if s["hit_cutoff"] is not None:
        n_hits = sum(1 for r in rows if r["hit"] == "YES")
        print()
        print("  Hits: %s of %d ranked ligand(s) at %g kcal/mol"
              % (C.bold(str(n_hits)), len(rows), s["hit_cutoff"]))
    if len(rows) > top:
        print("  (showing top %d of %d; see ranked_hits.csv / .xlsx for "
              "the full table)" % (top, len(rows)))
    print_energy_histogram(rows)


def ranked_header_and_styles():
    header = [
        "Rank", "Ligand", "Best affinity (kcal/mol)",
        "Mean affinity (kcal/mol)", "SD (kcal/mol)", "SEM (kcal/mol)",
        "95% CI lower", "95% CI upper", "CV (%)",
        "Ki best (M)", "Ki best (readable)", "Ki mean (M)",
        "Ki mean (readable)", "Replicates OK", "Poses total",
        "MW (g/mol)", "Heavy atoms", "LE best (kcal/mol/HA)",
        "LE mean (kcal/mol/HA)", "H-bonds", "Hydrophobic",
        "Salt bridges", "Pi-Pi/Pi-cat/halogen", "Total interactions",
        "Key residues",
        "RMSD vs input (A)", "Rep RMSD mean (A)", "Rep RMSD max (A)",
        "Hit", "Best pose file",
    ]
    styles = [XlsxWriter.STYLE_F3, None, XlsxWriter.STYLE_F3,
              XlsxWriter.STYLE_F3, XlsxWriter.STYLE_F3,
              XlsxWriter.STYLE_F3, XlsxWriter.STYLE_F3,
              XlsxWriter.STYLE_F3, XlsxWriter.STYLE_F2,
              XlsxWriter.STYLE_SCI, None, XlsxWriter.STYLE_SCI,
              None, None, None, XlsxWriter.STYLE_F2,
              None, XlsxWriter.STYLE_F3, XlsxWriter.STYLE_F3,
              None, None, None, None, None, None,
              XlsxWriter.STYLE_F2, XlsxWriter.STYLE_F2,
              XlsxWriter.STYLE_F2, None, None]
    return header, styles


RANKED_CSV_FLOAT_COLS = {2, 3, 4, 5, 6, 7}       # 3 decimals
RANKED_CSV_KI_COLS = {9, 11}                      # scientific
RANKED_CSV_FLOAT2_COLS = {8, 15, 25, 26, 27}     # 2 decimals (CV, MW, RMSD)
RANKED_CSV_FLOAT3_COLS = {17, 18}                 # 3 decimals (LE)
RANKED_CSV_INT_COLS = {0, 13, 14, 16, 19, 20, 21, 22, 23}


def format_ranked_csv_cell(idx, value):
    """Format one cell of ranked_hits.csv for stable, readable output."""
    if value is None or value == "":
        return ""
    if isinstance(value, str):
        return value
    if idx in RANKED_CSV_INT_COLS or isinstance(value, int):
        return "%d" % value
    if idx in RANKED_CSV_KI_COLS:
        return "%.6e" % value
    if idx in RANKED_CSV_FLOAT_COLS:
        return "%.3f" % value
    if idx in RANKED_CSV_FLOAT3_COLS:
        return "%.3f" % value
    if idx in RANKED_CSV_FLOAT2_COLS:
        return "%.2f" % value
    return "%s" % value


def ranked_rows_flat(rows):
    out = []
    for r in rows:
        out.append([
            r["rank"], r["ligand"], round(r["best"], 3),
            None if r["mean"] is None else round(r["mean"], 3),
            None if r["sd"] is None else round(r["sd"], 3),
            None if r["sem"] is None else round(r["sem"], 3),
            None if r["ci_lo"] is None else round(r["ci_lo"], 3),
            None if r["ci_hi"] is None else round(r["ci_hi"], 3),
            None if r["cv"] is None else round(r["cv"], 2),
            r["ki_best"], ki_readable(r["ki_best"]),
            None if r["ki_mean"] is None else r["ki_mean"],
            None if r["ki_mean"] is None else ki_readable(r["ki_mean"]),
            r["n_ok"], r["n_poses"],
            None if r["mw"] is None else round(r["mw"], 2),
            r.get("heavy_atoms"),
            None if r.get("le") is None else round(r["le"], 3),
            None if r.get("le_mean") is None else round(r["le_mean"], 3),
            r.get("n_hbonds"), r.get("n_hydrophobic"),
            r.get("n_salt"), r.get("n_pipi"),
            r.get("n_total"), r.get("key_residues"),
            None if r["rmsd_input"] is None else round(r["rmsd_input"], 2),
            None if r["rep_rmsd_mean"] is None
            else round(r["rep_rmsd_mean"], 2),
            None if r["rep_rmsd_max"] is None
            else round(r["rep_rmsd_max"], 2),
            r["hit"], r["best_out"],
        ])
    return out


def write_csv_reports(out_dir, rows, jobs, mode, temperature, analysis=None):
    """Write ranked_hits.csv, all_poses.csv and interactions.csv."""
    ranked_path = Path(out_dir) / "ranked_hits.csv"
    poses_path = Path(out_dir) / "all_poses.csv"

    with open(str(ranked_path), "w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.writer(fh)
        if mode == "score":
            writer.writerow(["Rank", "Ligand", "Score (kcal/mol)",
                             "Ki (M)", "Ki (readable)", "Heavy atoms",
                             "LE (kcal/mol/HA)", "Output file"])
            for r in rows:
                writer.writerow([r["rank"], r["ligand"],
                                 "%.3f" % r["best"], "%.6e" % r["ki_best"],
                                 ki_readable(r["ki_best"]),
                                 "" if r.get("heavy_atoms") is None
                                 else r["heavy_atoms"],
                                 "" if r.get("le") is None
                                 else "%.3f" % r["le"],
                                 r["best_out"]])
        else:
            header, _ = ranked_header_and_styles()
            writer.writerow(header)
            for row in ranked_rows_flat(rows):
                writer.writerow([
                    "" if v is None else format_ranked_csv_cell(i, v)
                    for i, v in enumerate(row)])

    with open(str(poses_path), "w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["Ligand", "Replicate", "Seed", "Pose",
                         "Affinity (kcal/mol)", "Ki (M)",
                         "Ki (readable)", "RMSD l.b. (A)",
                         "RMSD u.b. (A)", "RMSD vs input (A)",
                         "H-bonds", "Hydrophobic", "Salt bridges",
                         "Pi-Pi/Pi-cat/halogen", "Total interactions",
                         "Output file"])
        for job in sorted(jobs, key=lambda j: (j["stem"], j["rep"])):
            if not job["poses"]:
                continue
            pose_rmsd = job.get("pose_rmsd_input") or []
            for i, (aff, lb, ub) in enumerate(job["poses"], 1):
                rmsd_in = pose_rmsd[i - 1] if i <= len(pose_rmsd) else None
                counts = (analysis or {}).get("per_pose", {}).get(
                    (job["stem"], job["rep"], i))
                if counts is not None:
                    c = counts["counts"]
                    n_hb = c.get("H-bond", 0)
                    n_hy = c.get("Hydrophobic", 0)
                    n_sa = c.get("Salt bridge", 0)
                    n_pi = (c.get("Pi-Pi", 0) + c.get("Pi-cation", 0) +
                            c.get("Halogen bond", 0))
                    n_tot = counts["total"]
                else:
                    n_hb = n_hy = n_sa = n_pi = n_tot = ""
                writer.writerow([
                    job["stem"], job["rep"],
                    "" if job.get("seed") is None else job["seed"],
                    i, "%.3f" % aff, "%.6e" % ki_molar(aff, temperature),
                    ki_readable(ki_molar(aff, temperature)),
                    "" if lb is None else "%.2f" % lb,
                    "" if ub is None else "%.2f" % ub,
                    "" if rmsd_in is None else "%.2f" % rmsd_in,
                    n_hb, n_hy, n_sa, n_pi, n_tot,
                    job["out"]])

    interactions_path = None
    if analysis:
        interactions_path = Path(out_dir) / "interactions.csv"
        with open(str(interactions_path), "w", encoding="utf-8-sig",
                  newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["Ligand", "Replicate", "Pose", "Chain",
                             "Residue", "ResNum", "Rec_Atom", "Lig_Atom",
                             "Type", "Distance_A", "Angle_deg"])
            for r in analysis["rows"]:
                writer.writerow([r["Ligand"], r["Replicate"], r["Pose"],
                                 r["Chain"], r["Residue"], r["ResNum"],
                                 r["Rec_Atom"], r["Lig_Atom"], r["Type"],
                                 "%.2f" % r["Distance_A"],
                                 "" if r.get("Angle_deg") is None
                                 else "%.1f" % r["Angle_deg"]])
    return (str(ranked_path), str(poses_path),
            str(interactions_path) if interactions_path else None)


def write_xlsx_report(out_dir, rows, jobs, s, mode, meta, analysis=None):
    """Write ranked_hits.xlsx with data sheets, run info and charts."""
    xlsx = XlsxWriter()
    if mode == "score":
        xlsx.add_sheet(
            "Ranked Hits",
            ["Rank", "Ligand", "Score (kcal/mol)", "Ki (M)",
             "Ki (readable)", "Heavy atoms", "LE (kcal/mol/HA)",
             "Output file"],
            [[r["rank"], r["ligand"], round(r["best"], 3), r["ki_best"],
              ki_readable(r["ki_best"]), r.get("heavy_atoms"),
              None if r.get("le") is None else round(r["le"], 3),
              r["best_out"]] for r in rows],
            col_styles=[None, None, XlsxWriter.STYLE_F3,
                        XlsxWriter.STYLE_SCI, None, None,
                        XlsxWriter.STYLE_F3, None])
    else:
        header, styles = ranked_header_and_styles()
        xlsx.add_sheet("Ranked Hits", header, ranked_rows_flat(rows),
                       col_styles=styles, hit_col=28)

    pose_rows = []
    for job in sorted(jobs, key=lambda j: (j["stem"], j["rep"])):
        if not job["poses"]:
            continue
        pose_rmsd = job.get("pose_rmsd_input") or []
        for i, (aff, lb, ub) in enumerate(job["poses"], 1):
            rmsd_in = pose_rmsd[i - 1] if i <= len(pose_rmsd) else None
            counts = (analysis or {}).get("per_pose", {}).get(
                (job["stem"], job["rep"], i))
            if counts is not None:
                c = counts["counts"]
                p_hb = c.get("H-bond", 0)
                p_hy = c.get("Hydrophobic", 0)
                p_sa = c.get("Salt bridge", 0)
                p_pi = (c.get("Pi-Pi", 0) + c.get("Pi-cation", 0) +
                        c.get("Halogen bond", 0))
                p_tot = counts["total"]
            else:
                p_hb = p_hy = p_sa = p_pi = p_tot = None
            pose_rows.append([
                job["stem"], job["rep"],
                "" if job.get("seed") is None else job["seed"], i,
                round(aff, 3), ki_molar(aff, s["temperature"]),
                ki_readable(ki_molar(aff, s["temperature"])),
                None if lb is None else round(lb, 2),
                None if ub is None else round(ub, 2),
                None if rmsd_in is None else round(rmsd_in, 2),
                p_hb, p_hy, p_sa, p_pi, p_tot,
                job["out"]])
    xlsx.add_sheet(
        "All Poses",
        ["Ligand", "Replicate", "Seed", "Pose", "Affinity (kcal/mol)",
         "Ki (M)", "Ki (readable)", "RMSD l.b. (A)", "RMSD u.b. (A)",
         "RMSD vs input (A)", "H-bonds", "Hydrophobic", "Salt bridges",
         "Pi-Pi/Pi-cat/halogen", "Total interactions", "Output file"],
        pose_rows,
        col_styles=[None, None, None, None, XlsxWriter.STYLE_F3,
                    XlsxWriter.STYLE_SCI, None, XlsxWriter.STYLE_F2,
                    XlsxWriter.STYLE_F2, XlsxWriter.STYLE_F2, None, None,
                    None, None, None, None])

    if analysis and mode != "score":
        try:
            add_interaction_sheets(xlsx, analysis, rows)
        except Exception as exc:      # analysis sheets are a bonus
            warn("Interaction sheets could not be generated (%s: %s)"
                 % (type(exc).__name__, exc))

    config_rows = [[k, str(v)] for k, v in sorted(meta.items())]
    config_rows += [["", ""]]
    for label, citation in ALL_CITATIONS:
        config_rows.append(["Citation (%s)" % label, citation])
    config_rows += [
        ["", ""],
        ["Manager", "%s %s - %s" % (APP_NAME, APP_VERSION, APP_URL)],
        ["Author", AUTHOR_INFO["name"]],
        ["Author affiliation", AUTHOR_INFO["affiliation"]],
        ["Author website", AUTHOR_INFO["website"]],
        ["Ki note", "Ki = exp(dG / (R*T)), R = %.6g kcal/(mol*K), "
         "T = %g K. dG is assumed equal to the (empirical) docking "
         "score; treat Ki values as rough estimates, not measured "
         "constants." % (R_GAS_KCAL, s["temperature"])],
        ["LE note", "Ligand efficiency LE = -dG / N_heavy "
         "(kcal/mol per heavy atom; heavy atoms exclude hydrogens). "
         "Rough guide for drug-like ligands: >= 0.45 excellent, "
         "0.30-0.45 good, 0.20-0.30 moderate, < 0.20 poor. Reference: "
         "Hopkins et al., Drug Discov. Today 9 (2004) 430-431."],
        ["RMSD note", "'RMSD vs input' = RMSD between a docked pose and "
         "the input ligand conformation (in-place, heavy atoms, no "
         "alignment; flexible-residue side chains are excluded - the "
         "metric covers ligand atoms only). AutoDock-GPU: the engine-"
         "reported reference RMSD is used when available (it is measured "
         "against the input ligand conformation, like ours, and it is "
         "symmetry-aware). 'Rep RMSD' = RMSD between the best "
         "pose of each replicate and the global best pose. Vina's "
         "per-pose l.b./u.b. RMSD (in 'All Poses') is measured by Vina "
         "against the best mode of the same run."],
        ["Interactions note", "Geometric criteria (Angstrom): H-bond "
         "donor...acceptor <= %.1f (H...acceptor <= %.1f and D-H...A angle "
         ">= %.0f deg when the polar hydrogen is present - PLIP-style; the "
         "classic heavy-atom approximation stands when it is not; a "
         "donor is any N/O/S typed as donor or carrying a polar hydrogen, "
         "so a hydroxyl O typed OA donates through its HD); "
         "hydrophobic C...C <= %.1f; salt bridge "
         "<= %.1f (charged groups; formal charges approximated from "
         "AutoDock partial charges, |q| >= %.2f); pi-pi ring centroids "
         "<= %.1f with ring normals within %.0f degrees; pi-cation "
         "<= %.1f; halogen bond X...acceptor <= %.1f with a C-X...A "
         "sigma-hole angle >= %.0f deg when the bonded partner is "
         "resolved (distance-only otherwise). Aromatic rings come from "
         "the AutoDock 'A' typing (ligand) and the PHE/TYR/TRP/HIS side "
         "chain atoms (receptor). Distances are rounded to 0.01 A and "
         "D-H...A angles to 0.1 deg; hydrophobic contacts are reported "
         "once per ligand atom / "
         "residue pair."
         % (INTERACTION_CRITERIA["hbond_da_max"],
            INTERACTION_CRITERIA["hbond_ha_max"],
            INTERACTION_CRITERIA["hbond_dha_min"],
            INTERACTION_CRITERIA["hydrophobic_max"],
            INTERACTION_CRITERIA["salt_bridge_max"],
            INTERACTION_CRITERIA["min_ligand_charge"],
            INTERACTION_CRITERIA["pi_pi_centroid_max"],
            INTERACTION_CRITERIA["pi_pi_angle_max"],
            INTERACTION_CRITERIA["pi_cation_max"],
            INTERACTION_CRITERIA["halogen_max"],
            INTERACTION_CRITERIA["halogen_angle_min"])],
    ]
    xlsx.add_sheet("Run Configuration", ["Parameter", "Value"],
                   config_rows, autofilter=False)

    if s.get("charts", True):
        try:
            add_result_charts(xlsx, rows, s, mode)
        except Exception as exc:      # charts are a bonus, never fatal
            warn("Charts could not be generated (%s)" % exc)
        if analysis and mode != "score":
            try:
                add_interaction_charts(xlsx, analysis, rows)
            except Exception as exc:
                warn("Interaction charts could not be generated (%s: %s)"
                     % (type(exc).__name__, exc))
    path = Path(out_dir) / "ranked_hits.xlsx"
    return xlsx.save(path)


def write_manifest(out_dir, s, jobs, rows, meta):
    path = Path(out_dir) / "run_manifest.json"
    payload = {
        "manager": {"name": APP_NAME, "version": APP_VERSION, "url": APP_URL,
                    "engine": ENGINE_LABEL.get(s.get("engine_sel", "vina"))},
        "author": AUTHOR_INFO,
        "meta": meta,
        "settings": {k: v for k, v in s.items()
                     if not k.startswith("_")},
        "jobs": [
            {"ligand": j["stem"], "replicate": j["rep"],
             "seed": j.get("seed"), "rc": j.get("rc"),
             "poses": len(j.get("poses") or []),
             "best": (min((p[0] for p in j["poses"]), default=None)
                      if j.get("poses") else j.get("score")),
             "rmsd_vs_input": j.get("rmsd_input"),
             "output": j.get("out", ""), "log": j.get("log", ""),
             "dlg": j.get("dlg", ""),
             "command": j.get("cmd", [])}
            for j in jobs],
        "ranking": [{k: r.get(k) for k in
                     ("rank", "ligand", "best", "mean", "sd", "sem",
                      "ci_lo", "ci_hi", "cv", "n_ok", "mw",
                      "heavy_atoms", "le", "le_mean", "hit",
                      "ki_best", "ki_mean", "rmsd_input",
                      "rep_rmsd_mean", "rep_rmsd_max",
                      "n_hbonds", "n_hydrophobic", "n_salt", "n_pipi",
                      "n_total", "key_residues")} for r in rows],
        "citations": dict(
            [("_".join(label.lower().replace("/", " ").split())
              .replace("(", "").replace(")", ""), citation)
             for label, citation in ALL_CITATIONS]),
    }
    with open(str(path), "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False, default=str)
    return str(path)


def write_commands_file(out_dir, jobs, engine="vina"):
    name = "vina_commands.txt" if engine != "gpu" else "gpu_commands.txt"
    path = Path(out_dir) / name
    with open(str(path), "w", encoding="utf-8") as fh:
        for job in jobs:
            cmd = job.get("cmd")
            if cmd:
                fh.write("# %s rep%d\n%s\n\n"
                         % (job["stem"], job["rep"], fmt_cmd(cmd)))
    return str(path)


# ============================================================================
# Protein-ligand interaction analysis (100% Python, no external tools)
# ============================================================================
# A small internal module that parses the receptor and ligand PDBQT atoms
# (chain, residue name/number, atom name, AutoDock type, partial charge and
# coordinates), builds a spatial index, infers bonds and aromatic rings, and
# classifies the receptor-ligand contacts by distance:
#
#   - Hydrogen bonds        donor/acceptor AutoDock types, D...A <= 3.5 A
#                           (H...A <= 2.6 A and D-H...A angle >= 120 deg
#                           checked when the donor's polar hydrogen is
#                           present in the PDBQT - PLIP-style criterion;
#                           heavy-atom approximation when it is not)
#   - Hydrophobic contacts  C/A-type atoms, C...C <= 4.0 A, one contact per
#                           ligand atom / residue pair
#   - Salt bridges          charged protein groups (ASP/GLU carboxylates,
#                           LYS/ARG/HIS side-chain nitrogens) vs ligand
#                           N/O/S atoms with |partial charge| >= 0.45,
#                           <= 4.0 A (formal charges are approximated from
#                           the AutoDock partial charges)
#   - Pi-Pi stacking        aromatic rings (centroid <= 5.5 A, ring normals
#                           within 30 degrees - stacked geometry)
#   - Pi-cation             aromatic ring centroid vs charged N within
#                           6.0 A (both directions)
#   - Halogen bonds         ligand Cl/Br/I vs receptor O/N/S <= 4.0 A
#
# The criteria follow the conventions used by LIGPLOT/PLIP-style analyses.
# The D-H bond needed for the H-bond angle is inferred geometrically (each
# polar hydrogen is attached to its nearest heavy atom, X-H <= 1.35 A), so
# D-H...A angles ARE computed whenever explicit hydrogens are present.
# Every cutoff lives in INTERACTION_CRITERIA below and is cited in the
# reports, so a reviewer can audit the classification.

INTERACTION_TYPES = ["H-bond", "Hydrophobic", "Salt bridge", "Pi-Pi",
                     "Pi-cation", "Halogen bond"]

# Literature-style interaction colors (hex, no '#'): H-bonds green,
# hydrophobic orange, salt bridges blue, pi-pi purple, pi-cation teal,
# halogen violet. Used consistently in SVG, XLSX and PNG charts.
INTERACTION_COLORS = {
    "H-bond": "217346",
    "Hydrophobic": "E97132",
    "Salt bridge": "2E75B6",
    "Pi-Pi": "7B50A0",
    "Pi-cation": "008B8B",
    "Halogen bond": "7030A0",
}

INTERACTION_CRITERIA = {
    "hbond_da_max": 3.5,      # donor...acceptor heavy-atom distance (A)
    "hbond_ha_max": 2.6,      # H...acceptor distance when H is known (A)
    "hbond_dha_min": 120.0,   # D-H...A angle when H is known (deg, PLIP)
    "hydrophobic_max": 4.0,   # carbon...carbon contact (A)
    "salt_bridge_max": 4.0,   # charged group...charged group (A)
    "pi_pi_centroid_max": 5.5,    # ring centroid...centroid (A)
    "pi_pi_angle_max": 30.0,   # angle between ring plane normals (deg)
    "pi_cation_max": 6.0,      # ring centroid...cation (A)
    "halogen_max": 4.0,        # X...acceptor heavy-atom distance (A)
    "halogen_angle_min": 120.0,  # C-X...A sigma-hole angle (deg, PLIP)
    "min_ligand_charge": 0.45,  # |Gasteiger charge| for a "charged" atom
}

ACCEPTOR_TYPES = {"OA", "NA", "SA", "OS", "NS"}
# Non-acceptor AutoDock variants donate even without an explicit
# hydrogen; acceptor-typed atoms donate too when they carry a polar
# hydrogen (AD4 types a hydroxyl oxygen OA, yet it donates via its HD)
DONOR_TYPES = {"N", "O", "S"}
HYDROPHOBIC_TYPES = {"A", "C"}
HALOGEN_LIG_TYPES = {"CL", "CL2", "BR", "BR2", "I"}
HALOGEN_REC_TYPES = {"O", "N", "S", "OA", "NA", "SA", "OS", "NS"}

# Charged amino-acid side-chain atoms (salt bridges / pi-cations)
CATION_RES_ATOMS = {
    "LYS": {"NZ"},
    "ARG": {"NE", "NH1", "NH2"},
    "HIS": {"ND1", "NE2"},      # approximate: protonation state is unknown
}
ANION_RES_ATOMS = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}

# Aromatic side-chain rings by residue name and atom names
RESIDUE_RING_ATOMS = {
    "PHE": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "TYR": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "TRP": (("CG", "CD1", "NE1", "CE2", "CD2"),
            ("CD2", "CE2", "CE3", "CZ3", "CH2", "CZ2")),
    "HIS": (("CG", "ND1", "CD2", "CE1", "NE2"),),
}

# AutoDock type -> chemical element (for PDB export and drawing)
_TYPE_TO_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N",
    "O": "O", "OA": "O", "OS": "O", "S": "S", "SA": "S",
    "H": "H", "HD": "H", "HS": "H", "D": "H",
    "F": "F", "CL": "Cl", "CL2": "Cl", "BR": "Br", "BR2": "Br",
    "I": "I", "P": "P", "SE": "Se", "SI": "Si", "MN": "Mn",
    "MG": "Mg", "ZN": "Zn", "CA": "Ca", "FE": "Fe", "CU": "Cu",
    "NI": "Ni", "CD": "Cd", "E": "C",
}

_PDB_ELEMENT_NAME = {"C": "#B8B8B8", "N": "#2E75B6", "O": "#E74C3C",
                     "S": "#E6C229", "F": "#2ECC71", "Cl": "#2ECC71",
                     "Br": "#2ECC71", "I": "#2ECC71", "P": "#E97132",
                     "H": "#DDDDDD"}


def _element_of(atype):
    return _TYPE_TO_ELEMENT.get((atype or "").upper(), "C")


def parse_pdbqt_atoms(path):
    """
    Parse ATOM/HETATM records of a PDBQT file into atom dicts.

    Each atom carries every variable needed by the interaction analysis:
    record, serial, atom name, residue name, chain, residue number,
    insertion code, (x, y, z), AutoDock type, partial charge, element,
    and the raw source line (for PDB export).
    """
    atoms = []
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                if not raw.startswith(("ATOM", "HETATM")):
                    continue
                line = raw.rstrip("\n")
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                try:
                    resnum = int(line[22:26])
                except ValueError:
                    try:
                        resnum = int(line[22:26].strip() or 0)
                    except ValueError:
                        resnum = 0
                if len(line) > 77 and line[77:].strip():
                    tail = line[77:].split()
                    atype = tail[0].upper() if tail else ""
                    try:
                        charge = float(tail[1]) if len(tail) > 1 else 0.0
                    except ValueError:
                        charge = 0.0
                else:
                    tokens = line.split()
                    atype = tokens[-1].upper() if tokens else ""
                    charge = 0.0
                if abs(charge) < 1e-9 and len(line) > 76:
                    # standard PDBQT layout: partial charge in columns
                    # 71-76 (Meeko, MGLTools, Open Babel all write it
                    # there, right before the atom type)
                    try:
                        q = float(line[70:76])
                        if -4.0 < q < 4.0:
                            charge = q
                    except ValueError:
                        pass
                atoms.append({
                    "record": line[:6].strip(),
                    "serial": line[6:11].strip() or str(len(atoms) + 1),
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21:22].strip(),
                    "resnum": resnum,
                    "icode": line[26:27].strip(),
                    "xyz": (x, y, z),
                    "type": atype,
                    "charge": charge,
                    "element": _element_of(atype),
                    "raw": line,
                    "hydrogens": [],      # filled by _attach_polar_hydrogens
                })
    except OSError:
        return []
    return atoms


def pdbqt_model_atoms(path):
    """
    Per-model (ligand_atoms, flex_atoms) lists of a multi-model PDBQT.

    Flexible-residue side chains (BEGIN_RES ... END_RES blocks) are kept
    apart: they are receptor atoms that moved during docking, not ligand
    atoms. A trailing flex block (outside any MODEL) is attached to the
    last model when present.

    All MODEL entries are kept, even atom-less ones, so model indices
    always match the poses (Vina's pose order); empty blocks are skipped
    by the callers, which warn when a pose cannot be read.
    """
    models = []
    current_lig = None
    current_flex = None
    in_flex = False
    skipped = 0

    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.rstrip("\n")
                if line.startswith("MODEL"):
                    current_lig, current_flex = [], []
                    in_flex = False
                    models.append((current_lig, current_flex))
                    continue
                if line.startswith("ENDMDL"):
                    current_lig = current_flex = None
                    in_flex = False
                    continue
                if line.startswith("BEGIN_RES"):
                    in_flex = True
                    continue
                if line.startswith("END_RES"):
                    in_flex = False
                    continue
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                atom = parse_pdbqt_line_atom(line)
                if atom is None:
                    skipped += 1
                    continue
                if current_lig is None and current_flex is None:
                    if models and in_flex:
                        current_lig, current_flex = models[-1]
                    else:
                        current_lig, current_flex = [], []
                        models.append((current_lig, current_flex))
                if in_flex:
                    current_flex.append(atom)
                else:
                    current_lig.append(atom)
    except OSError:
        return []
    if skipped:
        warn("%d unparseable atom line(s) skipped while reading %s"
             % (skipped, Path(path).name))
    return models


def parse_pdbqt_line_atom(line):
    """Parse one ATOM/HETATM line (see parse_pdbqt_atoms for the fields)."""
    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except ValueError:
        return None
    try:
        resnum = int(line[22:26])
    except ValueError:
        try:
            resnum = int(line[22:26].strip() or 0)
        except ValueError:
            resnum = 0
    if len(line) > 77 and line[77:].strip():
        tail = line[77:].split()
        atype = tail[0].upper() if tail else ""
        try:
            charge = float(tail[1]) if len(tail) > 1 else 0.0
        except ValueError:
            charge = 0.0
    else:
        tokens = line.split()
        atype = tokens[-1].upper() if tokens else ""
        charge = 0.0
    if abs(charge) < 1e-9 and len(line) > 76:
        # standard PDBQT layout: partial charge in columns 71-76
        try:
            q = float(line[70:76])
            if -4.0 < q < 4.0:
                charge = q
        except ValueError:
            pass
    return {
        "record": line[:6].strip(),
        "serial": line[6:11].strip() or "0",
        "name": line[12:16].strip(),
        "resname": line[17:20].strip(),
        "chain": line[21:22].strip(),
        "resnum": resnum,
        "icode": line[26:27].strip(),
        "xyz": (x, y, z),
        "type": atype,
        "charge": charge,
        "element": _element_of(atype),
        "raw": line,
        "hydrogens": [],
    }


class SpatialGrid(object):
    """
    Uniform-bucket spatial index for atom lookups (pure Python).

    Atoms are bucketed into cubic cells; queries return the candidate
    atoms in every cell that overlaps the query sphere, so the caller
    only measures real distances for a handful of neighbors.
    """

    def __init__(self, atoms, cell=6.0):
        self.cell = float(cell)
        self.buckets = {}
        for i, atom in enumerate(atoms):
            key = self._key(atom["xyz"])
            self.buckets.setdefault(key, []).append(i)
        self.atoms = atoms

    def _key(self, xyz):
        inv = 1.0 / self.cell
        return (int(math.floor(xyz[0] * inv)),
                int(math.floor(xyz[1] * inv)),
                int(math.floor(xyz[2] * inv)))

    def nearby(self, xyz, radius):
        """Indices of atoms within the axis-aligned box |dx|<=radius."""
        out = []
        span = int(math.ceil(radius / self.cell))
        kx, ky, kz = self._key(xyz)
        for i in range(kx - span, kx + span + 1):
            for j in range(ky - span, ky + span + 1):
                for k in range(kz - span, kz + span + 1):
                    out.extend(self.buckets.get((i, j, k), ()))
        return out


def _dist3(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 +
                     (a[2] - b[2]) ** 2)


def _attach_polar_hydrogens(atoms):
    """
    Map every polar hydrogen (H/HD/HS/D) to its nearest heavy atom.

    The parent heavy atom gets the hydrogen coordinates in
    atom["hydrogens"] (list of xyz tuples); donors are then defined as
    heavy atoms with at least one attached hydrogen.
    """
    hydrogens = [a for a in atoms if a["type"] in ("H", "HD", "HS", "D")]
    if not hydrogens:
        return
    heavy = [a for a in atoms if a["type"] not in
             ("H", "HD", "HS", "D", "E")]
    if not heavy:
        return
    grid = SpatialGrid(heavy, cell=3.0)
    for h in hydrogens:
        best, best_d = None, 1.35
        for idx in grid.nearby(h["xyz"], 1.35):
            d = _dist3(h["xyz"], heavy[idx]["xyz"])
            if d <= best_d:
                best, best_d = heavy[idx], d
        if best is not None:
            best["hydrogens"].append(h["xyz"])


_COVALENT_RADII = {       # Angstrom (Cordero et al. 2008), PDBQT set
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20,
    "Br": 1.20, "I": 1.39, "Na": 1.66, "Mg": 1.41, "K": 2.03,
    "Ca": 1.76, "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24,
    "Cu": 1.32, "Zn": 1.22, "Cd": 1.44,
}
_BOND_GUARD_WARNED = False


def _bond_cutoff(e1, e2):
    """
    Bonded-if-closer distance for an element pair: sum of covalent
    radii + 0.4 A slack (C-C 1.92, C-I 2.55, Zn-N 2.33), clamped to
    [1.20, 2.70]; unknown elements keep the classic 1.95 A cut.
    """
    r1 = _COVALENT_RADII.get(e1)
    r2 = _COVALENT_RADII.get(e2)
    if r1 is None or r2 is None:
        return 1.95
    return max(1.20, min(2.70, r1 + r2 + 0.40))


def infer_bonds(atoms):
    """
    Ligand bond list (index pairs) from interatomic distances.

    The cutoff is the sum of the two covalent radii + ~0.4 A of
    slack, which separates bonded pairs from any receptor contact
    (H-bonds and vdW contacts start at ~2.5 A) and also catches long
    C-I / metal-ligand bonds. Used only for 2D depiction and ring
    detection on the (small) ligand.
    """
    global _BOND_GUARD_WARNED
    heavy = [i for i, a in enumerate(atoms)
             if a["type"] not in ("H", "HD", "HS", "D", "E")]
    if len(heavy) > 400:            # sanity guard (ligands are small)
        if not _BOND_GUARD_WARNED:
            _BOND_GUARD_WARNED = True
            warn("bond/ring perception disabled for ligands with more "
                 "than 400 heavy atoms (their diagrams show unbonded "
                 "atoms and no rings)")
        return []
    bonds = []
    for ii, i in enumerate(heavy):
        ei = atoms[i]["element"]
        for j in heavy[ii + 1:]:
            cut = _bond_cutoff(ei, atoms[j]["element"])
            d = _dist3(atoms[i]["xyz"], atoms[j]["xyz"])
            if d <= cut:
                bonds.append((i, j))
    return bonds


_AROMATIC_RING_TYPES = {"A", "C", "N", "NA", "NS", "OA", "SA"}


def find_ligand_rings(atoms, bonds):
    """
    Aromatic 5-/6-membered rings of the ligand.

    AutoDock types aromatic carbons as "A", so a ring with >= 3 A-type
    atoms and only C/N/O/S ring partners is taken as aromatic (covers
    benzene, pyridine, pyrrole, furan, indole ...). Returns a list of
    dicts with the atom indices, the centroid and the plane normal.
    """
    if not bonds:
        return []
    adj = {}
    for i, j in bonds:
        adj.setdefault(i, set()).add(j)
        adj.setdefault(j, set()).add(i)
    nodes = sorted(adj)
    raw_rings = set()

    def _walk(start, current, path, visited):
        if len(path) > 6:
            return
        for nxt in adj[current]:
            if nxt == start and len(path) >= 5:
                raw_rings.add(frozenset(path))
            elif nxt not in visited and nxt > start:
                _walk(start, nxt, path + [nxt], visited | {nxt})

    for start in nodes:
        _walk(start, start, [start], {start})

    rings = []
    for ring in raw_rings:
        idx = sorted(ring)
        if len(idx) not in (5, 6):
            continue
        types = {atoms[i]["type"] for i in idx}
        if not types <= _AROMATIC_RING_TYPES:
            continue
        if sum(1 for i in idx if atoms[i]["type"] == "A") < 3:
            continue
        points = [atoms[i]["xyz"] for i in idx]
        centroid, normal = _ring_plane(points)
        if centroid is not None:
            rings.append({"atoms": idx, "centroid": centroid,
                          "normal": normal})
    return rings


def _ring_plane(points):
    """Centroid and Newell normal of a ring (None when degenerate)."""
    n = len(points)
    if n < 3:
        return None, None
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    nx = ny = nz = 0.0
    for i in range(n):
        p = points[i]
        q = points[(i + 1) % n]
        nx += (p[1] - q[1]) * (p[2] + q[2])
        ny += (p[2] - q[2]) * (p[0] + q[0])
        nz += (p[0] - q[0]) * (p[1] + q[1])
    length = math.sqrt(nx * nx + ny * ny + nz * nz)
    if length < 1e-6:
        return (cx, cy, cz), None
    return (cx, cy, cz), (nx / length, ny / length, nz / length)


def find_receptor_rings(rec_atoms):
    """Aromatic side-chain rings of the receptor (PHE/TYR/TRP/HIS)."""
    rings = []
    by_res = {}
    for i, atom in enumerate(rec_atoms):
        key = (atom["chain"], atom["resnum"], atom["icode"],
               atom["resname"])
        by_res.setdefault(key, {})[atom["name"]] = i
    for (chain, resnum, icode, resname), names in by_res.items():
        # HID/HIE/HIP variants share the HIS side-chain ring
        ring_key = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS"}.get(
            resname, resname)
        for ring_names in RESIDUE_RING_ATOMS.get(ring_key, ()):
            if all(nm in names for nm in ring_names):
                idx = [names[nm] for nm in ring_names]
                points = [rec_atoms[i]["xyz"] for i in idx]
                centroid, normal = _ring_plane(points)
                if centroid is not None:
                    rings.append({"atoms": idx, "centroid": centroid,
                                  "normal": normal,
                                  "resname": resname, "chain": chain,
                                  "resnum": resnum})
    return rings


def _residue_label(atom):
    chain = atom["chain"] or "-"
    return "%s %s:%d" % (atom["resname"] or "UNK", chain, atom["resnum"])


def _normal_angle(n1, n2):
    """Angle (degrees) between ring plane normals (sign-independent)."""
    if n1 is None or n2 is None:
        return 0.0
    dot = abs(n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2])
    dot = max(-1.0, min(1.0, dot))
    return math.degrees(math.acos(dot))


def analyze_complex(lig_atoms, lig_bonds, lig_rings, rec_atoms, rec_grid,
                    rec_rings):
    """
    Classify all receptor-ligand contacts of one pose.

    Returns a dict with:
      "rows"    - one dict per interaction: chain, resname, resnum,
                  rec_atom, lig_atom, type, distance
      "counts"  - interactions per type (hydrophobic counted once per
                  ligand atom / residue pair)
      "residue_rows" - rows grouped by residue label (for key residues)
    """
    crit = INTERACTION_CRITERIA
    rows = []
    hyd_seen = {}          # (ligand atom idx, residue label) -> best row
    lig_heavy = [i for i, a in enumerate(lig_atoms)
                 if a["type"] not in ("H", "HD", "HS", "D", "E")]
    pair_cut = max(crit["hbond_da_max"], crit["hydrophobic_max"],
                   crit["salt_bridge_max"], crit["halogen_max"])
    # ligand atom index -> bonded partner atoms (halogen sigma-hole)
    lig_bond_map = {}
    for a_i, b_i in (lig_bonds or []):
        lig_bond_map.setdefault(a_i, []).append(lig_atoms[b_i])
        lig_bond_map.setdefault(b_i, []).append(lig_atoms[a_i])

    for i in lig_heavy:
        la = lig_atoms[i]
        for j in rec_grid.nearby(la["xyz"], pair_cut):
            ra = rec_atoms[j]
            d = _dist3(la["xyz"], ra["xyz"])
            if d > pair_cut:
                continue
            pair_types, hb_angle = _classify_pair(la, ra, d, crit,
                                                  lig_bond_map.get(i))
            for itype in pair_types:
                row = {
                    "chain": ra["chain"], "resname": ra["resname"],
                    "resnum": ra["resnum"], "rec_atom": ra["name"],
                    "lig_atom": la["name"], "type": itype,
                    "distance": round(d, 2),
                    "angle": hb_angle if itype == "H-bond" else None,
                }
                if itype == "Hydrophobic":
                    key = (i, _residue_label(ra))
                    if key not in hyd_seen or \
                            d < hyd_seen[key]["distance"]:
                        hyd_seen[key] = row
                else:
                    rows.append(row)

    rows.extend(hyd_seen.values())

    # ---- pi-pi stacking and pi-cation -------------------------------------
    if lig_rings and rec_rings:
        for lring in lig_rings:
            for rring in rec_rings:
                cd = _dist3(lring["centroid"], rring["centroid"])
                if cd > crit["pi_pi_centroid_max"]:
                    continue
                if _normal_angle(lring["normal"], rring["normal"]) > \
                        crit["pi_pi_angle_max"]:
                    continue          # only stacked (parallel) geometry
                rows.append({
                    "chain": rring["chain"], "resname": rring["resname"],
                    "resnum": rring["resnum"], "rec_atom": "RING",
                    "lig_atom": "RING", "type": "Pi-Pi",
                    "distance": round(cd, 2),
                })

    if lig_rings:
        for lring in lig_rings:
            for j in rec_grid.nearby(lring["centroid"],
                                     crit["pi_cation_max"]):
                ra = rec_atoms[j]
                if ra["resname"] not in CATION_RES_ATOMS or \
                        ra["name"] not in CATION_RES_ATOMS[ra["resname"]]:
                    continue
                d = _dist3(lring["centroid"], ra["xyz"])
                if d <= crit["pi_cation_max"]:
                    rows.append({
                        "chain": ra["chain"], "resname": ra["resname"],
                        "resnum": ra["resnum"], "rec_atom": ra["name"],
                        "lig_atom": "RING", "type": "Pi-cation",
                        "distance": round(d, 2),
                    })
    if rec_rings:
        for rring in rec_rings:
            for la in lig_atoms:
                if la["element"] != "N" or \
                        la["charge"] < crit["min_ligand_charge"]:
                    continue
                d = _dist3(rring["centroid"], la["xyz"])
                if d <= crit["pi_cation_max"]:
                    rows.append({
                        "chain": rring["chain"], "resname": rring["resname"],
                        "resnum": rring["resnum"], "rec_atom": "RING",
                        "lig_atom": la["name"], "type": "Pi-cation",
                        "distance": round(d, 2),
                    })

    rows.sort(key=lambda r: (r["type"], r["chain"], r["resnum"],
                             r["distance"]))

    counts = {t: 0 for t in INTERACTION_TYPES}
    residue_rows = {}
    for row in rows:
        residue_rows.setdefault(
            _residue_label_row(row), []).append(row)
    for row in rows:
        counts[row["type"]] = counts.get(row["type"], 0) + 1
    return {"rows": rows, "counts": counts,
            "residue_rows": residue_rows,
            "total": sum(counts.values())}


def _residue_label_row(row):
    chain = row["chain"] or "-"
    return "%s %s:%d" % (row["resname"] or "UNK", chain, row["resnum"])


def _classify_pair(la, ra, d, crit, lig_bonded=None):
    """
    Interaction types (and H-bond angle) for one ligand/receptor atom
    pair: returns (types, angle).

    A charged hydrogen bond is reported BOTH as an H-bond and as a salt
    bridge (the convention used by PLIP-style analyses: the classes are
    not mutually exclusive). "angle" is the D-H...A angle in degrees
    when the pair is an H-bond with an explicit donor hydrogen, None
    otherwise. *lig_bonded* (the atom dicts bonded to the ligand atom)
    refines the halogen-bond geometry.
    """
    types = []
    angle = None
    lt, rt = la["type"], ra["type"]
    # --- hydrogen bond (donor ... acceptor) --------------------------------
    if d <= crit["hbond_da_max"]:
        # donor-ness is carried by the explicit polar hydrogen (an
        # acceptor-typed hydroxyl O donates through its HD), so any
        # atom with an attached hydrogen counts as a donor too
        lig_donates = lt in DONOR_TYPES or bool(la.get("hydrogens"))
        rec_donates = rt in DONOR_TYPES or bool(ra.get("hydrogens"))
        ok, ang = False, None
        if lig_donates and rt in ACCEPTOR_TYPES:
            ok, ang = _hbond_geometry(la, ra, crit)
        if not ok and lt in ACCEPTOR_TYPES and rec_donates:
            ok, ang = _hbond_geometry(ra, la, crit)
        if ok:
            types.append("H-bond")
            angle = ang
    # --- salt bridge (opposite formal charges) ------------------------------
    if d <= crit["salt_bridge_max"]:
        lig_pos = la["element"] == "N" and \
            la["charge"] >= crit["min_ligand_charge"]
        lig_neg = la["element"] in ("O", "S") and \
            la["charge"] <= -crit["min_ligand_charge"]
        rec_neg = ra["resname"] in ANION_RES_ATOMS and \
            ra["name"] in ANION_RES_ATOMS[ra["resname"]]
        rec_pos = ra["resname"] in CATION_RES_ATOMS and \
            ra["name"] in CATION_RES_ATOMS[ra["resname"]]
        if (lig_pos and rec_neg) or (lig_neg and rec_pos):
            types.append("Salt bridge")
    # --- halogen bond --------------------------------------------------------
    if d <= crit["halogen_max"] and lt in HALOGEN_LIG_TYPES and \
            rt in HALOGEN_REC_TYPES:
        # sigma-hole geometry (PLIP-style): the acceptor must lie close
        # to the extension of the C-X bond; when the halogen's bonded
        # partner cannot be resolved the distance-only contact is kept
        best_ang = None
        for p in (lig_bonded or []):
            if p["element"] not in ("C", "N", "S"):
                continue
            cand = _angle_at_vertex(p["xyz"], la["xyz"], ra["xyz"])
            if best_ang is None or cand > best_ang:
                best_ang = cand
        if best_ang is None or \
                best_ang >= crit["halogen_angle_min"]:
            types.append("Halogen bond")
    # --- hydrophobic contact -------------------------------------------------
    if d <= crit["hydrophobic_max"] and lt in HYDROPHOBIC_TYPES and \
            rt in HYDROPHOBIC_TYPES:
        types.append("Hydrophobic")
    return types, angle


def _angle_at_vertex(a, b, c):
    """
    Angle (degrees) at vertex b between the segments b-a and b-c.

    Used for the D-H...A hydrogen-bond angle (vertex = the hydrogen):
    a = donor, b = polar hydrogen, c = acceptor.
    """
    v1 = (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    v2 = (c[0] - b[0], c[1] - b[1], c[2] - b[2])
    n1 = math.sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2])
    n2 = math.sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2])
    if n1 < 1e-9 or n2 < 1e-9:
        return 0.0
    dot = (v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (n1 * n2)
    dot = max(-1.0, min(1.0, dot))
    return math.degrees(math.acos(dot))


def _hbond_geometry(donor, acceptor, crit):
    """
    Refine an H-bond candidate with the donor's polar hydrogens.

    When the donor carries explicit hydrogens (Meeko keeps polar H), the
    H...acceptor distance must be within hbond_ha_max AND the D-H...A
    angle must be at least hbond_dha_min (PLIP-style geometry). Returns
    (ok, angle):
      ok    - True when the pair passes
      angle - D-H...A angle (deg, rounded) of the passing hydrogen with
              the shortest H...A distance; None when no hydrogen is
              available (the classic heavy-atom approximation stands,
              documented as such in the reports)
    """
    if not donor["hydrogens"]:
        return True, None
    best = None              # (H...A distance, angle)
    for h in donor["hydrogens"]:
        ha = _dist3(h, acceptor["xyz"])
        if ha > crit["hbond_ha_max"]:
            continue
        ang = _angle_at_vertex(donor["xyz"], h, acceptor["xyz"])
        if ang < crit["hbond_dha_min"]:
            continue
        if best is None or ha < best[0]:
            best = (ha, ang)
    if best is None:
        return False, None
    return True, round(best[1], 1)


def interaction_summary(res):
    """
    Compact per-pose summary: counts per type, total, key residues.

    Hydrophobic contacts are reported once per ligand atom / residue
    pair (like the sheet rows); the "key residues" list is sorted by
    the number of contacts and formatted "PHE A:52; GLU A:45; ...".
    """
    counts = dict(res["counts"])
    labels = {}
    for label, irows in res["residue_rows"].items():
        labels[label] = len(irows)
    ordered = sorted(labels.items(), key=lambda kv: (-kv[1], kv[0]))
    key_residues = "; ".join(label for label, _n in ordered[:15])
    if len(ordered) > 15:
        key_residues += "; ..."
    total = sum(counts.values())
    return {"counts": counts, "total": total,
            "key_residues": key_residues}


def best_pose_of_job(job):
    """(energy, pose_index) of the best (lowest-energy) pose of a job."""
    poses = job.get("poses") or []
    if not poses:
        return None, None
    idx = min(range(len(poses)), key=lambda i: poses[i][0])
    return poses[idx][0], idx


def run_interaction_analysis(s, jobs, rows, out_dir, max_poses=5000):
    """
    Analyze every docked pose against the receptor.

    Returns a dict consumed by the report writers, the complex exporter
    and the LigPlot generator:
      rows               - flat interaction list (all analyzed poses)
      per_pose           - {(ligand, rep, pose_1based): analysis dict}
      per_ligand_best    - {ligand: summary of its global-best pose}
      per_ligand_global  - {ligand: consensus residue/type profile of
                            its replicates (drives the LigPlot SVGs)}
      persistence        - {ligand: {residue label: % of replicates}}
      matrix             - {residue: per-ligand interaction counts}
      residue_order      - residue labels sorted by total (hotspots first)
      replicate_stats    - per-type mean/SD across replicates (library)
      n_replicates       - replicates with poses (for the % frequency)
    """
    receptor_path = s.get("receptor") or ""
    if not receptor_path or not Path(receptor_path).is_file():
        warn("Interaction analysis skipped: a receptor PDBQT is required "
             "to map the poses onto residues.")
        return None
    rec_atoms = parse_pdbqt_atoms(receptor_path)
    static_flex_atoms = []
    if s.get("flex") and Path(s["flex"]).is_file():
        static_flex_atoms = parse_pdbqt_atoms(s["flex"])
    # keys of the flexible side chains as they sit in the INPUT flex
    # file: when a pose carries its own (docked) BEGIN_RES copy, the
    # static atoms are replaced, never duplicated
    static_flex_keys = {(a["chain"], a["resnum"], a["icode"],
                        a["resname"], a["name"])
                        for a in static_flex_atoms}
    rec_atoms.extend(static_flex_atoms)
    if not rec_atoms:
        warn("Interaction analysis skipped: the receptor has no atoms.")
        return None
    _attach_polar_hydrogens(rec_atoms)
    rec_rings = find_receptor_rings(rec_atoms)
    rec_grid = SpatialGrid(rec_atoms, cell=6.0)

    # ---- duplicate (ligand, replicate) guard ------------------------------
    # regenerated reports and batch folders may list the same ligand and
    # replicate twice (e.g. a root-level ligand_out.pdbqt next to a rep1/
    # copy of it): analyzing both would mix one file's energies with
    # another file's poses, so only the first occurrence is used
    seen_sr = {}
    uniq_jobs = []
    for job in jobs:
        key = (job.get("stem"), job.get("rep"))
        if key in seen_sr:
            warn("duplicate job for %s (replicate %s) ignored: %s "
                 "(using %s)" % (job.get("stem"), job.get("rep"),
                                 job.get("out"), seen_sr[key]))
            continue
        seen_sr[key] = job.get("out")
        uniq_jobs.append(job)
    jobs = uniq_jobs

    total_poses = sum(len(j.get("poses") or []) for j in jobs)
    analyze_all = total_poses <= max_poses
    if not analyze_all:
        warn("%d poses found: analyzing only the best pose of each "
             "replicate (raise the manager's max_poses limit to cover "
             "every pose)." % total_poses)

    per_pose = {}
    skipped_poses = 0
    for job in sorted(jobs, key=lambda j: (j["stem"], j["rep"])):
        poses = job.get("poses") or []
        out_path = job.get("out") or ""
        if not poses or not out_path:
            continue
        models = pdbqt_model_atoms(out_path)
        best_e, best_idx = best_pose_of_job(job)
        wanted = range(len(poses)) if analyze_all else [best_idx]
        for k in wanted:
            if k >= len(models):
                skipped_poses += 1
                continue
            lig_atoms, flex_atoms = models[k]
            if not lig_atoms:
                skipped_poses += 1
                continue
            _attach_polar_hydrogens(lig_atoms)
            if flex_atoms:
                _attach_polar_hydrogens(flex_atoms)
                # the docked side chains REPLACE their static copies:
                # keeping both would report ghost interactions at the
                # input positions (and double-count every contact)
                local_atoms = [a for a in rec_atoms
                               if (a["chain"], a["resnum"], a["icode"],
                                   a["resname"], a["name"])
                               not in static_flex_keys]
                local_atoms = local_atoms + flex_atoms
                local_rings = find_receptor_rings(local_atoms)
                local_grid = SpatialGrid(local_atoms, cell=6.0)
            else:
                local_atoms, local_rings, local_grid = \
                    rec_atoms, rec_rings, rec_grid
            bonds = infer_bonds(lig_atoms)
            lig_rings = find_ligand_rings(lig_atoms, bonds)
            res = analyze_complex(lig_atoms, bonds, lig_rings,
                                  local_atoms, local_grid, local_rings)
            per_pose[(job["stem"], job["rep"], k + 1)] = res
    if skipped_poses:
        warn("%d pose(s) could not be read for the interaction analysis "
             "(missing or empty MODEL blocks in the output files)."
             % skipped_poses)

    if not per_pose:
        warn("Interaction analysis skipped: no pose file could be read.")
        return None

    # ---- per-ligand best pose (the same pose used for complexes) ----------
    # one candidate per job (its best pose); when the global-best pose
    # could not be read (truncated/empty MODEL block) the best READABLE
    # candidate is used, so a single unreadable file never erases the
    # ligand from the interaction reports, matrix and diagrams
    cand = {}             # ligand -> [(energy, rep, pose_1based, out)]
    for job in jobs:
        poses = job.get("poses") or []
        if not poses or not job.get("out"):
            continue
        best_e, best_idx = best_pose_of_job(job)
        cand.setdefault(job["stem"], []).append(
            (best_e, job["rep"], best_idx + 1, job["out"]))

    per_ligand_best = {}
    ligand_order = [r["ligand"] for r in rows] if rows else \
        sorted(cand)
    for stem in ligand_order:
        cands = cand.get(stem)
        if not cands:
            continue
        cands.sort(key=lambda c: c[0])
        energy = rep = pose = out_path = None
        res = None
        for energy, rep, pose, out_path in cands:
            res = per_pose.get((stem, rep, pose))
            if res is not None:
                break
            res = None
        if res is None:
            warn("%s: no pose of any replicate could be read; the ligand "
                 "is left out of the interaction reports." % stem)
            continue
        if rep != cands[0][1] or pose != cands[0][2]:
            warn("%s: the global-best pose (replicate %s, %.2f kcal/mol) "
                 "could not be read; using the best readable pose "
                 "(replicate %s, %.2f kcal/mol)."
                 % (stem, cands[0][1], cands[0][0], rep, energy))
        summary = interaction_summary(res)
        summary.update({"best_rep": rep, "best_pose": pose,
                        "best_out": out_path, "best_energy": energy})
        per_ligand_best[stem] = summary

    # ---- per-replicate best poses (persistence + library statistics) ----
    rep_best = {}         # (ligand, rep) -> (pose_1based, res)
    reps_with_data = set()
    for job in jobs:
        poses = job.get("poses") or []
        if not poses:
            continue
        _e, best_idx = best_pose_of_job(job)
        res = per_pose.get((job["stem"], job["rep"], best_idx + 1))
        if res is not None:
            rep_best[(job["stem"], job["rep"])] = (best_idx + 1, res)
            reps_with_data.add(job["rep"])
    n_reps = len(reps_with_data) or 1

    persistence = {}
    for stem in per_ligand_best:
        per_res = {}
        for (lg, rep) in rep_best:
            if lg != stem:
                continue
            _pose, res = rep_best[(lg, rep)]
            for label in res["residue_rows"]:
                per_res[label] = per_res.get(label, 0) + 1
        # frequency % = replicates where the residue appears /
        # N replicates x 100 - the DENOMINATOR is the global replicate
        # count (replicates where this ligand failed to dock simply
        # don't show the interaction), exactly as printed in the legend
        persistence[stem] = {label: round(100.0 * hits / n_reps, 1)
                             for label, hits in per_res.items()}

    # ---- per-ligand GLOBAL profile (consensus of the replicate best
    # poses) - the "global from the repetitions of each ligand" the
    # LigPlot diagrams are drawn from -------------------------------
    per_ligand_global = {}
    for stem in per_ligand_best:
        pose_results = [(rep, rep_best[(lg, rep)][1])
                         for (lg, rep) in sorted(rep_best) if lg == stem]
        per_ligand_global[stem] = _aggregate_interaction_profile(
            pose_results, n_reps)

    # ---- residue x ligand matrix (global best pose of each ligand) -------
    matrix = {}
    for stem, summary in per_ligand_best.items():
        res = per_pose.get((stem, summary["best_rep"],
                            summary["best_pose"]))
        if res is None:
            continue
        for label, irows in res["residue_rows"].items():
            cell = matrix.setdefault(
                label, {"ligands": {}, "resname": irows[0]["resname"],
                        "chain": irows[0]["chain"],
                        "resnum": irows[0]["resnum"]})
            cell["ligands"][stem] = len(irows)
    for label, cell in matrix.items():
        cell["total"] = sum(cell["ligands"].values())
        cell["n_ligands"] = len(cell["ligands"])
    residue_order = sorted(matrix, key=lambda lb: (-matrix[lb]["total"],
                                                   lb))

    # ---- library-level replicate statistics (mean +/- SD per type) -------
    # Each replicate's total is normalized by the number of ligands
    # that actually produced poses in THAT replicate, so replicates
    # with more docking failures don't drag the mean down as if the
    # interactions had vanished.
    per_rep_counts = {}
    for (stem, rep), (_pose, res) in rep_best.items():
        bucket = per_rep_counts.setdefault(
            rep, {t: 0 for t in INTERACTION_TYPES})
        bucket["_n"] = bucket.get("_n", 0) + 1
        for t, n in res["counts"].items():
            bucket[t] = bucket.get(t, 0) + n
    replicate_stats = {}
    for t in INTERACTION_TYPES:
        values = [per_rep_counts[rep][t] / per_rep_counts[rep]["_n"]
                  for rep in sorted(per_rep_counts)]
        stats = replicate_stats_compute(values)
        replicate_stats[t] = {
            "mean": stats["mean"], "sd": stats["sd"],
            "per_rep": {rep: per_rep_counts[rep][t]
                        for rep in sorted(per_rep_counts)},
        }

    flat_rows = []
    for (stem, rep, pose), res in per_pose.items():
        for row in res["rows"]:
            flat_rows.append({
                "Ligand": stem, "Replicate": rep, "Pose": pose,
                "Chain": row["chain"], "Residue": row["resname"],
                "ResNum": row["resnum"], "Rec_Atom": row["rec_atom"],
                "Lig_Atom": row["lig_atom"], "Type": row["type"],
                "Distance_A": row["distance"],
                "Angle_deg": row.get("angle"),
            })
    flat_rows.sort(key=lambda r: (r["Ligand"], r["Replicate"], r["Pose"],
                                  INTERACTION_TYPES.index(r["Type"])
                                  if r["Type"] in INTERACTION_TYPES else 99,
                                  r["Chain"], r["ResNum"],
                                  r["Distance_A"]))

    return {
        "receptor": receptor_path,
        "rows": flat_rows,
        "per_pose": per_pose,
        "per_ligand_best": per_ligand_best,
        "per_ligand_global": per_ligand_global,
        "persistence": persistence,
        "matrix": matrix,
        "residue_order": residue_order,
        "replicate_stats": replicate_stats,
        "n_replicates": n_reps,
        "ligand_order": [lg for lg in ligand_order
                         if lg in per_ligand_best],
        "types": list(INTERACTION_TYPES),
    }


def replicate_stats_compute(values):
    """Mean/SD of a small numeric list (None-safe)."""
    if not values:
        return {"mean": None, "sd": None}
    mean = statistics.mean(values)
    sd = statistics.stdev(values) if len(values) >= 2 else 0.0
    return {"mean": round(mean, 3), "sd": round(sd, 3)}


def _aggregate_interaction_profile(pose_results, n_reps):
    """
    Consensus residue/type interaction profile across several pose
    analyses - the "global" derived from a ligand's repetitions.

    pose_results: iterable of (replicate_id, analysis_dict) pairs, one
    per replicate (normally each replicate's best pose).

    For every (residue, interaction type) pair, only the MINIMUM-distance
    row of each replicate is aggregated (one contact per replicate), so
    the mean distances are not weighted by how many atom pairs formed
    the same contact in a single pose. Returns:

      {label: {"resname", "chain", "resnum", "pct", "types": {
          type: {"reps", "mean_dist", "best_dist", "mean_angle",
                 "lig_atom"}}}}

    where pct = replicates where the residue appears (any type) /
    n_reps x 100 - the same frequency the reports print.
    """
    agg = {}
    label_reps = {}
    for rep_idx, res in pose_results:
        if not res:
            continue
        best_by_lt = {}
        for row in res["rows"]:
            key = (_residue_label_row(row), row["type"])
            d = row["distance"] if row["distance"] is not None else 99.0
            cur = best_by_lt.get(key)
            if cur is None or d < (cur["distance"]
                                   if cur["distance"] is not None
                                   else 99.0):
                best_by_lt[key] = row
        for row in res["rows"]:
            label_reps.setdefault(_residue_label_row(row),
                                  set()).add(rep_idx)
        for (label, itype), row in best_by_lt.items():
            a = agg.setdefault(label, {
                "resname": row["resname"] or "UNK", "chain": row["chain"],
                "resnum": row["resnum"], "types": {}})
            t = a["types"].setdefault(itype, {
                "reps": 0, "dist_sum": 0.0, "dist_n": 0,
                "best_dist": None, "ang_sum": 0.0, "ang_n": 0,
                "lig_atom": row["lig_atom"]})
            d = row["distance"] if row["distance"] is not None else 0.0
            t["reps"] += 1
            t["dist_sum"] += d
            t["dist_n"] += 1
            if t["best_dist"] is None or d < t["best_dist"]:
                t["best_dist"] = d
                t["lig_atom"] = row["lig_atom"]
            if row.get("angle") is not None:
                t["ang_sum"] += row["angle"]
                t["ang_n"] += 1
    n = n_reps if n_reps else 1
    for label, a in agg.items():
        reps_here = label_reps.get(label) or ()
        a["pct"] = round(100.0 * len(reps_here) / n, 1)
        for t in a["types"].values():
            t["mean_dist"] = (round(t["dist_sum"] / t["dist_n"], 2)
                               if t["dist_n"] else None)
            t["mean_angle"] = (round(t["ang_sum"] / t["ang_n"], 1)
                               if t["ang_n"] else None)
    return agg


def attach_interaction_summaries(rows, analysis):
    """Add the interaction summary columns to the ranked rows in place."""
    if not analysis:
        return
    for r in rows:
        best = analysis["per_ligand_best"].get(r["ligand"])
        if best is None:
            continue
        r["n_hbonds"] = best["counts"].get("H-bond", 0)
        r["n_hydrophobic"] = best["counts"].get("Hydrophobic", 0)
        r["n_salt"] = best["counts"].get("Salt bridge", 0)
        r["n_pipi"] = (best["counts"].get("Pi-Pi", 0) +
                       best["counts"].get("Pi-cation", 0) +
                       best["counts"].get("Halogen bond", 0))
        r["n_total"] = best["total"]
        r["key_residues"] = best["key_residues"] or ""


# ============================================================================
# Complex export: receptor ATOM + ligand HETATM in one .pdb
# ============================================================================

def _pdb_atom_line(record, serial, atom, ligand=False):
    """
    Standard PDB ATOM/HETATM line for one parsed PDBQT atom.

    The receptor keeps its own residue naming; the ligand is written as
    HETATM (standard practice so PyMOL/LigPlot+/PLIP treat it as the
    ligand) with the resName LIG when its own name is missing.

    Serial numbers wrap at 99999 and residue numbers at 9999 (the PDB
    fixed-width caps) instead of silently shifting every later column.
    """
    name = atom["name"] or "X"
    if len(name) >= 4:
        name_field = name[:4]
    else:
        name_field = " " + name[:3]
    resname = (atom["resname"] or "LIG" if ligand
               else atom["resname"] or "UNK")
    resname = (resname + "   ")[:3]
    chain = (atom["chain"] or ("Z" if ligand else " "))[:1]
    resnum = (atom["resnum"] or 0) % 10000
    icode = atom["icode"] or " "
    x, y, z = atom["xyz"]
    element = (atom["element"] or "C")[:2]
    if len(element) == 1:
        element = " " + element
    return ("%-6s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f"
            "          %2s  "
            % (record, serial % 100000, name_field, " ", resname, chain,
               resnum, icode, x, y, z, 1.00, 0.00, element))


def export_complex_pdb(receptor_path, pose_path, pose_index, out_path,
                       ligand_name, remarks):
    """
    Write <ligand>_complex.pdb: receptor ATOM records + ligand HETATM
    records of the chosen pose, ready for PyMOL, LigPlot+, Discovery
    Studio or PLIP with a single "open file".

    pose_index is 1-based (the pose number used across the reports).
    Returns the written path, or None when the pose cannot be read.
    """
    models = pdbqt_model_atoms(pose_path)
    if not models or not (1 <= pose_index <= len(models)):
        return None
    lig_atoms, flex_atoms = models[pose_index - 1]
    if not lig_atoms:
        return None

    rec_atoms = parse_pdbqt_atoms(receptor_path)
    # flex side chains moved by the docking: prefer the docked positions
    # (full identity key - chain/resnum/icode/resname/name - so an
    # unrelated atom with the same short name is never dropped)
    if flex_atoms:
        flex_keys = {(a["chain"], a["resnum"], a["icode"],
                      a["resname"], a["name"]) for a in flex_atoms}
        rec_atoms = [a for a in rec_atoms
                     if (a["chain"], a["resnum"], a["icode"],
                         a["resname"], a["name"]) not in flex_keys]
        rec_atoms = rec_atoms + flex_atoms

    lines = ["REMARK   1 %s %s - receptor-ligand complex"
             % (APP_NAME, APP_VERSION),
             "REMARK   1 ligand: %s (pose %d)" % (ligand_name, pose_index),
             "REMARK   1 generated: %s" %
             datetime.now().strftime("%Y-%m-%d %H:%M:%S")]
    for note in remarks:
        lines.append("REMARK   1 %s" % note)
    serial = 0
    for atom in rec_atoms:
        serial += 1
        lines.append(_pdb_atom_line("ATOM  ", serial, atom))
    if rec_atoms:
        serial += 1
        lines.append("TER   %5d" % (serial % 100000))
    for atom in lig_atoms:
        serial += 1
        lines.append(_pdb_atom_line("HETATM", serial, atom, ligand=True))
    serial += 1
    lines.append("TER   %5d" % (serial % 100000))
    lines.append("END")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(str(out_path), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return str(out_path)


def export_all_complexes(s, jobs, rows, complex_dir, analysis=None):
    """
    Export one .pdb complex per ranked ligand (its global-best pose).

    When *analysis* is given, the exported pose is exactly the one the
    interaction reports and LigPlot diagrams were drawn from
    (per_ligand_best, including its unreadable-pose fallback), so every
    output depicts the same conformation. Otherwise the best-energy
    pose across replicates is chosen from the job results.

    Returns the list of written files (empty when nothing could be
    exported). A small README explains how to open the files.
    """
    best_of = {}
    if analysis and analysis.get("per_ligand_best"):
        for stem, summ in analysis["per_ligand_best"].items():
            best_of[stem] = (summ["best_energy"], summ["best_pose"],
                             summ["best_out"])
    else:
        for job in jobs:
            poses = job.get("poses") or []
            if not poses or not job.get("out"):
                continue
            best_e, best_idx = best_pose_of_job(job)
            cur = best_of.get(job["stem"])
            if cur is None or best_e < cur[0]:
                best_of[job["stem"]] = (best_e, best_idx + 1, job["out"])
    receptor = s.get("receptor") or ""
    if not receptor or not Path(receptor).is_file():
        warn("Complex export skipped: no receptor PDBQT available.")
        return []
    if not best_of:
        return []
    complex_dir = Path(complex_dir)
    complex_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for row in rows:
        stem = row["ligand"]
        if stem not in best_of:
            continue
        energy, pose, out_path = best_of[stem]
        out = complex_dir / ("%s_complex.pdb" % stem)
        try:
            path = export_complex_pdb(
                receptor, out_path, pose, out, stem,
                ["rank %d, best affinity %.3f kcal/mol (replicate best "
                 "pose)" % (row["rank"], energy),
                 "receptor: %s" % receptor])
        except Exception as exc:
            warn("Complex export failed for %s (%s: %s)"
                 % (stem, type(exc).__name__, exc))
            continue
        if path:
            written.append(path)
    if written:
        readme = complex_dir / "README.txt"
        with open(str(readme), "w", encoding="utf-8") as fh:
            fh.write(
                "Receptor-ligand complexes exported by %s %s\n"
                "=================================================="
                "=========\n\n"
                "Each <ligand>_complex.pdb contains the receptor as ATOM "
                "records\n"
                "and the docked ligand (best pose) as HETATM records.\n\n"
                "Open them directly in:\n"
                "  - PyMOL            (File -> Open; or: load "
                "<file>.pdb)\n"
                "  - Discovery Studio (File > Open)\n"
                "  - LigPlot+         (right-click -> Open -> PDB "
                "file...)\n"
                "  - PLIP             (https://plip-tool.biotec."
                "tu-dresden.de)\n\n"
                "Files:\n%s\n" % (APP_NAME, APP_VERSION,
                                 "\n".join("  - " + w for w in written)))
    return written


# ============================================================================
# LigPlot-style SVG diagram (vector, ligand at the center)
# ============================================================================

class LigplotSVG(object):
    """Minimal vector canvas used to build the LigPlot-style diagram."""

    def __init__(self, width=1060, height=800):
        self.width = width
        self.height = height
        self.parts = []

    def add(self, element):
        self.parts.append(element)

    def text(self, x, y, content, size=12, fill="#333333",
             anchor="middle", weight="normal", spacing=None):
        self.parts.append(
            '<text x="%.2f" y="%.2f" font-family="Helvetica, Arial, '
            'sans-serif" font-size="%g" font-weight="%s" fill="%s" '
            'text-anchor="%s"%s>%s</text>'
            % (x, y, size, weight, fill, anchor,
               (' letter-spacing="%g"' % spacing) if spacing else "",
               _xml_escape(content)))

    def line(self, x1, y1, x2, y2, stroke="#333333", width=1.2,
             dash=None, opacity=1.0):
        dash_attr = ' stroke-dasharray="%s"' % dash if dash else ""
        self.parts.append(
            '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" '
            'stroke="%s" stroke-width="%g" stroke-linecap="round" '
            'opacity="%g"%s/>'
            % (x1, y1, x2, y2, stroke, width, opacity, dash_attr))

    def polygon(self, points, fill="none", stroke="#333333",
                width=1.0, opacity=1.0):
        pts = " ".join("%.2f,%.2f" % (p[0], p[1]) for p in points)
        self.parts.append(
            '<polygon points="%s" fill="%s" stroke="%s" '
            'stroke-width="%g" opacity="%g"/>'
            % (pts, fill, stroke, width, opacity))

    def circle(self, cx, cy, r, fill="#FFFFFF", stroke="#333333",
               width=1.0):
        self.parts.append(
            '<circle cx="%.2f" cy="%.2f" r="%g" fill="%s" stroke="%s" '
            'stroke-width="%g"/>' % (cx, cy, r, fill, stroke, width))

    def rect(self, x, y, w, h, fill="none", stroke="#BBBBBB",
             width=1.0, rx=0):
        self.parts.append(
            '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" '
            'rx="%g" fill="%s" stroke="%s" stroke-width="%g"/>'
            % (x, y, w, h, rx, fill, stroke, width))

    def save(self, path):
        svg = (
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" width="%d" '
            'height="%d" viewBox="0 0 %d %d">'
            '<rect x="0" y="0" width="%d" height="%d" fill="#FFFFFF"/>'
            '%s</svg>\n'
            % (self.width, self.height, self.width, self.height,
               self.width, self.height, "".join(self.parts)))
        with open(str(path), "w", encoding="utf-8") as fh:
            fh.write(svg)
        return str(path)


def _persistence_color(pct):
    """Residue label color by interaction persistence across replicates."""
    if pct is None:
        return "#999999"
    if pct >= 99.9:
        return "#B00000"      # present in every replicate
    if pct >= 75.0:
        return "#E06600"
    if pct >= 50.0:
        return "#E6A100"
    return "#999999"


def _principal_plane(points):
    """
    Best-fit plane of a 3D point cloud.

    Returns (centroid, u, v): the centroid and the two in-plane axes
    (eigenvectors of the covariance matrix with the largest
    eigenvalues), computed with cyclic Jacobi rotations - a deterministic
    eigensolver in ~20 lines of standard Python.
    """
    n = len(points)
    c = [sum(p[i] for p in points) / n for i in range(3)]
    cov = [[0.0] * 3 for _ in range(3)]
    for p in points:
        dx, dy, dz = p[0] - c[0], p[1] - c[1], p[2] - c[2]
        cov[0][0] += dx * dx
        cov[0][1] += dx * dy
        cov[0][2] += dx * dz
        cov[1][1] += dy * dy
        cov[1][2] += dy * dz
        cov[2][2] += dz * dz
    cov[1][0], cov[2][0], cov[2][1] = cov[0][1], cov[0][2], cov[1][2]

    a = [row[:] for row in cov]
    v = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _sweep in range(24):
        off = sum(abs(a[i][j]) for i in range(3) for j in range(3)
                  if i != j)
        if off < 1e-12:
            break
        for p in range(3):
            for q in range(p + 1, 3):
                if abs(a[p][q]) < 1e-14:
                    continue
                theta = 0.5 * math.atan2(2.0 * a[p][q],
                                          a[p][p] - a[q][q])
                cth, sth = math.cos(theta), math.sin(theta)
                for k in range(3):
                    akp = a[k][p]
                    akq = a[k][q]
                    a[k][p] = cth * akp - sth * akq
                    a[k][q] = sth * akp + cth * akq
                for k in range(3):
                    apk = a[p][k]
                    aqk = a[q][k]
                    a[p][k] = cth * apk - sth * aqk
                    a[q][k] = sth * apk + cth * aqk
                for k in range(3):
                    vkp = v[k][p]
                    vkq = v[k][q]
                    v[k][p] = cth * vkp - sth * vkq
                    v[k][q] = sth * vkp + cth * vkq
    eig = [(a[i][i], i) for i in range(3)]
    eig.sort(reverse=True)
    u = [v[0][eig[0][1]], v[1][eig[0][1]], v[2][eig[0][1]]]
    w = [v[0][eig[1][1]], v[1][eig[1][1]], v[2][eig[1][1]]]
    norm = math.sqrt(sum(x * x for x in u)) or 1.0
    u = [x / norm for x in u]
    norm = math.sqrt(sum(x * x for x in w)) or 1.0
    w = [x / norm for x in w]
    return c, u, w


# How many interacting residues a LigPlot diagram can hold before it
# becomes unreadable; the most persistent ones are kept and the rest are
# summarized with a note (all of them stay in the Residue Frequency sheet)
_LIGPLOT_MAX_RESIDUES = 36


def write_best_ligplot(s, stem, analysis, ligplot_dir):
    """
    LigPlot-style SVG of ONE ligand: its GLOBAL interaction profile.

    The diagram is the aggregate of the ligand's repetitions: the best
    pose of EVERY replicate was analyzed, and the per-residue,
    per-type contacts are merged across replicates (per_ligand_global),
    so every residue that interacts in at least one replicate is
    drawn, with
      - persistence % = replicates where the residue appears /
        N replicates x 100 (label color and the % below each residue),
      - the mean distance of each contact type across the replicates
        where it occurs (and the mean D-H...A angle for H-bonds).
    The ligand itself is drawn from its global-best pose (the lowest-
    energy pose across ALL replicates; the per_ligand_best fallback for
    unreadable poses applies) as the representative conformation, and a
    contact that also occurs in that drawn pose keeps full line opacity
    while contacts seen only in other replicates are faded.
    """
    best = analysis["per_ligand_best"].get(stem)
    if not best:
        return None
    pose_res = analysis["per_pose"].get((stem, best["best_rep"],
                                         best["best_pose"]))
    if pose_res is None:
        return None
    rows = pose_res["rows"]           # rows of the DRAWN pose (opacity cue)
    n_reps = analysis.get("n_replicates", 1)
    global_profile = analysis.get("per_ligand_global", {}).get(stem)
    if not global_profile:
        # defensive fallback (analysis dict built by an older code
        # path): the consensus of a single pose is the pose itself
        global_profile = _aggregate_interaction_profile(
            [(1, pose_res)], max(1, n_reps))

    # draw the ligand of the GLOBAL-best pose (best_out), not the
    # first job of the ligand (replicate 1): otherwise a later-replicate
    # best pose would be labeled with a different conformer's diagram
    ligand_path = best.get("best_out") or None
    if not ligand_path:
        # fall back to the winning replicate's file first, so the pose
        # numbering always belongs to that replicate's output
        for job in s.get("_ligand_jobs", []):
            if job.get("stem") == stem and \
                    job.get("rep") == best.get("best_rep") and \
                    job.get("poses"):
                ligand_path = job["out"]
                break
        if not ligand_path:
            for job in s.get("_ligand_jobs", []):
                if job.get("stem") == stem and job.get("poses"):
                    ligand_path = job["out"]
                    break
    models = pdbqt_model_atoms(ligand_path) if ligand_path else []
    lig_atoms = models[best["best_pose"] - 1][0] if models and \
        best["best_pose"] <= len(models) else []
    if not lig_atoms:
        warn("LigPlot diagram skipped for %s: pose %d could not be read "
             "from %s" % (stem, best["best_pose"],
                           ligand_path or "<no file>"))
        return None

    # geometry driven by the number of residues that will ACTUALLY be
    # drawn (items is capped at _LIGPLOT_MAX_RESIDUES below): the
    # canvas must always fit the outermost residue ring (radius 305 +
    # circle 22 + persistence label 33 = 743 < legend title at 786),
    # never the uncapped profile size
    n_draw = min(len(global_profile), _LIGPLOT_MAX_RESIDUES)
    svg = LigplotSVG(1060, 880)
    ly = 800                                    # legend anchor row
    cx, cy = 445.0, 405.0
    svg.text(30, 34, "LIGPLOT-STYLE INTERACTION DIAGRAM", 17,
             "#333333", "start", "bold")
    svg.text(30, 54, "%s - global analysis of %d replicate(s) (drawn "
             "pose: replicate %d, pose %d, %.2f kcal/mol)"
             % (stem, n_reps, best["best_rep"], best["best_pose"],
                best["best_energy"]), 12, "#666666", "start")
    svg.text(30, 70, "receptor: %s" % Path(analysis["receptor"]).name,
             11, "#999999", "start")

    # ---- residue selection (most persistent first when crowded) -----
    def _rank(item):
        label, agg = item
        best_d = min((t["best_dist"] if t["best_dist"] is not None
                      else 99.0) for t in agg["types"].values())
        return (-agg["pct"], best_d, label)

    items = sorted(global_profile.items(), key=_rank)
    omitted = 0
    if len(items) > _LIGPLOT_MAX_RESIDUES:
        omitted = len(items) - _LIGPLOT_MAX_RESIDUES
        items = items[:_LIGPLOT_MAX_RESIDUES]
    if omitted:
        svg.text(30, 86, "+%d less frequent interacting residue(s) not "
                 "drawn (they all stay in the Residue Frequency sheet)"
                 % omitted, 10, "#999999", "start")

    # ---- ligand 2D projection ---------------------------------------------
    pts = [a["xyz"] for a in lig_atoms]
    c, u, v = _principal_plane(pts)
    span = max(math.hypot((p[0] - c[0]) * u[0] + (p[1] - c[1]) * u[1] +
                          (p[2] - c[2]) * u[2],
                          (p[0] - c[0]) * v[0] + (p[1] - c[1]) * v[1] +
                          (p[2] - c[2]) * v[2]) for p in pts) or 1.0
    scale = min(150.0 / max(span, 0.6), 60.0)
    pos = {}
    for i, a in enumerate(lig_atoms):
        dx = ((a["xyz"][0] - c[0]) * u[0] + (a["xyz"][1] - c[1]) * u[1] +
              (a["xyz"][2] - c[2]) * u[2])
        dy = ((a["xyz"][0] - c[0]) * v[0] + (a["xyz"][1] - c[1]) * v[1] +
              (a["xyz"][2] - c[2]) * v[2])
        pos[i] = (cx + dx * scale, cy - dy * scale)

    bonds = infer_bonds(lig_atoms)
    lig_rings = find_ligand_rings(lig_atoms, bonds)
    for ring in lig_rings:
        svg.polygon([pos[i] for i in ring["atoms"]],
                    fill="#7B50A0", stroke="#7B50A0", width=1.2,
                    opacity=0.22)
    for i, j in bonds:
        svg.line(pos[i][0], pos[i][1], pos[j][0], pos[j][1],
                 "#777777", 2.0)
    for i, a in enumerate(lig_atoms):
        if a["type"] in ("H", "HD", "HS", "D", "E"):
            continue
        color = _PDB_ELEMENT_NAME.get(a["element"], "#B8B8B8")
        svg.circle(pos[i][0], pos[i][1], 8, color, "#555555", 1.0)
        svg.text(pos[i][0], pos[i][1] + 3, a["element"], 9,
                 "#FFFFFF" if a["element"] in ("N", "O", "S") else "#333333")

    if not items:
        svg.text(cx, cy + 190, "No interactions detected within the "
                 "geometric criteria", 12, "#999999")
    else:
        # ---- residue placement around the ligand --------------------------
        drawn_pairs = set()
        for row in rows:
            drawn_pairs.add((_residue_label_row(row), row["type"]))
        ring_members = {j for ring in lig_rings for j in ring["atoms"]}
        anchors = []
        for label, agg in items:
            # anchor on the ligand atom of the closest global contact
            lig_atom_name = None
            best_d = None
            for t in agg["types"].values():
                if t["lig_atom"] and t["best_dist"] is not None and \
                        (best_d is None or t["best_dist"] < best_d):
                    best_d = t["best_dist"]
                    lig_atom_name = t["lig_atom"]
            lig_idx = None
            for i, at in enumerate(lig_atoms):
                if at["name"] == lig_atom_name or \
                        (lig_atom_name == "RING" and i in ring_members):
                    lig_idx = i
                    break
            if lig_idx is None:
                lig_idx = 0
            anchors.append((label, lig_idx, agg))
        # order by angle, then place on evenly-spaced slots
        def angle_of(item):
            px, py = pos[item[1]]
            return math.atan2(py - cy, px - cx)
        anchors.sort(key=angle_of)
        n = len(anchors)
        base = angle_of(anchors[0]) if anchors else 0.0
        # same rule as the canvas geometry above: the third ring only
        # when more than 12 residues will be drawn (n == n_draw)
        radii = [215.0, 260.0] if n <= 12 else [215.0, 260.0, 305.0]
        for k, (label, lig_idx, agg) in enumerate(anchors):
            theta = base + (2.0 * math.pi * k / max(n, 1))
            radius = radii[k % len(radii)]
            rx, ry = cx + radius * math.cos(theta), \
                cy + radius * math.sin(theta)
            resname = agg["resname"] or "UNK"
            resname = (resname + "  ")[:3]
            chain_ch = agg["chain"] or "-"
            resnum = agg["resnum"]
            # one dotted line per interaction type, slightly offset
            types_sorted = sorted(
                agg["types"].items(),
                key=lambda kv: (INTERACTION_TYPES.index(kv[0])
                                if kv[0] in INTERACTION_TYPES else 99,
                                kv[0]))
            ax, ay = pos[lig_idx]
            for t_i, (itype, t) in enumerate(types_sorted):
                color = "#" + INTERACTION_COLORS.get(itype, "999999")
                off = (t_i - (len(types_sorted) - 1) / 2.0) * 6.0
                # line from the ligand atom to the residue circle edge
                vx, vy = rx - ax, ry - ay
                length = math.hypot(vx, vy) or 1.0
                ux, uy = vx / length, vy / length
                sx, sy = ax + ux * 10 + (-uy) * off, \
                    ay + uy * 10 + ux * off
                ex, ey = rx - ux * 23 + (-uy) * off, \
                    ry - uy * 23 + ux * off
                svg.line(sx, sy, ex, ey, color, 1.8, dash="2,4",
                         opacity=(1.0 if (label, itype) in drawn_pairs
                                  else 0.55))
                dist = (t["mean_dist"] if t["mean_dist"] is not None
                        else t["best_dist"])
                txt = "%.1f" % (dist if dist is not None else 0.0)
                if itype == "H-bond" and t["mean_angle"] is not None:
                    txt += " (%.0f\u00b0)" % t["mean_angle"]
                svg.text((sx + ex) / 2 + 14, (sy + ey) / 2 - 4,
                         txt, 9, color)
            pct = agg.get("pct")
            stroke = _persistence_color(pct)
            svg.circle(rx, ry, 22, "#FFFFFF", stroke, 3.0)
            svg.text(rx, ry - 1, resname, 11, "#333333", weight="bold")
            svg.text(rx, ry + 12, "%s%d" % (chain_ch, resnum), 9,
                     "#555555")
            if pct is not None and n_reps > 1:
                svg.text(rx, ry + 33, "%.0f%%" % pct, 8, stroke)

    # ---- legend ------------------------------------------------------------
    lx = 30
    svg.text(lx, ly - 14, "Legend", 12, "#333333", "start", "bold")
    shown_types = {itype for agg in global_profile.values()
                   for itype in agg["types"]}
    for i, itype in enumerate(INTERACTION_TYPES):
        if itype not in shown_types:
            continue
        col = i % 3
        row_i = i // 3
        x = lx + col * 210
        y = ly + 8 + row_i * 16
        svg.line(x, y - 4, x + 24, y - 4,
                 "#" + INTERACTION_COLORS[itype], 2, dash="2,4")
        svg.text(x + 30, y, itype, 11, "#444444", "start")
    svg.text(lx + 640, ly - 14, "Residue persistence (across %d "
             "replicate(s))" % n_reps, 12, "#333333", "start", "bold")
    for i, (lo, hi, colr) in enumerate((
            (100.0, 100.0, "#B00000"), (75.0, 99.9, "#E06600"),
            (50.0, 74.9, "#E6A100"), (0.0, 49.9, "#999999"))):
        y = ly + 6 + i * 16
        svg.circle(lx + 650, y - 4, 6, "#FFFFFF", colr, 2.4)
        label = "100% of replicates" if lo >= 100 else \
            "%.0f%%-%.0f%%" % (lo, hi)
        svg.text(lx + 664, y, label, 11, "#444444", "start")
    svg.text(lx, ly + 62, "Dotted lines: interactions (color = type; "
             "number = mean distance in A across the replicates where "
             "the contact occurs; faded = not in the drawn pose).",
             10, "#999999", "start")
    svg.text(lx, ly + 76, "Frequency % = replicates where the residue "
             "contacts the ligand / N replicates x 100.",
             10, "#999999", "start")
    svg.text(1030, ly + 68, "%s %s - %s" % (APP_NAME, APP_VERSION, APP_URL),
             9, "#AAAAAA", "end")

    ligplot_dir = Path(ligplot_dir)
    ligplot_dir.mkdir(parents=True, exist_ok=True)
    out = ligplot_dir / ("%s_ligplot.svg" % stem)
    try:
        return svg.save(out)
    except Exception as exc:
        warn("Could not write the LigPlot SVG (%s)" % exc)
        return None


def write_all_ligplots(s, analysis, ligplot_dir, rows=None):
    """
    One LigPlot-style SVG per ligand: its GLOBAL analysis.

    Every ligand with interaction data gets its own diagram
    <stem>_ligplot.svg, built from the consensus of ALL its replicates
    (union of interacting residues, mean contact distances, persistence
    %) and drawn over its global-best pose. Ligands are processed in
    ranking order (best first, when *rows* is given). A failure or a
    missing pose file for one ligand is reported and never stops the
    remaining ligands.

    Returns (list_of_svg_paths, ligplot_dir).
    """
    per_lig = analysis.get("per_ligand_best") or {}
    if not per_lig:
        return [], ligplot_dir
    order = []
    if rows:
        order = [r["ligand"] for r in rows if r["ligand"] in per_lig]
    for stem in per_lig:              # ligands missing from rows keep a
        if stem not in order:          # deterministic (alphabetical) order
            order.append(stem)
    written, failed = [], []
    for stem in order:
        try:
            path = write_best_ligplot(s, stem, analysis, ligplot_dir)
        except Exception as exc:
            warn("LigPlot diagram failed for %s (%s: %s)"
                 % (stem, type(exc).__name__, exc))
            path = None
        if path:
            written.append(path)
        else:
            failed.append(stem)
    n_ok, n_bad = len(written), len(failed)
    if n_ok:
        ok("%d LigPlot-style diagram%s written (one per ligand, each the "
           "global analysis of its replicates, drawn on its "
           "global-best pose)"
           % (n_ok, "" if n_ok == 1 else "s"))
    if n_bad:
        warn("%d ligand(s) could not be drawn: %s"
             % (n_bad, ", ".join(failed[:10]) +
                (" ..." if len(failed) > 10 else "")))
    return written, ligplot_dir


# ============================================================================
# Interaction charts (native XLSX) and standalone PNG summary
# ============================================================================

def _interaction_sheet_layout(analysis):
    """
    Compute the Interaction Summary matrix + replicate statistics and
    the Residue Frequency matrix (shared by the sheet writers and the
    chart writers, so both always agree on the row layout).
    """
    types = analysis["types"]
    per_lig = analysis["per_ligand_best"]
    order = [lg for lg in analysis["ligand_order"] if lg in per_lig]
    order.sort(key=lambda lg: (-per_lig[lg]["total"], lg))
    sum_header = ["Ligand"] + list(types) + ["Total", "Key residues"]
    sum_rows = []
    for lg in order:
        item = per_lig[lg]
        sum_rows.append(
            [lg] + [item["counts"].get(t, 0) for t in types] +
            [item["total"], item["key_residues"]])
    # replicate mean +/- SD block below the matrix:
    #   row N+2 blank, N+3 title, N+4 "Type/Mean/SD" header,
    #   N+5 .. N+4+len(types) are the per-type data rows (1-based)
    rep_rows_start = len(sum_rows) + 5
    sum_rows.append([""] * len(sum_header))
    sum_rows.append(["Replicate statistics (best pose of each "
                     "replicate, whole library; normalized per ligand "
                     "docked in that replicate)"] +
                    [""] * (len(sum_header) - 1))
    sum_rows.append(["Type", "Mean per ligand", "SD"] +
                    [""] * (len(sum_header) - 3))
    for t in types:
        st = analysis["replicate_stats"].get(t) or {}
        sum_rows.append([t,
                         None if st.get("mean") is None
                         else round(st["mean"], 2),
                         None if st.get("sd") is None
                         else round(st["sd"], 2)] +
                        [""] * (len(sum_header) - 3))

    ligands = analysis["ligand_order"]
    freq_header = (["Residue", "Chain", "Residue name", "Residue number"] +
                   ligands + ["Total interactions", "Ligands interacting"])
    freq_rows = []
    for label in analysis["residue_order"]:
        cell = analysis["matrix"][label]
        freq_rows.append(
            [label, cell["chain"] or "-", cell["resname"] or "UNK",
             cell["resnum"]] +
            [cell["ligands"].get(lg, 0) for lg in ligands] +
            [cell["total"], cell["n_ligands"]])
    return types, order, sum_header, sum_rows, rep_rows_start, \
        freq_header, freq_rows


def add_interaction_sheets(xlsx, analysis, rows):
    """Attach the Interactions / Interaction Summary / Residue Frequency
    data sheets to the workbook (charts are added separately, after the
    energy charts, so the chart numbering stays stable)."""
    if not analysis:
        return
    types, order, sum_header, sum_rows, rep_rows_start, freq_header, \
        freq_rows = _interaction_sheet_layout(analysis)

    # ---- Interactions sheet (one row per interaction) ---------------------
    xlsx.add_sheet(
        "Interactions",
        ["Ligand", "Replicate", "Pose", "Chain", "Residue", "ResNum",
         "Rec_Atom", "Lig_Atom", "Type", "Distance_A", "Angle_deg"],
        [[r["Ligand"], r["Replicate"], r["Pose"], r["Chain"],
          r["Residue"], r["ResNum"], r["Rec_Atom"], r["Lig_Atom"],
          r["Type"], r["Distance_A"],
          None if r.get("Angle_deg") is None else r["Angle_deg"]]
         for r in analysis["rows"]],
        col_styles=[None, None, None, None, None, None, None, None,
                    None, XlsxWriter.STYLE_F2, XlsxWriter.STYLE_F2])

    # ---- Interaction Summary (matrix + replicate statistics) -------------
    xlsx.add_sheet("Interaction Summary", sum_header, sum_rows,
                   autofilter=False)

    # ---- Residue Frequency (hotspot matrix) -------------------------------
    xlsx.add_sheet("Residue Frequency", freq_header, freq_rows)


def add_interaction_charts(xlsx, analysis, rows):
    """
    Native charts over the interaction sheets:

    - Chart 1 (stacked columns): top 15 ligands, breakdown by type
    - Chart 3 (columns + SD error bars): per-type counts across the
      replicates (mean per ligand +/- SD, replicates normalized by
      their docked-ligand counts)
    - Chart 2 (horizontal bars): top 15 pocket residues (hotspots)
    """
    if not analysis:
        return
    types, order, sum_header, sum_rows, rep_rows_start, freq_header, \
        freq_rows = _interaction_sheet_layout(analysis)

    # Chart 1: stacked columns - top 15 ligands by interaction count/type
    top_n = min(15, len(order))
    if top_n >= 1:
        last = top_n + 1
        series = []
        for c_i, t in enumerate(types):
            col_letter = _col_letter(2 + c_i)      # matrix starts at B
            series.append({
                "name": t,
                "name_ref": "'Interaction Summary'!$%s$1" % col_letter,
                "cat": [r[0] for r in sum_rows[:top_n]],
                "cat_ref": "'Interaction Summary'!$A$2:$A$%d" % last,
                "val": [r[1 + c_i] for r in sum_rows[:top_n]],
                "val_ref": "'Interaction Summary'!$%s$2:$%s$%d"
                           % (col_letter, col_letter, last),
                "color": INTERACTION_COLORS[t],
            })
        xlsx.add_chart(
            "Interaction Summary", "col",
            "Top %d ligands - interactions by type (best pose)" % top_n,
            anchor=(12, 1), series=series,
            x_title="Ligand", y_title="Interactions",
            grouping="stacked")

    # Chart 3: mean +/- SD of the interaction counts across replicates
    rep_stats = analysis["replicate_stats"]
    if rep_stats and analysis.get("n_replicates", 0) > 0:
        first_row = rep_rows_start
        last_row = first_row + len(types) - 1
        mean_letter = "B"
        sd_letter = "C"
        xlsx.add_chart(
            "Interaction Summary", "col",
            "Interactions per type across %d replicate(s) "
            "(mean per ligand +/- SD)" % analysis["n_replicates"],
            anchor=(12, 20),
            series=[{
                "name": "Mean per ligand",
                "name_ref": "'Interaction Summary'!$B$%d" % (first_row - 1),
                "cat": [t for t in types],
                "cat_ref": "'Interaction Summary'!$A$%d:$A$%d"
                           % (first_row, last_row),
                "val": [round(rep_stats[t]["mean"], 2)
                        if rep_stats[t]["mean"] is not None else None
                        for t in types],
                "val_ref": "'Interaction Summary'!$%s$%d:$%s$%d"
                           % (mean_letter, first_row, mean_letter, last_row),
                "err_plus": [round(rep_stats[t]["sd"], 2)
                              if rep_stats[t]["sd"] is not None else 0.0
                              for t in types],
                "err_minus": [round(rep_stats[t]["sd"], 2)
                              if rep_stats[t]["sd"] is not None else 0.0
                              for t in types],
                "err_plus_ref": "'Interaction Summary'!$%s$%d:$%s$%d"
                                % (sd_letter, first_row, sd_letter, last_row),
                "err_minus_ref": "'Interaction Summary'!$%s$%d:$%s$%d"
                                 % (sd_letter, first_row, sd_letter, last_row),
                "color": "1F4E79",
            }],
            x_title="Interaction type", y_title="Interactions")

    # Chart 2: horizontal bars - top residues by interaction frequency
    top_r = min(15, len(freq_rows))
    if top_r >= 1:
        total_col = _col_letter(len(freq_header) - 1)
        xlsx.add_chart(
            "Residue Frequency", "barh",
            "Top %d interacting residues (pocket hotspots)" % top_r,
            anchor=(len(freq_header) + 1, 1),
            series=[{
                "name": "Total interactions (best pose of each ligand)",
                "name_ref": "'Residue Frequency'!$%s$1" % total_col,
                "cat": [r[0] for r in freq_rows[:top_r]],
                "cat_ref": "'Residue Frequency'!$A$2:$A$%d" % (top_r + 1),
                "val": [r[-2] for r in freq_rows[:top_r]],
                "val_ref": "'Residue Frequency'!$%s$2:$%s$%d"
                           % (total_col, total_col, top_r + 1),
                "color": "2E9E8F",
            }],
            x_title="Interactions")


# ---------------------------------------------------------------------------
# Standalone PNG interaction summary (PngCanvas, pure standard library)
# ---------------------------------------------------------------------------

_PNG_INTERACTION_COLORS = {
    "H-bond": (33, 115, 70),
    "Hydrophobic": (233, 113, 50),
    "Salt bridge": (46, 117, 182),
    "Pi-Pi": (123, 80, 160),
    "Pi-cation": (0, 139, 139),
    "Halogen bond": (112, 48, 160),
}


def write_interactions_png(out_dir, analysis, s):
    """
    interactions_summary.png: top ligands by interaction type (stacked
    horizontal bars), top pocket residues (horizontal bars) and the
    per-replicate mean +/- SD of the interaction counts.
    """
    if not analysis or not analysis["per_ligand_best"]:
        return None
    types = [t for t in analysis["types"]
             if any(item["counts"].get(t, 0)
                    for item in analysis["per_ligand_best"].values())]
    per_lig = analysis["per_ligand_best"]
    order = list(analysis["ligand_order"])
    order.sort(key=lambda lg: (-per_lig[lg]["total"], lg))
    top_lig = order[:15]
    freq_rows = [(label, analysis["matrix"][label]["total"],
                  analysis["matrix"][label]["n_ligands"])
                 for label in analysis["residue_order"]]
    top_res = freq_rows[:15]
    rep_stats = analysis["replicate_stats"]

    # panel geometry: panel C (replicate chart, full width) sits BELOW
    # panels A and B so its bars and value labels never run into the
    # right-hand residue column
    bar_top = 124
    panel_a_bottom = bar_top + max(len(top_lig), 1) * 22
    by = 118 + max(len(types), 1) * 18 + 20
    rb_top = by + 30
    rb_bottom = rb_top + max(len(top_res), 1) * 20 + 14
    cy0 = max(panel_a_bottom + 34, rb_bottom + 26)
    chart_top = cy0 + 26
    chart_h = 140
    base_y = chart_top + chart_h

    W = 1180
    H = max(646, base_y + 46)
    can = PngCanvas(W, H)
    can.text(30, 22, "ADTX-MANAGER - INTERACTION SUMMARY", _PNG_INK, 3)
    can.text(30, 50, "GENERATED WITH ADTX-MANAGER %s - %s"
             % (APP_VERSION, APP_URL), _PNG_MUTED, 1)

    # ---- panel A: top ligands, stacked by type ----------------------------
    ax = 30
    can.text(ax, 90, "TOP %d LIGANDS BY INTERACTION COUNT (BEST POSE)"
             % len(top_lig), _PNG_INK, 2)
    bar_top = 124
    bar_left = 340
    bar_right = 700
    max_total = max([per_lig[lg]["total"] for lg in top_lig] or [1]) or 1
    px_per_unit = (bar_right - bar_left) / float(max_total)
    for i, lg in enumerate(top_lig):
        y = bar_top + i * 22
        can.text(bar_left - 8 - can.text_width(lg[:28], 1), y + 1,
                 lg[:28], _PNG_INK, 1)
        x = bar_left
        for t in types:
            n = per_lig[lg]["counts"].get(t, 0)
            if not n:
                continue
            w = int(round(n * px_per_unit))
            color = _PNG_INTERACTION_COLORS.get(t, _PNG_BLUE)
            can.rect(x, y, max(w, 1), 14, color)
            x += w
        can.text(bar_right + 8, y + 1,
                 "%d" % per_lig[lg]["total"], _PNG_MUTED, 1)
    # legend for panel A (top right)
    lx = 760
    can.text(lx, 90, "INTERACTION TYPES", _PNG_INK, 2)
    for i, t in enumerate(types):
        ly = 118 + i * 18
        color = _PNG_INTERACTION_COLORS.get(t, _PNG_BLUE)
        can.rect(lx, ly, 22, 10, color)
        can.text(lx + 28, ly + 1, t.upper(), _PNG_INK, 1)

    # ---- panel B: top residues (right column) -----------------------------
    bx = 760
    by = 118 + max(len(types), 1) * 18 + 20
    can.text(bx, by, "TOP %d POCKET RESIDUES" % len(top_res), _PNG_INK, 2)
    rb_top = by + 30
    rb_left = bx + 130
    rb_right = W - 60
    max_r = max([r[1] for r in top_res] or [1]) or 1
    px_r = (rb_right - rb_left) / float(max_r)
    for i, (label, total, n_lig) in enumerate(top_res):
        y = rb_top + i * 20
        short = label.replace(" ", "")
        can.text(rb_left - 8 - can.text_width(short[:16], 1), y,
                 short[:16], _PNG_INK, 1)
        w = max(int(round(total * px_r)), 2)
        can.rect(rb_left, y, w, 12, _PNG_TEAL)
        can.text(rb_right + 6, y, "%d" % total, _PNG_MUTED, 1)

    # ---- panel C: per-replicate mean +/- SD per type ----------------------
    can.text(30, cy0, "INTERACTIONS PER TYPE ACROSS %d REPLICATE(S) "
             "(LIBRARY MEAN +/- SD)" % analysis["n_replicates"], _PNG_INK, 2)
    chart_top = cy0 + 26
    chart_h = 140
    base_y = chart_top + chart_h
    max_mean = max([(rep_stats.get(t) or {}).get("mean") or 0.0
                    for t in types] + [0.0]) or 1.0
    slot = (W - 120) / float(max(len(types), 1))
    bar_w = min(70, int(slot * 0.5))
    for i, t in enumerate(types):
        st = rep_stats.get(t) or {}
        mean = st.get("mean") or 0.0
        sd = st.get("sd") or 0.0
        bx0 = 60 + i * slot + (slot - bar_w) / 2.0
        bh = int(round(chart_h * mean / max_mean))
        color = _PNG_INTERACTION_COLORS.get(t, _PNG_BLUE)
        can.rect(bx0, base_y - bh, bar_w, bh, color)
        # +/- SD whiskers
        y_hi = int(round(chart_h * (mean + sd) / max_mean))
        y_lo = int(round(chart_h * (mean - sd) / max_mean))
        y_hi = min(y_hi, chart_h)
        y_lo = max(y_lo, 0)
        cxx = int(bx0 + bar_w / 2.0)
        can.rect(cxx, base_y - y_hi, 2, max(y_hi - y_lo, 1), _PNG_MUTED)
        can.rect(cxx - 4, base_y - y_hi, 10, 2, _PNG_MUTED)
        can.rect(cxx - 4, base_y - y_lo, 10, 2, _PNG_MUTED)
        can.text(bx0 - 4, base_y - y_hi - 12, "%.1f" % mean,
                 _PNG_MUTED, 1)
        short = {"H-bond": "HBOND", "Hydrophobic": "HYDROPH",
                 "Salt bridge": "SALT", "Pi-Pi": "PIPI",
                 "Pi-cation": "PICAT", "Halogen bond": "HALOGEN"}.get(
                     t, t.upper()[:8])
        can.text(bx0 - 4, base_y + 12, short, _PNG_INK, 1)
    can.hline(60, W - 60, base_y, _PNG_AXIS)

    path = Path(out_dir) / "interactions_summary.png"
    try:
        can.save(path)
        return str(path)
    except Exception as exc:
        warn("Could not write the interaction PNG summary (%s)" % exc)
        return None


def print_interactions_console(analysis, s, rows):
    """Terminal overview: best-ligand breakdown + top pocket residues."""
    if not analysis:
        return
    print()
    rule("INTERACTION ANALYSIS (best pose of each ligand)")
    per_lig = analysis.get("per_ligand_best") or {}
    if rows and rows[0]["ligand"] in per_lig:
        best = per_lig[rows[0]["ligand"]]
        print("  Best ligand %s (%.2f kcal/mol): %s"
              % (rows[0]["ligand"], best["best_energy"],
                 ", ".join("%s %d" % (t, best["counts"].get(t, 0))
                           for t in analysis["types"]
                           if best["counts"].get(t, 0))))
        if best["key_residues"]:
            print("  Key residues: %s" % best["key_residues"])
    matrix = analysis.get("matrix") or {}
    if matrix:
        order = analysis["residue_order"][:10]
        print()
        print("  " + C.bold("Pocket hotspots (top %d residues of %d):"
              % (len(order), len(matrix))))
        print("  %-22s %12s %14s" % ("Residue", "Interactions",
                                      "Ligands"))
        for label in order:
            cell = matrix[label]
            print("  %-22s %12d %14d"
                  % (label, cell["total"], cell["n_ligands"]))
        if len(matrix) > 10:
            print("  ... and %d more residues (see the Residue Frequency "
                  "sheet)" % (len(matrix) - 10))
    n_reps = analysis.get("n_replicates", 1)
    if n_reps > 1:
        print()
        print("  Replicate variability (per ligand, best pose per "
              "replicate):")
        for t in analysis["types"]:
            st = analysis["replicate_stats"].get(t) or {}
            if st.get("mean") is None:
                continue
            print("    %-14s %6.1f +/- %.1f" % (t, st["mean"],
                                                st["sd"] or 0.0))


# ============================================================================
# Run pipeline (shared by wizard and CLI)
# ============================================================================

# ============================================================================
# Result charts: native XLSX charts, console histogram and PNG summary
# ============================================================================

def _energy_bins(values, nbins=12):
    """Histogram bins over the ranking values. Returns (labels, counts)."""
    if not values:
        return [], []
    lo = min(values)
    hi = max(values)
    if hi <= lo:
        hi = lo + 1.0
    width = (hi - lo) / nbins
    counts = [0] * nbins
    for v in values:
        idx = int((v - lo) / width)
        if idx >= nbins:
            idx = nbins - 1
        counts[idx] += 1
    labels = ["%.1f to %.1f" % (lo + i * width, lo + (i + 1) * width)
              for i in range(nbins)]
    return labels, counts


def _ranked_value(r):
    return r["mean"] if r.get("mean") is not None else r["best"]


def add_result_charts(xlsx, rows, s, mode):
    """
    Attach native Excel charts to the workbook:

    1. Horizontal bars - top ligands by mean binding energy (with SD
       error bars when replicates were run).
    2. Column histogram - distribution of binding energies.
    3. Scatter - ligand molecular weight vs best affinity (when MW is
       available).
    4. Scatter - pose shift (RMSD to the input ligand) vs best affinity
       (when the pose RMSD is available).
    """
    if not rows:
        return
    top_n = min(15, len(rows))
    top_rows = rows[:top_n]
    values = [_ranked_value(r) for r in rows]
    labels, counts = _energy_bins(values, 12)
    rmsd_pairs = [(r["rmsd_input"], r["best"])
                  for r in rows if r.get("rmsd_input") is not None]

    n_data = max(top_n, len(labels), len(rmsd_pairs))
    chart_rows = []
    for i in range(n_data):
        r = top_rows[i] if i < top_n else None
        has_bin = i < len(labels)
        has_pair = i < len(rmsd_pairs)
        chart_rows.append([
            r["ligand"] if r else "",
            round(_ranked_value(r), 3) if r else None,
            (round(r["sd"], 3) if r["sd"] is not None else 0.0)
            if r else None,
            "",
            labels[i] if has_bin else "",
            counts[i] if has_bin else None,
            "",
            round(rmsd_pairs[i][0], 3) if has_pair else None,
            round(rmsd_pairs[i][1], 3) if has_pair else None,
        ])
    xlsx.add_sheet(
        "Charts",
        ["Ligand", "Mean (kcal/mol)", "SD (kcal/mol)", "",
         "Energy bin (kcal/mol)", "Ligands", "",
         "RMSD vs input (A)", "Best affinity (kcal/mol)"],
        chart_rows, autofilter=False)

    top_ref_last = top_n + 1
    xlsx.add_chart(
        "Charts", "barh",
        "Top %d ligands by mean binding energy" % top_n,
        anchor=(7, 1),
        series=[{
            "name": "Mean binding energy (kcal/mol)",
            "name_ref": "Charts!$B$1",
            "cat": [r["ligand"] for r in top_rows],
            "cat_ref": "Charts!$A$2:$A$%d" % top_ref_last,
            "val": [round(_ranked_value(r), 3) for r in top_rows],
            "val_ref": "Charts!$B$2:$B$%d" % top_ref_last,
            "err_plus": [(round(r["sd"], 3) if r["sd"] is not None else 0.0)
                         for r in top_rows],
            "err_minus": [(round(r["sd"], 3) if r["sd"] is not None else 0.0)
                          for r in top_rows],
            "err_plus_ref": "Charts!$C$2:$C$%d" % top_ref_last,
            "err_minus_ref": "Charts!$C$2:$C$%d" % top_ref_last,
        }],
        x_title="kcal/mol")

    if labels:
        bin_last = len(labels) + 1
        xlsx.add_chart(
            "Charts", "col",
            "Distribution of binding energies (%d ligands)" % len(rows),
            anchor=(7, 18),
            series=[{
                "name": "Ligands per bin",
                "name_ref": "Charts!$F$1",
                "cat": labels,
                "cat_ref": "Charts!$E$2:$E$%d" % bin_last,
                "val": counts,
                "val_ref": "Charts!$F$2:$F$%d" % bin_last,
            }],
            x_title="Affinity bin (kcal/mol)", y_title="Ligands")

    # scatter: MW (Ranked Hits col P) vs best affinity (col C)
    # (replicate-mode layout only: the 8-column score-mode sheet has no
    # P column, so the chart would dangle on empty cells)
    mws = [r.get("mw") for r in rows]
    if mode != "score" and any(mw is not None for mw in mws):
        last = len(rows) + 1
        clean_mw = [mw if mw is not None else 0.0 for mw in mws]
        clean_best = [r["best"] for r in rows]
        xlsx.add_chart(
            "Charts", "scatter",
            "Ligand size vs best affinity",
            anchor=(7, 35),
            series=[{
                "name": "Ligands",
                "name_ref": "Charts!$A$1",
                "x": clean_mw,
                "x_ref": "'Ranked Hits'!$P$2:$P$%d" % last,
                "y": clean_best,
                "y_ref": "'Ranked Hits'!$C$2:$C$%d" % last,
            }],
            x_title="Molecular weight (g/mol)",
            y_title="Best affinity (kcal/mol)")

    # scatter: RMSD to the input conformation vs best affinity (does a
    # big predicted affinity come with a big pose shift?)
    if len(rmsd_pairs) >= 2:
        rmsd_last = len(rmsd_pairs) + 1
        xlsx.add_chart(
            "Charts", "scatter",
            "Pose shift (RMSD vs input) vs best affinity",
            anchor=(7, 52),
            series=[{
                "name": "Ligands",
                "name_ref": "Charts!$H$1",
                "x": [round(p[0], 3) for p in rmsd_pairs],
                "x_ref": "Charts!$H$2:$H$%d" % rmsd_last,
                "y": [round(p[1], 3) for p in rmsd_pairs],
                "y_ref": "Charts!$I$2:$I$%d" % rmsd_last,
            }],
            x_title="RMSD vs input (A)",
            y_title="Best affinity (kcal/mol)")


def print_energy_histogram(rows, max_bar=34):
    """A quick text-mode histogram of the ranking (best per ligand)."""
    values = [_ranked_value(r) for r in rows]
    if len(values) < 3:
        return
    labels, counts = _energy_bins(values, 12)
    print()
    rule("ENERGY DISTRIBUTION (best score per ligand)")
    peak = max(counts) if counts else 1
    if peak <= 0:
        return
    for label, count in zip(labels, counts):
        width = int(round(max_bar * count / float(peak)))
        bar = (BOX["block"] * width) if width else ""
        print("  %12s  %s %s" % (label, C.lagoon(bar), count))
    print(C.dim("  (more negative = stronger predicted binding)"))


# ============================================================================
# Standalone PNG summary chart (pure standard library)
# ============================================================================

_FONT5X7 = {
    "A": ("01110", "10001", "10001", "11111", "10001", "10001", "10001"),
    "B": ("11110", "10001", "10001", "11110", "10001", "10001", "11110"),
    "C": ("01110", "10001", "10000", "10000", "10000", "10001", "01110"),
    "D": ("11110", "10001", "10001", "10001", "10001", "10001", "11110"),
    "E": ("11111", "10000", "10000", "11110", "10000", "10000", "11111"),
    "F": ("11111", "10000", "10000", "11110", "10000", "10000", "10000"),
    "G": ("01110", "10001", "10000", "10111", "10001", "10001", "01111"),
    "H": ("10001", "10001", "10001", "11111", "10001", "10001", "10001"),
    "I": ("01110", "00100", "00100", "00100", "00100", "00100", "01110"),
    "J": ("00111", "00010", "00010", "00010", "00010", "10010", "01100"),
    "K": ("10001", "10010", "10100", "11000", "10100", "10010", "10001"),
    "L": ("10000", "10000", "10000", "10000", "10000", "10000", "11111"),
    "M": ("10001", "11011", "10101", "10101", "10001", "10001", "10001"),
    "N": ("10001", "11001", "10101", "10011", "10001", "10001", "10001"),
    "O": ("01110", "10001", "10001", "10001", "10001", "10001", "01110"),
    "P": ("11110", "10001", "10001", "11110", "10000", "10000", "10000"),
    "Q": ("01110", "10001", "10001", "10001", "10101", "10010", "01101"),
    "R": ("11110", "10001", "10001", "11110", "10100", "10010", "10001"),
    "S": ("01111", "10000", "10000", "01110", "00001", "00001", "11110"),
    "T": ("11111", "00100", "00100", "00100", "00100", "00100", "00100"),
    "U": ("10001", "10001", "10001", "10001", "10001", "10001", "01110"),
    "V": ("10001", "10001", "10001", "10001", "10001", "01010", "00100"),
    "W": ("10001", "10001", "10001", "10101", "10101", "11011", "10001"),
    "X": ("10001", "10001", "01010", "00100", "01010", "10001", "10001"),
    "Y": ("10001", "10001", "01010", "00100", "00100", "00100", "00100"),
    "Z": ("11111", "00001", "00010", "00100", "01000", "10000", "11111"),
    "0": ("01110", "10001", "10011", "10101", "11001", "10001", "01110"),
    "1": ("00100", "01100", "00100", "00100", "00100", "00100", "01110"),
    "2": ("01110", "10001", "00001", "00010", "00100", "01000", "11111"),
    "3": ("11110", "00001", "00001", "01110", "00001", "00001", "11110"),
    "4": ("00010", "00110", "01010", "10010", "11111", "00010", "00010"),
    "5": ("11111", "10000", "11110", "00001", "00001", "10001", "01110"),
    "6": ("00110", "01000", "10000", "11110", "10001", "10001", "01110"),
    "7": ("11111", "00001", "00010", "00100", "01000", "01000", "01000"),
    "8": ("01110", "10001", "10001", "01110", "10001", "10001", "01110"),
    "9": ("01110", "10001", "10001", "01111", "00001", "00010", "01100"),
    " ": ("00000", "00000", "00000", "00000", "00000", "00000", "00000"),
    ".": ("00000", "00000", "00000", "00000", "00000", "00110", "00110"),
    ",": ("00000", "00000", "00000", "00000", "00110", "00110", "01000"),
    "-": ("00000", "00000", "00000", "11111", "00000", "00000", "00000"),
    "+": ("00000", "00100", "00100", "11111", "00100", "00100", "00000"),
    "/": ("00001", "00001", "00010", "00100", "01000", "10000", "10000"),
    "(": ("00110", "01000", "10000", "10000", "10000", "01000", "00110"),
    ")": ("01100", "00010", "00001", "00001", "00001", "00010", "01100"),
    "%": ("11001", "11010", "00010", "00100", "01000", "01011", "10011"),
    ":": ("00000", "00110", "00110", "00000", "00110", "00110", "00000"),
    "<": ("00010", "00100", "01000", "10000", "01000", "00100", "00010"),
    ">": ("01000", "00100", "00010", "00001", "00010", "00100", "01000"),
    "=": ("00000", "00000", "11111", "00000", "11111", "00000", "00000"),
    "_": ("00000", "00000", "00000", "00000", "00000", "11111", "00000"),
}

_PNG_INK = (51, 51, 51)
_PNG_MUTED = (128, 128, 128)
_PNG_BLUE = (31, 78, 121)
_PNG_TEAL = (46, 158, 143)
_PNG_AXIS = (200, 200, 200)
_PNG_BG = (255, 255, 255)


class PngCanvas(object):
    """A tiny RGB canvas with rectangles, lines and bitmap text."""

    def __init__(self, width, height, background=_PNG_BG):
        self.width = width
        self.height = height
        self.px = [[background] * width for _ in range(height)]

    def rect(self, x, y, w, h, color):
        if w <= 0 or h <= 0:
            return
        x0, y0 = max(0, int(x)), max(0, int(y))
        x1, y1 = min(self.width, int(x + w)), min(self.height, int(y + h))
        for yy in range(y0, y1):
            row = self.px[yy]
            for xx in range(x0, x1):
                row[xx] = color

    def hline(self, x0, x1, y, color):
        if x1 < x0:
            x0, x1 = x1, x0
        self.rect(x0, y, x1 - x0 + 1, 1, color)

    def vline(self, x, y0, y1, color):
        self.rect(x, y0, 1, y1 - y0 + 1, color)

    def text(self, x, y, text, color=_PNG_INK, scale=1):
        cx = int(x)
        for ch in str(text).upper():
            glyph = _FONT5X7.get(ch)
            if glyph is None:
                glyph = _FONT5X7["-"]
            for ry, rowbits in enumerate(glyph):
                for rx, bit in enumerate(rowbits):
                    if bit == "1":
                        self.rect(cx + rx * scale, int(y) + ry * scale,
                                  scale, scale, color)
            cx += (5 + 1) * scale
        return cx

    def text_width(self, text, scale=1):
        return len(str(text)) * 6 * scale

    def save(self, path):
        raw = b""
        for row in self.px:
            raw += b"\x00" + b"".join(bytes(px) for px in row)
        compressed = zlib.compress(raw, 6)

        def chunk(tag, data):
            return (struct.pack(">I", len(data)) + tag + data +
                    struct.pack(">I", zlib.crc32(tag + data) & 0xffffffff))

        ihdr = struct.pack(">IIBBBBB", self.width, self.height, 8, 2, 0, 0, 0)
        png = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) +
               chunk(b"IDAT", compressed) + chunk(b"IEND", b""))
        with open(str(path), "wb") as fh:
            fh.write(png)
        return str(path)


def write_chart_png(out_dir, rows, s, mode):
    """
    Render a standalone summary PNG: top ligands (bar chart) plus the
    energy distribution (histogram). Pure standard library.
    """
    if not rows:
        return None
    top_n = min(15, len(rows))
    top_rows = rows[:top_n]
    values = [_ranked_value(r) for r in rows]
    labels, counts = _energy_bins(values, 12)

    W, H = 1180, 150 + 22 * top_n + 60
    if labels:
        H = max(H, 480)
    can = PngCanvas(W, H)
    can.text(30, 24, "ADTX-MANAGER - BINDING ENERGY SUMMARY", _PNG_INK, 3)
    can.text(30, 52, "GENERATED WITH ADTX-MANAGER %s - %s"
             % (APP_VERSION, APP_URL), _PNG_MUTED, 1)

    # ---- panel 1: top ligands (horizontal bars) --------------------------
    y0 = 90
    can.text(30, y0, "TOP %d LIGANDS BY MEAN AFFINITY (KCAL/MOL)" % top_n,
             _PNG_INK, 2)
    bar_top = y0 + 34
    bar_left = 330
    bar_right = 544          # leaves room for whiskers + value labels
    emin = min(_ranked_value(r) for r in top_rows)
    emax = max(_ranked_value(r) for r in top_rows)
    if emax <= emin:
        emax = emin + 1.0
    span = emax - emin
    for i, r in enumerate(top_rows):
        y = bar_top + i * 22
        can.text(bar_left - 8 - can.text_width(r["ligand"][:30], 1),
                 y + 1, r["ligand"][:30], _PNG_INK, 1)
        # bar length proportional to binding strength: the most negative
        # (best) affinity gets the LONGEST bar
        w = int(round((bar_right - bar_left) *
                       (emax - _ranked_value(r)) / span))
        w = max(w, 2)
        can.rect(bar_left, y, w, 14, _PNG_BLUE)
        # mean +/- SD whiskers (drawn here so every viewer sees them;
        # the Excel chart carries the same data as native error bars)
        sd = r.get("sd")
        if sd is not None and sd > 0:
            px_per_kcal = (bar_right - bar_left) / span
            wx = bar_left + w
            half = max(1, int(round(sd * px_per_kcal)))
            if wx - half >= bar_left:
                can.rect(wx - half, y + 6, half * 2 + 1, 2, _PNG_MUTED)
                can.rect(wx - half, y + 2, 2, 10, _PNG_MUTED)
                can.rect(wx + half - 1, y + 2, 2, 10, _PNG_MUTED)
        # keep the numeric value clear of the whisker caps
        text_x = bar_right + 8
        if sd is not None and sd > 0 and wx + half + 8 > text_x:
            text_x = wx + half + 8
        can.text(text_x, y + 1, "%.2f" % _ranked_value(r),
                 _PNG_MUTED, 1)
    # ---- panel 2: histogram ---------------------------------------------
    hx = 660
    hw = W - hx - 40
    if labels:
        hy = 110
        hh = 190
        can.text(hx, 78, "ENERGY DISTRIBUTION", _PNG_INK, 2)
        peak = max(counts)
        if peak > 0:
            bw = max(4, int(hw / len(labels)) - 6)
            for i, (lab, cnt) in enumerate(zip(labels, counts)):
                bh = int(round(hh * cnt / float(peak)))
                bx = hx + i * (bw + 6)
                can.rect(bx, hy + hh - bh, bw, bh, _PNG_TEAL)
                if cnt:
                    can.text(bx, hy + hh - bh - 11, str(cnt),
                             _PNG_MUTED, 1)   # count floats above the bar
                if i % 2 == 0:      # compact bin-start axis labels
                    can.text(bx - 2, hy + hh + 8,
                             lab.split(" to ")[0], _PNG_MUTED, 1)
            can.hline(hx, hx + hw, hy + hh, _PNG_AXIS)
        can.text(hx, hy + hh + 26, "ENERGY BINS (KCAL/MOL) START - "
                 "COUNTS ABOVE EACH BAR", _PNG_MUTED, 1)

    path = Path(out_dir) / "charts_summary.png"
    try:
        can.save(path)
        return str(path)
    except Exception as exc:
        warn("Could not write the PNG summary (%s)" % exc)
        return None
def resolve_vina(config, vina_arg=None):
    """Return (path, VinaInfo) or (None, None) with a printed explanation."""
    if vina_arg:
        info = verify_vina(vina_arg)
        if info is None:
            err("The supplied executable is not a working AutoDock Vina:\n"
                "  %s" % vina_arg)
            return None, None
        return info.path, info
    candidates = detect_vina_candidates(config)
    if not candidates:
        return None, None
    return candidates[0]


def resolve_gpu(config, gpu_arg=None):
    """Return (path, GpuInfo) or (None, None) with a printed explanation."""
    if gpu_arg:
        info = verify_gpu(gpu_arg)
        if info is None:
            err("The supplied executable is not a working AutoDock-GPU "
                "binary:\n  %s" % gpu_arg)
            return None, None
        return info.path, info
    candidates = detect_gpu_candidates(config)
    if not candidates:
        return None, None
    return candidates[0]


def _missing_engine_help(engine, cli_hint=True):
    print("How to fix it (any of these):")
    if engine == "gpu":
        print("  1) Compile or install AutoDock-GPU and put the binary "
              "(autodock_gpu_*wi) on the PATH")
        print("     (https://github.com/forlilab/AutoDock-GPU)")
        print("  2) Set the environment variable, e.g. "
              "AUTODOCK_GPU_EXE=C:\\tools\\autodock_gpu_64wi.exe")
        print("  3) Run the wizard and select the binary manually:")
        print("     adtx-manager   (or: python adtX-Manager.py)")
        if cli_hint:
            print("  4) Or pass it directly:  --gpu /path/to/autodock_gpu_64wi")
    else:
        print("  1) Install Vina and make sure `vina` is on the PATH")
        print("     (https://github.com/ccsb-scripps/AutoDock-Vina/releases)")
        print("  2) Set the environment variable, e.g. "
              "VINA_EXE=C:\\tools\\vina.exe")
        print("  3) Run the wizard and choose the binary selection option:")
        print("     adtx-manager   (or: python adtX-Manager.py)")
        if cli_hint:
            print("  4) Or pass it directly:  --vina /path/to/vina")


def execute_run(s, mode, config, engine_arg=None, assume_yes=False):
    """Validate, stage, run, aggregate and report. Returns exit code."""
    engine = s.get("engine_sel", "vina")
    if engine not in ("vina", "gpu"):
        err("Unknown engine: %r (use vina or gpu)." % engine)
        return 2
    if engine == "gpu" and mode == "score":
        err("Rescoring (--score-only) is a Vina-only feature: AutoDock-GPU "
            "always searches.")
        print("  Rescore existing poses with:  --engine vina ... "
              "(score-only wizard)")
        return 2

    tools = detect_tools(config)
    if engine == "gpu":
        if not s.get("maps") and not tools.get("autogrid"):
            s = dict(s)
            s["_autogrid_ok"] = False
        else:
            s = dict(s)
            s["_autogrid_ok"] = True
    else:
        s = dict(s)

    if engine == "vina":
        exe, engine_info = resolve_vina(config, engine_arg)
    else:
        exe, engine_info = resolve_gpu(config, engine_arg)
    if exe is None:
        err("%s was not found on this system."
            % ENGINE_LABEL[engine])
        _missing_engine_help(engine, cli_hint=(engine_arg is None))
        return 3

    problems = validate_settings(s, mode)
    if problems:
        err("The configuration has problems:")
        for p in problems:
            print("  - " + p)
        return 2

    modern = engine_info.supports_batch if hasattr(engine_info,
                                                   "supports_batch") else True
    if engine == "vina":
        modern = engine_info.supports_batch
        if not modern:
            if s["scoring"] != "vina":
                err("The %s scoring function requires AutoDock Vina >= 1.2.0 "
                    "(detected: %s)." % (s["scoring"], engine_info.label()))
                return 2
            warn("Vina %s detected: options unsupported by 1.1.x (scoring "
                 "weights, spacing, native batch) will be omitted."
                 % engine_info.version_str)
            if s["engine"] == "batch":
                warn("Native batch mode needs Vina >= 1.2.0; falling back to "
                     "the parallel engine.")
                s["engine"] = "parallel"
    else:
        if not modern:
            warn("This AutoDock-GPU build does not advertise --filelist: "
                 "falling back to the parallel engine.")
            if s["engine"] == "batch":
                s["engine"] = "parallel"

    if not s["out_dir"]:
        s["out_dir"] = "adt_output"
    out_dir = Path(s["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = out_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    stage_dir = out_dir / "prepared_ligands"

    started = time.time()
    info("Engine: %s (%s)" % (ENGINE_LABEL[engine], engine_info.label()))
    info("Output directory: %s" % out_dir.resolve())

    # ---- collect and stage ligands -----------------------------------------
    try:
        files = collect_ligand_files(s)
    except ValueError as exc:
        err(str(exc))
        return 2
    if tools["obabel"] or tools["meeko"]:
        extra = []
        if tools["meeko"]:
            extra.append("Meeko")
        if tools["obabel"]:
            extra.append("Open Babel")
        info("Optional converters found: %s "
             "(SDF/MOL2/SMI inputs will be converted to PDBQT)"
             % " + ".join(extra))
    else:
        extra_files = [f for f in files
                       if f.suffix.lower() != ".pdbqt"]
        if extra_files:
            warn("%d input file(s) are not PDBQT and no converter "
                 "(Open Babel / Meeko) was found; they will be skipped."
                 % len(extra_files))

    staged, skipped, conv_log = stage_ligands(files, stage_dir, tools)
    for name, reason in skipped:
        warn("Skipped %s: %s" % (name, reason))
    if conv_log:
        conv_log_path = out_dir / "conversion_log.txt"
        with open(str(conv_log_path), "w", encoding="utf-8") as fh:
            fh.write("\n".join(conv_log) + "\n")
    if not staged:
        err("No usable ligands remain after preparation - nothing to run.")
        return 2
    n_ligands = len(staged)
    info("Ligands ready: %d (%d replicate(s) each => %d job(s))"
         % (n_ligands, s["replicates"], n_ligands * s["replicates"]))

    # ---- GPU: compute affinity maps once (autogrid) --------------------------
    if engine == "gpu":
        maps_dir = out_dir / "maps"
        prep_log = []
        fld, map_err = prepare_gpu_maps(s, tools, maps_dir, staged, prep_log)
        if prep_log:
            for line in prep_log:
                info("  maps: " + line)
        if map_err:
            err(map_err)
            return 2
        s["_maps_fld"] = fld
        info("Affinity maps: %s" % fld)

    # ---- build and run jobs --------------------------------------------------
    ctx = {"engine": engine, "exe": exe, "info": engine_info,
           "s": s, "mode": mode, "log_dir": log_dir}
    if mode == "score":
        jobs = []
        for item in staged:
            jobs.append({
                "stem": item["stem"], "rep": 1, "path": item["path"],
                "out": item["path"], "seed": None, "cpu": s["cpu"] or 0,
            })
        jobs = run_parallel(ctx, jobs)
    elif engine == "gpu" and s["engine"] == "batch":
        jobs = run_native_batch_gpu(ctx, staged)
    elif engine == "vina" and s["engine"] == "batch" and modern:
        jobs = run_native_batch_vina(ctx, staged)
    else:
        jobs = []
        for item in staged:
            for rep in range(1, s["replicates"] + 1):
                if engine == "gpu":
                    dock_dir = out_dir / "docking" if s["replicates"] == 1 \
                        else out_dir / ("docking" + os.sep + "rep%d" % rep)
                    jobs.append({
                        "stem": item["stem"], "rep": rep,
                        "path": item["path"],
                        "dock_dir": str(dock_dir),
                        "out": str(dock_dir /
                                   ("%s_out.pdbqt" % item["stem"])),
                        "seed": seed_for_replicate(s["seed"], rep),
                        "cpu": 1,
                    })
                else:
                    suffix = "_rep%d" % rep if s["replicates"] > 1 else ""
                    jobs.append({
                        "stem": item["stem"], "rep": rep,
                        "path": item["path"],
                        "out": str(out_dir / ("%s%s.pdbqt"
                                              % (item["stem"], suffix))),
                        "seed": seed_for_replicate(s["seed"], rep),
                        "cpu": 1,
                    })
        jobs = run_parallel(ctx, jobs)

    wall_time = time.time() - started
    failed = [j for j in jobs
              if not j.get("poses") and j.get("score") is None]
    failed_ids = {id(j) for j in failed}
    ok_jobs = [j for j in jobs if id(j) not in failed_ids]
    info("Runs finished: %d ok, %d failed (%.1f s)"
         % (len(ok_jobs), len(failed), wall_time))
    if failed:
        warn("Failed jobs (see the logs folder for details):")
        for j in failed[:10]:
            print("  - %s rep%d" % (j["stem"], j["rep"]))
        if len(failed) > 10:
            print("    ... and %d more" % (len(failed) - 10))

    # ---- pose RMSD (vs input ligand / across replicates) --------------------
    n_rmsd, n_pose_jobs = annotate_jobs_rmsd(jobs)
    if n_pose_jobs:
        info("Pose RMSD computed for %d of %d job output(s) "
             "(in-place, heavy atoms; AutoDock-GPU reports its own "
             "reference RMSD when available)"
             % (n_rmsd, n_pose_jobs))

    # ---- aggregate and report -------------------------------------------------
    rows = aggregate_results(jobs, s["temperature"], s["hit_cutoff"])

    # ---- interaction analysis (pure Python) ----------------------------------
    analysis = None
    if mode != "score" and s.get("interactions", True):
        if s.get("receptor") and Path(s["receptor"]).is_file():
            info("Analyzing protein-ligand interactions (best poses, "
                 "replicate persistence, pocket hotspots) ...")
            try:
                analysis = run_interaction_analysis(s, jobs, rows, out_dir)
            except Exception as exc:
                warn("Interaction analysis failed (%s: %s) - the reports "
                     "continue without the interaction columns."
                     % (type(exc).__name__, exc))
                analysis = None
        else:
            info("Interaction analysis skipped: no receptor PDBQT "
                 "available (needed to map poses onto residues).")
    attach_interaction_summaries(rows, analysis)

    meta = {
        "run_id": datetime.now().strftime("%Y%m%d_%H%M%S"),
        "date": datetime.now().isoformat(timespec="seconds"),
        "mode": {"vs": "virtual screening (library)",
                 "single": "single ligand",
                 "score": "score only (rescoring)",
                 "cli": "cli"}[mode],
        "engine": "%s - %s" % (ENGINE_LABEL[engine],
                               "score-only" if mode == "score"
                               else s["engine"]),
        "engine_path": exe,
        "engine_version": engine_info.version_str or "unknown",
        "vina_path": exe if engine == "vina" else "",
        "vina_version": (engine_info.version_str or "unknown")
        if engine == "vina" else "",
        "gpu_path": exe if engine == "gpu" else "",
        "gpu_version": (engine_info.version_str or "unknown")
        if engine == "gpu" else "",
        "replicates_requested": s["replicates"],
        "ligands": n_ligands,
        "jobs_ok": len(ok_jobs),
        "jobs_failed": len(failed),
        "wall_time_s": round(wall_time, 2),
        "platform": "%s / Python %s" % (platform.platform(),
                                        platform.python_version()),
        "hit_cutoff": s["hit_cutoff"],
        "temperature_K": s["temperature"],
        "interaction_analysis": bool(analysis),
    }

    print_ranking_console(rows, s, mode)
    print_interactions_console(analysis, s, rows)
    # every writer is individually guarded: a read-only out_dir or a
    # full disk must not abort the remaining reports after a whole
    # screening has docked successfully
    csv_ranked = csv_poses = csv_inter = None
    try:
        csv_ranked, csv_poses, csv_inter = write_csv_reports(
            out_dir, rows, jobs, mode, s["temperature"], analysis)
    except Exception as exc:
        warn("CSV reports failed (%s: %s)" % (type(exc).__name__, exc))
    xlsx_path = None
    try:
        xlsx_path = write_xlsx_report(out_dir, rows, jobs, s, mode, meta,
                                      analysis)
    except Exception as exc:
        warn("XLSX report failed (%s: %s)" % (type(exc).__name__, exc))
    manifest_path = None
    try:
        manifest_path = write_manifest(out_dir, s, jobs, rows, meta)
    except Exception as exc:
        warn("Manifest failed (%s: %s)" % (type(exc).__name__, exc))
    commands_path = None
    try:
        commands_path = write_commands_file(out_dir, jobs, engine)
    except Exception as exc:
        warn("Commands file failed (%s: %s)" % (type(exc).__name__, exc))
    png_path = None
    if s.get("charts", True):
        try:
            png_path = write_chart_png(out_dir, rows, s, mode)
        except Exception as exc:
            warn("Chart image failed (%s: %s)" % (type(exc).__name__, exc))
    int_png_path = None
    if s.get("charts", True) and analysis:
        try:
            int_png_path = write_interactions_png(out_dir, analysis, s)
        except Exception as exc:
            warn("Interaction chart image failed (%s: %s)"
                 % (type(exc).__name__, exc))

    # ---- receptor+ligand complex export (.pdb) ------------------------------
    complex_dir = None
    complex_files = []
    if mode != "score" and s.get("export_complexes", True):
        complex_dir = s.get("complex_dir") or str(out_dir / "complexes")
        info("Exporting receptor-ligand complexes (.pdb) to %s"
             % complex_dir)
        try:
            complex_files = export_all_complexes(s, jobs, rows,
                                                 complex_dir,
                                                 analysis=analysis)
        except Exception as exc:
            warn("Complex export failed (%s: %s)"
                 % (type(exc).__name__, exc))
        if complex_files:
            ok("%d complex file(s) written (open them in PyMOL, LigPlot+,"
               " Discovery Studio or PLIP)" % len(complex_files))
        else:
            warn("No complex file could be exported.")

    # ---- LigPlot-style SVG diagrams (one per ligand) -------------------------
    ligplot_files = []
    if mode != "score" and analysis and s.get("ligplots", True) and rows:
        ligplot_dir = s.get("ligplot_dir") or str(out_dir / "ligplots")
        s_lig = dict(s)
        s_lig["_ligand_jobs"] = jobs
        try:
            ligplot_files, ligplot_dir = write_all_ligplots(
                s_lig, analysis, ligplot_dir, rows=rows)
        except Exception as exc:
            warn("LigPlot diagrams failed (%s: %s)"
                 % (type(exc).__name__, exc))

    print()
    hr()
    ok("Reports written:")
    for p in (xlsx_path, csv_ranked, csv_poses, csv_inter, manifest_path,
              commands_path):
        if p:
            print("  - " + p)
    if png_path:
        print("  - " + png_path)
    if int_png_path:
        print("  - " + int_png_path)
    if complex_files:
        print("  - %s (%d receptor-ligand complex .pdb files)"
              % (complex_dir, len(complex_files)))
    if ligplot_files:
        print("  - %s (%d LigPlot-style .svg diagram%s, one per ligand)"
              % (ligplot_dir, len(ligplot_files),
                 "" if len(ligplot_files) == 1 else "s"))
    print("  - %s (per-job logs)" % log_dir)
    if s["hit_cutoff"] is None:
        info("Tip: add --hit-cutoff -7.0 (or set it in the wizard) to flag "
             "early hits automatically.")

    persist_last_settings(config, s)
    if not rows:
        return 4
    return 0


def _rep_number_of(rel_parts):
    """
    Replicate number encoded in a path like .../docking/rep3/x.pdbqt
    (any nesting depth); None when no repN folder is present.
    """
    for part in rel_parts[:-1]:
        m = re.match(r"^rep(\d+)$", part)
        if m:
            return int(m.group(1))
    return None


def report_only(out_dir, s):
    """
    Re-parse the outputs of a previous run inside *out_dir* (Vina PDBQT
    poses and/or AutoDock-GPU DLG files) and regenerate all reports.
    """
    out_dir = Path(out_dir)
    if not out_dir.is_dir():
        err("Not a directory: %s" % out_dir)
        return 2
    jobs = []
    # staged (input) ligands carry the real molecular weight: prefer them
    # over the pose files when re-computing reports
    staged_map = {}
    prep_dir = out_dir / "prepared_ligands"
    if prep_dir.is_dir():
        for p in prep_dir.glob("*.pdbqt"):
            staged_map[p.stem] = str(p)
    for entry in sorted(out_dir.rglob("*.pdbqt")):
        rel = entry.relative_to(out_dir)
        if rel.parts and rel.parts[0] in ("prepared_ligands", "logs",
                                          "maps"):
            continue
        # replicate folders can sit at ANY depth (Vina batch writes
        # <out>/repN/..., the GPU parallel engine <out>/docking/repN/...)
        rep_dir = _rep_number_of(rel.parts)
        stem = entry.stem
        m = re.match(r"^(.*)_rep(\d+)$", stem)
        if m:
            stem, rep = m.group(1), int(m.group(2))
        elif rep_dir is not None:
            rep = rep_dir
        else:
            rep = 1
        # engine output suffixes (_out, _instanceN) are never part of
        # the ligand name; strip them unless the stem itself matches a
        # staged input (a ligand legitimately named *_out keeps it)
        stripped = re.sub(r"_instance\d+$", "", re.sub(r"_out$", "", stem))
        if stripped != stem and stem not in staged_map:
            stem = stripped
        poses = parse_vina_pdbqt(entry)
        if not poses:
            continue
        jobs.append({"stem": stem, "rep": rep,
                     "path": staged_map.get(stem, str(entry)),
                     "ligand_in": staged_map.get(stem, ""),
                     "out": str(entry), "seed": None, "cpu": 0, "rc": 0,
                     "poses": poses, "score": None, "log": "",
                     "cmd": []})
    # AutoDock-GPU: parse the .dlg logs too
    for entry in sorted(out_dir.rglob("*.dlg")):
        poses, ranking = parse_dlg(entry)
        if not poses:
            continue
        rel = entry.relative_to(out_dir)
        rep = 1
        rep_dir = _rep_number_of(rel.parts)
        if rep_dir is not None:
            rep = rep_dir
        stem = re.sub(r"_out$", "", entry.stem)
        pose_out = entry.with_name("%s_out.pdbqt" % entry.stem)
        if poses and not pose_out.exists():
            # the DLG was never converted to PDBQT (an interrupted run, or
            # the extracted file was deleted): extract the models NOW so
            # the regenerated datasets, interaction analysis and LigPlot
            # diagrams carry the full information instead of silently
            # dropping the ligand (its RMSD-vs-input stays blank because
            # no input ligand is available, exactly as documented)
            extract_dlg_pose_pdbqt(str(entry), str(pose_out))
        # molecular weight / heavy atoms come from the staged input when
        # available; else from the extracted pose (the DLG itself has no
        # plain ATOM lines, so it would leave the LE/MW columns blank)
        default_src = str(pose_out) if pose_out.exists() else str(entry)
        jobs.append({"stem": stem, "rep": rep,
                     "path": staged_map.get(stem, default_src),
                     "ligand_in": staged_map.get(stem, ""),
                     "out": str(pose_out) if pose_out.exists() else "",
                     "seed": None, "cpu": 0, "rc": 0,
                     "poses": [(p["energy"], None, None) for p in poses],
                     "pose_runs": [p["run"] for p in poses],
                     "dlg_ranking": ranking, "score": None,
                     "log": str(entry), "cmd": [],
                     "dlg": str(entry)})
    if not jobs:
        err("No output files (Vina REMARK VINA RESULT / AutoDock-GPU .dlg) "
            "found in %s" % out_dir)
        return 2
    # duplicate (ligand, replicate) outputs (e.g. a root-level file of an
    # old run next to a rep1/ copy of the same job) would silently count
    # twice in the replicate statistics: keep the first occurrence of
    # each pair and warn, exactly like the interaction analysis does
    seen_sr = {}
    uniq_jobs = []
    for job in jobs:
        key = (job["stem"], job["rep"])
        if key in seen_sr:
            warn("duplicate output for %s (replicate %s) ignored: %s "
                 "(using %s)" % (job["stem"], job["rep"],
                                 job.get("out") or job.get("log", ""),
                                 seen_sr[key] or "<the first one found>"))
            continue
        seen_sr[key] = job.get("out") or ""
        uniq_jobs.append(job)
    jobs = uniq_jobs
    # the engine that produced these outputs (DLGs => AutoDock-GPU)
    if any(j.get("dlg") for j in jobs):
        s = dict(s)
        s["engine_sel"] = "gpu"
    # recover the receptor (and analysis switches) from the run manifest
    # so --report-only can regenerate the interaction reports too
    manifest_path = out_dir / "run_manifest.json"
    if not s.get("receptor") and manifest_path.is_file():
        try:
            with open(str(manifest_path), "r", encoding="utf-8") as fh:
                stored = json.load(fh)
            settings = stored.get("settings") or {}
            # "is not None" (not truthiness): False switches saved in the
            # manifest must stay False instead of being re-enabled
            for key in ("receptor", "flex", "interactions",
                        "export_complexes", "complex_dir", "ligplots",
                        "ligplot_dir", "charts"):
                if settings.get(key) is not None:
                    s[key] = settings[key]
            s.setdefault("interactions", True)
        except Exception as exc:
            warn("Could not read %s (%s: %s) - regenerating without "
                 "the stored settings." % (manifest_path.name,
                                            type(exc).__name__, exc))
    # the per-job seeds and engine commands are NOT embedded in the
    # pose files, but the manifest stores them: recover both so the
    # regenerated datasets carry the same information as the original
    # run (Seed column of all_poses.csv, vina_commands.txt)
    if manifest_path.is_file():
        try:
            with open(str(manifest_path), "r", encoding="utf-8") as fh:
                stored = json.load(fh)
            seed_map = {}
            cmd_map = {}
            for j in stored.get("jobs", []):
                key = (j.get("ligand"), j.get("replicate"))
                if j.get("seed") is not None:
                    seed_map[key] = j["seed"]
                if j.get("command"):
                    cmd_map[key] = j["command"]
            for job in jobs:
                key = (job["stem"], job["rep"])
                if job.get("seed") is None and key in seed_map:
                    job["seed"] = seed_map[key]
                if not job.get("cmd") and key in cmd_map:
                    job["cmd"] = cmd_map[key]
        except Exception as exc:
            warn("Could not recover the seeds/commands from %s (%s)"
                 % (manifest_path.name, exc))
    n_rmsd, n_pose_jobs = annotate_jobs_rmsd(jobs)
    if n_pose_jobs and n_rmsd < n_pose_jobs:
        info("Pose RMSD available for %d of %d job output(s); the rest "
             "keep blank RMSD columns (input ligand PDBQT not found or "
             "atom-count mismatch)." % (n_rmsd, n_pose_jobs))
    rows = aggregate_results(jobs, s["temperature"], s["hit_cutoff"])
    analysis = None
    if s.get("interactions", True) and s.get("receptor") and \
            Path(s["receptor"]).is_file():
        try:
            analysis = run_interaction_analysis(s, jobs, rows, out_dir)
        except Exception as exc:
            warn("Interaction analysis failed (%s: %s)"
                 % (type(exc).__name__, exc))
    elif s.get("interactions", True):
        info("Interaction analysis skipped: no receptor PDBQT available "
             "(pass --receptor, or keep the run_manifest.json of the "
             "original run in the folder).")
    attach_interaction_summaries(rows, analysis)
    meta = {
        "run_id": datetime.now().strftime("%Y%m%d_%H%M%S"),
        "date": datetime.now().isoformat(timespec="seconds"),
        "mode": "report regeneration (--report-only)",
        "engine": ENGINE_LABEL[s["engine_sel"]],
        "ligands": len({j["stem"] for j in jobs}),
        "jobs": len(jobs),
        "platform": "%s / Python %s" % (platform.platform(),
                                        platform.python_version()),
        "hit_cutoff": s["hit_cutoff"],
        "temperature_K": s["temperature"],
        "interaction_analysis": bool(analysis),
    }
    print_ranking_console(rows, s, "dock")
    print_interactions_console(analysis, s, rows)
    # every writer is individually guarded (like execute_run): one
    # read-only folder or a full disk must not abort the remaining
    # regenerated reports
    try:
        write_csv_reports(out_dir, rows, jobs, "dock", s["temperature"],
                          analysis)
    except Exception as exc:
        warn("CSV reports failed (%s: %s)" % (type(exc).__name__, exc))
    try:
        write_xlsx_report(out_dir, rows, jobs, s, "dock", meta, analysis)
    except Exception as exc:
        warn("XLSX report failed (%s: %s)" % (type(exc).__name__, exc))
    try:
        write_manifest(out_dir, s, jobs, rows, meta)
    except Exception as exc:
        warn("Manifest failed (%s: %s)" % (type(exc).__name__, exc))
    if any(j.get("cmd") for j in jobs):
        # commands recovered from the manifest: keep the exact engine
        # command lines in the regenerated dataset as well
        try:
            write_commands_file(out_dir, jobs, s["engine_sel"])
        except Exception as exc:
            warn("Commands file failed (%s: %s)" % (type(exc).__name__,
                                                    exc))
    if s.get("charts", True):
        try:
            write_chart_png(out_dir, rows, s, "dock")
        except Exception as exc:
            warn("Chart image failed (%s: %s)" % (type(exc).__name__, exc))
        if analysis:
            try:
                write_interactions_png(out_dir, analysis, s)
            except Exception as exc:
                warn("Interaction chart image failed (%s: %s)"
                     % (type(exc).__name__, exc))
    if analysis and s.get("export_complexes", True):
        complex_dir = s.get("complex_dir") or str(out_dir / "complexes")
        try:
            export_all_complexes(s, jobs, rows, complex_dir,
                                 analysis=analysis)
        except Exception as exc:
            warn("Complex export failed (%s: %s)"
                 % (type(exc).__name__, exc))
    if analysis and rows and s.get("ligplots", True):
        s2 = dict(s)
        s2["_ligand_jobs"] = jobs
        try:
            files, _ldir = write_all_ligplots(
                s2, analysis,
                s.get("ligplot_dir") or str(out_dir / "ligplots"),
                rows=rows)
            if not files:
                warn("No LigPlot-style diagram could be regenerated.")
        except Exception as exc:
            warn("LigPlot diagrams failed (%s: %s)"
                 % (type(exc).__name__, exc))
    ok("Reports regenerated in %s" % out_dir)
    return 0
def show_splash(config=None, quiet=False):
    """Logo + the essential 'engines must exist' notice + detection status."""
    print()
    print_logo()
    print()
    panel("BEFORE YOU START", [
        "adtX-Manager is a front-end: the docking engines are NOT bundled",
        "with it. To dock you need one of these programs installed",
        "somewhere on this computer:",
        "",
        "  " + C.bold("AutoDock Vina") + "    https://github.com/"
        "ccsb-scripps/AutoDock-Vina/releases",
        "",
        "  " + C.bold("AutoDock-GPU") + "   https://github.com/forlilab/"
        "AutoDock-GPU",
        "               (the GPU engine also needs 'autogrid')",
        "",
        "adtX-Manager will try to find them automatically (PATH, common",
        "folders, VINA_EXE / AUTODOCK_GPU_EXE environment variables), or",
        "you can point to them from the wizard / CLI.",
    ])
    if not quiet and config is not None:
        try:
            # NOTE: resolve_vina/resolve_gpu return the TUPLE (None, None)
            # when nothing is found - a truthy value! Checking the tuple
            # itself used to raise AttributeError on None.label() inside
            # this try-block, silently erasing the whole engine-status
            # section (both the found AND the not-found lines).
            vina = resolve_vina(config)
            gpu = resolve_gpu(config)
            print()
            print("  " + C.bold("Engines detected on this computer:"))
            if vina and vina[1]:
                ok("AutoDock Vina: %s" % vina[1].label())
            else:
                print(C.yellow("  [--]  AutoDock Vina: not found "
                               "(optional if you use AutoDock-GPU)"))
            if gpu and gpu[1]:
                ok("AutoDock-GPU: %s" % gpu[1].label())
            else:
                print(C.yellow("  [--]  AutoDock-GPU: not found "
                               "(optional if you use AutoDock Vina)"))
        except Exception:
            pass
    if not quiet:
        print()
        print("If you use these programs in your work, please cite:")
        print()
        for line in (CITATION_VINA_ORIGINAL, CITATION_GPU):
            print("  " + C.dim(line))
        print()


def print_settings_summary(s, mode):
    engine = s.get("engine_sel", "vina")
    rule()
    label = {"vs": "VIRTUAL SCREENING RUN", "single": "SINGLE LIGAND RUN",
             "score": "RESCORING RUN (score only)",
             "cli": "COMMAND-LINE RUN"}[mode]
    print("  " + C.bold(label) + "  " +
          C.dim("· engine: %s" % ENGINE_LABEL[engine]))
    rule()
    rows = [
        ("Engine", ENGINE_LABEL[engine]),
        ("Receptor (PDBQT)", s["receptor"] or "-"),
        ("Flexible residues (PDBQT)", s["flex"] or "-"),
        ("Affinity maps", s["maps"] or ("computed by autogrid (GPU)"
                                        if engine == "gpu" else "-")),
        ("Ligand", s["ligand"] or "-"),
        ("Ligands folder", s["ligands_dir"] or "-"),
        ("Output folder", s["out_dir"] or "adt_output"),
        ("Grid center (x, y, z)", "(%.2f, %.2f, %.2f)"
         % (s["center_x"], s["center_y"], s["center_z"])),
        ("Grid size (x, y, z)", "(%.2f, %.2f, %.2f)"
         % (s["size_x"], s["size_y"], s["size_z"])),
    ]
    if engine == "vina":
        rows += [
            ("Scoring function", s["scoring"]),
            ("Exhaustiveness", s["exhaustiveness"]),
            ("Poses (num_modes)", s["num_modes"]),
            ("Min RMSD / energy range", "%g / %g" % (s["min_rmsd"],
                                                    s["energy_range"])),
            ("Max evals", s["max_evals"] or "heuristic"),
        ]
    else:
        rows += [
            ("GPU: LGA runs (nrun)", s["gpu_nrun"]),
            ("GPU: local search", "%s, %d it." % (s["gpu_lsmet"],
                                                 s["gpu_lsit"])),
            ("GPU: population size", s["gpu_psize"]),
            ("GPU: heuristics / autostop", "%s / %s"
             % (s["gpu_heuristics"], s["gpu_autostop"])),
            ("GPU: device number", s["gpu_devnum"]),
            ("GPU: nev / ngen (0 = default)", "%s / %s"
             % (s["gpu_nev"], s["gpu_ngen"])),
        ]
    rows += [
        ("Seed", s["seed"] if s["seed"] else "0 (random)"),
        ("Replicates per ligand", s["replicates"]),
        ("CPU cores", s["cpu"] if s["cpu"] else "all"),
        ("Engine (processes)", "score-only" if mode == "score"
         else s["engine"]),
        ("Hit cutoff", "%g kcal/mol" % s["hit_cutoff"]
         if s["hit_cutoff"] is not None else "none"),
        ("Temperature (Ki)", "%g K" % s["temperature"]),
        ("Charts", "yes" if s.get("charts", True) else "no"),
        ("Interaction analysis",
         "on" if s.get("interactions", True) else "off"),
        ("Complex export (.pdb)",
         s.get("complex_dir") or "<out>/complexes"
         if s.get("export_complexes", True) else "off"),
        ("LigPlot diagrams (.svg, one per ligand)",
         s.get("ligplot_dir") or "<out>/ligplots"
         if s.get("ligplots", True) else "off"),
    ]
    print_kv(rows)

def ask_analysis_outputs(s):
    """
    Ask where the analysis exports should live (interactive runs).

    The user chooses BOTH the folder name and its location on the
    computer for the receptor+ligand complexes (.pdb) and the LigPlot-
    style diagrams (.svg, one per ligand). Non-interactive runs fall
    back to <out_dir>/
    complexes and <out_dir>/ligplots, or the --complex-dir / --ligplot-dir
    values.
    """
    print()
    rule("ANALYSIS OUTPUTS")
    s["interactions"] = ask_yes_no(
        "Analyze protein-ligand interactions (H-bonds, hydrophobic, salt "
        "bridges, pi-pi, ...) of the docked poses?", True)
    if not s["interactions"]:
        s["export_complexes"] = False
        s["ligplots"] = False
        return

    s["export_complexes"] = ask_yes_no(
        "Export receptor+ligand complexes (.pdb, one per ligand's best "
        "pose - opens in PyMOL / LigPlot+ / PLIP)?", True)
    if s["export_complexes"]:
        base = clean_path(ask(
            "Folder location where the complexes folder will be created",
            s["out_dir"] or "adt_output"))
        name = ask("Folder name for the complexes",
                   "complexes").strip() or "complexes"
        s["complex_dir"] = str(Path(base) / name)

    s["ligplots"] = ask_yes_no(
        "Generate LigPlot-style vector diagrams (.svg, one per ligand, "
        "each one the GLOBAL analysis of that ligand - consensus of ALL "
        "its replicates, persistence colors)?",
        True)
    if s["ligplots"]:
        base = clean_path(ask(
            "Folder location where the ligplot folder will be created",
            s["out_dir"] or "adt_output"))
        name = ask("Folder name for the ligplot", "ligplots").strip() \
            or "ligplots"
        s["ligplot_dir"] = str(Path(base) / name)


def ask_run_params(s):
    engine = s.get("engine_sel", "vina")
    if engine == "gpu":
        print(C.dim("  AutoDock-GPU uses the AutoDock4 scoring function; the"))
        print(C.dim("  search is controlled with LGA parameters."))
        s["gpu_nrun"] = ask_int(
            "LGA runs per ligand (nrun; 20 = default, raise for tricky "
            "pockets - plays a role similar to Vina's exhaustiveness)",
            s["gpu_nrun"], lo=1)
    else:
        s["scoring"] = ask_choice(
            "Scoring function", ["vina", "vinardo", "ad4"], s["scoring"])
        if s["scoring"] == "ad4" and not s["maps"]:
            print("  note: ad4 requires precomputed affinity maps "
                  "(option 5 in the main menu)")
        s["exhaustiveness"] = ask_int(
            "Exhaustiveness (search depth; 8 = default, 16-32 for "
            "thorough screens)", s["exhaustiveness"], lo=1)
        s["num_modes"] = ask_int("Number of poses to write (num_modes)",
                                 s["num_modes"], lo=1)
    s["seed"] = ask_int("Random seed (0 = different random numbers each "
                        "run; explicit seed = reproducible runs)",
                        s["seed"], lo=0)
    s["replicates"] = ask_int(
        "Independent replicates per ligand (N docking runs; the report "
        "gives mean +/- SD, SEM, 95%% CI - 1 = no statistics)",
        s["replicates"], lo=1)
    s["cpu"] = ask_int("CPU cores to use (0 = all detected)", s["cpu"],
                       lo=0)
    s["hit_cutoff"] = ask_float_opt(
        "Early-hit cutoff in kcal/mol (best affinity <= cutoff is flagged "
        "as HIT; empty = none)", s["hit_cutoff"])
    if ask_yes_no("Configure advanced options (weights, GPU LGA settings, "
                  "min_rmsd, spacing, engine, ...)?", False):
        params_menu(s)


def ask_float_opt(prompt, default):
    raw = ask("%s" % prompt,
              "" if default is None else "%g" % default)
    raw = raw.strip()
    if raw == "":
        return None
    try:
        return float(raw)
    except ValueError:
        warn("Not a number; using no cutoff.")
        return None


def ask_grid(s):
    print(C.dim("  Tip: center the box on the binding site; 20-30 A per "
                "side is usually enough"))
    print(C.dim("  for a pocket (Jaghoori et al. 2016 used 18-66 A boxes). "
                "The same box is"))
    print(C.dim("  used by AutoDock-GPU maps (npts = size / 0.375)."))
    for axis in ("x", "y", "z"):
        s["center_" + axis] = ask_float("Center %s (A)" % axis,
                                        s["center_" + axis])
    for axis in ("x", "y", "z"):
        s["size_" + axis] = ask_float("Size %s (A)" % axis,
                                      s["size_" + axis], lo=1.0)


PARAM_GROUPS = [
    ("Inputs", [
        ("receptor", "Rigid receptor PDBQT", "path"),
        ("flex", "Flexible residues PDBQT (optional)", "path"),
        ("maps", "Affinity maps (.maps.fld) (optional)", "path"),
        ("ligand", "Single ligand PDBQT", "path"),
        ("ligands_dir", "Ligands folder (library)", "dir"),
        ("out_dir", "Output folder", "out"),
    ]),
    ("Engine and search space", [
        ("engine_sel", "Docking engine (vina/gpu)", "engine_sel"),
        ("center_x", "Grid center X (A)", "float"),
        ("center_y", "Grid center Y (A)", "float"),
        ("center_z", "Grid center Z (A)", "float"),
        ("size_x", "Grid size X (A)", "float"),
        ("size_y", "Grid size Y (A)", "float"),
        ("size_z", "Grid size Z (A)", "float"),
    ]),
    ("AutoDock Vina search and output", [
        ("scoring", "Scoring function (vina/vinardo/ad4)", "choice"),
        ("exhaustiveness", "Exhaustiveness", "int"),
        ("num_modes", "Poses to write (num_modes)", "int"),
        ("min_rmsd", "Minimum RMSD between poses", "float"),
        ("energy_range", "Max energy range of output poses", "float"),
        ("max_evals", "Max evaluations per MC run (0 = heuristic)", "int"),
    ]),
    ("AutoDock-GPU LGA search", [
        ("gpu_nrun", "LGA runs (nrun)", "int"),
        ("gpu_lsmet", "Local search method (ad/sw)", "lsmet"),
        ("gpu_lsit", "Local search iterations", "int"),
        ("gpu_psize", "Population size", "int"),
        ("gpu_nev", "Max evaluations (0 = heuristics)", "int"),
        ("gpu_ngen", "Max generations (0 = default)", "int"),
        ("gpu_heuristics", "Heuristics (1 = yes, 0 = no)", "int"),
        ("gpu_autostop", "Autostop convergence (1/0)", "int"),
        ("gpu_devnum", "OpenCL/Cuda device number (1-based)", "int"),
    ]),
    ("Reproducibility and performance", [
        ("seed", "Random seed (0 = random)", "int"),
        ("cpu", "CPU cores (0 = all)", "int"),
        ("spacing", "Grid spacing (A, 0.375 default)", "float"),
        ("verbosity", "Vina verbosity (0/1/2)", "int"),
        ("force_even_voxels", "Force even voxels", "bool"),
        ("engine", "Process engine (parallel/batch)", "engine"),
        ("autobox", "Autobox when rescoring", "bool"),
    ]),
    ("Virtual screening statistics and charts", [
        ("replicates", "Replicates per ligand", "int"),
        ("hit_cutoff", "Hit cutoff kcal/mol (empty = none)", "hitcutoff"),
        ("top", "Rows shown in console ranking", "int"),
        ("temperature", "Temperature for Ki (K)", "float"),
        ("charts", "Generate charts (xlsx + png)", "bool"),
    ]),
    ("Interaction analysis and exports", [
        ("interactions", "Analyze receptor-ligand interactions", "bool"),
        ("export_complexes", "Export complexes (.pdb)", "bool"),
        ("complex_dir", "Complexes folder (empty = <out>/complexes)",
         "out"),
        ("ligplots", "Generate LigPlot-style SVG", "bool"),
        ("ligplot_dir", "LigPlot folder (empty = <out>/ligplots)", "out"),
    ]),
]


def params_menu(s):
    while True:
        print()
        rule("PARAMETERS (press Enter to keep the current value)")
        for i, (group, items) in enumerate(PARAM_GROUPS, 1):
            print("  %d) %s" % (i, group))
        print("  %d) Scoring function weights (Vina)"
              % (len(PARAM_GROUPS) + 1))
        print("  0) Back")
        choice = ask("Choose a group", "0")
        if choice == "0":
            return
        try:
            idx = int(choice)
        except ValueError:
            continue
        if 1 <= idx <= len(PARAM_GROUPS):
            group, items = PARAM_GROUPS[idx - 1]
            print()
            rule(group)
            for key, label, kind in items:
                current = s[key]
                if kind == "path":
                    if key == "receptor":
                        s[key] = ask_path(label, current)
                    else:
                        raw = clean_path(ask(
                            "%s (empty = none)" % label,
                            current if current else None))
                        s[key] = raw
                        if raw and key in ("receptor", "flex", "maps") \
                                and not Path(raw).is_file():
                            warn("File does not exist (kept anyway): %s"
                                 % raw)
                elif kind == "dir":
                    raw = clean_path(ask("%s (empty = none)" % label,
                                         current if current else None))
                    s[key] = raw
                elif kind == "out":
                    s[key] = clean_path(ask(label, current or "adt_output"))
                elif kind == "float":
                    s[key] = ask_float(label, current)
                elif kind == "int":
                    s[key] = ask_int(label, current)
                elif kind == "choice":
                    s[key] = ask_choice(label, ["vina", "vinardo", "ad4"],
                                        current)
                elif kind == "lsmet":
                    s[key] = ask_choice(label, ["ad", "sw"], current)
                elif kind == "engine_sel":
                    s[key] = ask_choice(
                        label + " (gpu needs autogrid for the maps)",
                        ["vina", "gpu"], current)
                elif kind == "bool":
                    s[key] = ask_yes_no(label, bool(current))
                elif kind == "engine":
                    s[key] = ask_choice(
                        label + " (parallel = one engine process per "
                        "ligand, batch = engine-native batch mode)",
                        ["parallel", "batch"], current)
                elif kind == "hitcutoff":
                    s[key] = ask_float_opt(label, current)
        elif idx == len(PARAM_GROUPS) + 1:
            weights_menu(s)


def weights_menu(s):
    while True:
        print()
        print("  Which scoring function weights do you want to edit?")
        print("  1) vina")
        print("  2) vinardo")
        print("  3) ad4")
        print("  0) Back")
        choice = ask("Choose", "0")
        if choice == "0":
            return
        names = {"1": ("w_vina", "vina"), "2": ("w_vinardo", "vinardo"),
                 "3": ("w_ad4", "ad4")}.get(choice)
        if not names:
            continue
        key, sf = names
        print()
        rule("%s weights (defaults in brackets)" % sf)
        for wname, wdefault in sorted(DEFAULT_WEIGHTS[sf].items()):
            s[key][wname] = ask_float("weight_%s" % wname,
                                      s[key].get(wname, wdefault))
def wizard_engine_setup(config, engine=None):
    """Detect / select the docking engine executable(s)."""
    if engine is None:
        print()
        rule("DOCKING ENGINES")
        print("  1) AutoDock Vina")
        print("  2) AutoDock-GPU (also needs 'autogrid')")
        engine = ask_choice("Which engine do you want to configure",
                            ["vina", "gpu"], "vina")
    label = ENGINE_LABEL[engine]
    cfg_key = "vina_path" if engine == "vina" else "gpu_path"
    verify = verify_vina if engine == "vina" else verify_gpu
    detect = detect_vina_candidates if engine == "vina" \
        else detect_gpu_candidates
    urls = {
        "vina": "https://github.com/ccsb-scripps/AutoDock-Vina/releases",
        "gpu": "https://github.com/forlilab/AutoDock-GPU",
    }
    print()
    rule("%s EXECUTABLE" % label.upper())
    if config.get(cfg_key):
        info("Saved path: %s" % config[cfg_key])
    print("  Scanning PATH, common install folders and the environment ...")
    candidates = detect(config)
    if not candidates:
        warn("No %s executable detected." % label)
        print("  Get it for your system at:")
        print("    " + urls[engine])
        print("  then re-run this option, or type the path below.")
        manual = ask_path("Path to the executable", "",
                          kind="any", must_exist=False)
        if not manual:
            return None, None
        info_obj = verify(manual)
        if info_obj is None:
            err("That file is not a working %s binary." % label)
            return None, None
        path = str(Path(manual).resolve())
        if ask_yes_no("Remember this path for future sessions?", True):
            config[cfg_key] = path
            save_config(config)
            ok("Saved to %s" % config_path())
        ok("Using: %s" % info_obj.label())
        return path, info_obj
    while True:
        print()
        print("  Available %s executables:" % label)
        # NOTE: cand_path/cand_info - a bare 'info' here would shadow the
        # module-level info() printer and crash the "Saved path:" line
        # above with UnboundLocalError whenever a path is already saved
        for i, (cand_path, cand_info) in enumerate(candidates, 1):
            mark = C.green("[saved]") if config.get(cfg_key) == cand_path \
                else ""
            print("  %d) %s %s" % (i, cand_info.label(), mark))
        print("  s) scan again   m) type a path manually   "
              "c) clear the saved path   0) back")
        choice = ask("Choose the executable to use", "1")
        if choice == "0":
            return None, None
        if choice in ("s", "S"):
            candidates = detect(config)
            if not candidates:
                warn("Still nothing found.")
            continue
        if choice in ("m", "M"):
            manual = ask_path("Path to the executable", "",
                              kind="any", must_exist=False)
            if not manual:
                continue
            info_obj = verify(manual)
            if info_obj is None:
                err("Not a working %s binary." % label)
                continue
            path = str(Path(manual).resolve())
            if ask_yes_no("Remember this path for future sessions?", True):
                config[cfg_key] = path
                save_config(config)
                ok("Saved to %s" % config_path())
            ok("Using: %s" % info_obj.label())
            return path, info_obj
        if choice in ("c", "C"):
            config.pop(cfg_key, None)
            save_config(config)
            warn("Saved path cleared.")
            candidates = detect(config)
            if not candidates:
                warn("No %s executable detected." % label)
                return None, None
            continue
        try:
            idx = int(choice)
        except ValueError:
            warn("Invalid choice.")
            continue
        if not (1 <= idx <= len(candidates)):
            warn("Invalid choice.")
            continue
        # NOTE: keep the name cand_info - a bare 'info' would shadow the
        # module-level info() printer and crash earlier in this function
        # (UnboundLocalError) whenever a saved path is being shown
        path, cand_info = candidates[idx - 1]
        if ask_yes_no("Remember this path for future sessions?", True):
            config[cfg_key] = path
            save_config(config)
            ok("Saved to %s" % config_path())
        ok("Using: %s" % cand_info.label())
        return path, cand_info


def _engine_status(config):
    """One-line status of each engine for menus."""
    out = []
    for engine, cfg_key in (("vina", "vina_path"), ("gpu", "gpu_path")):
        label = ENGINE_LABEL[engine]
        if engine == "vina":
            cands = detect_vina_candidates(config)
        else:
            cands = detect_gpu_candidates(config)
        if cands:
            ver = cands[0][1].version_str or "?"
            out.append("%s: %s" % (label, C.green(ver)))
        else:
            out.append("%s: %s" % (label, C.yellow("not found")))
    return "  ".join(out)


def choose_engine(s, config):
    """The PREVIOUS menu: which engine will drive the docking runs."""
    print()
    rule("DOCKING ENGINE SELECTION")
    vina_ok = bool(detect_vina_candidates(config))
    gpu_ok = bool(detect_gpu_candidates(config))
    choice = ask_menu(
        "WHICH ENGINE?",
        [
            ("vina", "AutoDock Vina",
             "classic, CPU multicore - %s"
             % (C.green("detected") if vina_ok
                else C.yellow("not found"))),
            ("gpu", "AutoDock-GPU",
             "GPU/CUDA/OpenCL acceleration - %s"
             % (C.green("detected") if gpu_ok
                else C.yellow("not found"))),
        ],
        footer="Tip: option 5 in the main menu lets you point to the "
               "binary manually; engines must exist on this computer.",
        prompt="Choose engine")
    if choice == "gpu":
        if not gpu_ok:
            warn("AutoDock-GPU was not detected on this computer.")
            if ask_yes_no("Select/verify the AutoDock-GPU binary now?",
                          True):
                wizard_engine_setup(config, "gpu")
        tools = detect_tools(config)
        if not tools.get("autogrid"):
            warn("AutoDock-GPU also needs 'autogrid' to compute affinity "
                 "maps; it was not detected.")
            print("  Install it from https://github.com/ccsb-scripps/"
                  "autogrid (or `conda install autogrid`),")
            print("  or provide a precomputed .maps.fld when running.")
    else:
        if not vina_ok:
            warn("AutoDock Vina was not detected on this computer.")
            if ask_yes_no("Select/verify the Vina binary now?", True):
                wizard_engine_setup(config, "vina")
    s["engine_sel"] = choice
    ok("Engine: %s" % ENGINE_LABEL[choice])
    return choice


def wizard_vs(s, config):
    print()
    rule("VIRTUAL SCREENING - DOCK A WHOLE LIBRARY")
    engine = s.get("engine_sel", "vina")
    s["ligand"] = ""
    s["receptor"] = ask_path("Rigid receptor PDBQT", s["receptor"],
                             kind="file")
    s["flex"] = clean_path(ask(
        "Flexible residues PDBQT (Enter = none)",
        s["flex"] or None))
    if engine == "gpu" and not s["maps"]:
        tools = detect_tools(config)
        if tools.get("autogrid"):
            info("Affinity maps will be computed automatically with "
                 "autogrid from the box below.")
        else:
            warn("autogrid not found: provide affinity maps below or "
                 "install autogrid.")
            if ask_yes_no("Use a precomputed .maps.fld instead?", False):
                s["maps"] = ask_path("Maps .maps.fld", s["maps"],
                                    kind="file")
    if not s["maps"]:
        ask_grid(s)
    s["ligands_dir"] = ask_path("Folder with the ligands "
                                "(.pdbqt or convertible SDF/MOL2/SMI)",
                                s["ligands_dir"], kind="dir")
    s["out_dir"] = clean_path(ask("Output folder",
                                  s["out_dir"] or "adt_output"))
    ask_run_params(s)
    ask_analysis_outputs(s)
    print_settings_summary(s, "vs")
    if ask_yes_no("\nStart the virtual screening?", True):
        return execute_run(s, "vs", config)
    warn("Cancelled.")
    return 0


def wizard_single(s, config):
    print()
    rule("DOCK A SINGLE LIGAND")
    engine = s.get("engine_sel", "vina")
    s["ligands_dir"] = ""
    s["receptor"] = ask_path("Rigid receptor PDBQT", s["receptor"],
                             kind="file")
    s["flex"] = clean_path(ask("Flexible residues PDBQT (Enter = none)",
                               s["flex"] if s["flex"] else None))
    if engine == "gpu" and not s["maps"]:
        tools = detect_tools(config)
        if tools.get("autogrid"):
            info("Affinity maps will be computed automatically with "
                 "autogrid from the box below.")
        else:
            warn("autogrid not found: provide affinity maps below or "
                 "install autogrid.")
            if ask_yes_no("Use a precomputed .maps.fld instead?", False):
                s["maps"] = ask_path("Maps .maps.fld", s["maps"],
                                    kind="file")
    if not s["maps"]:
        ask_grid(s)
    s["ligand"] = ask_path("Ligand PDBQT (or convertible SDF/MOL2)",
                           s["ligand"], kind="file")
    s["out_dir"] = clean_path(ask("Output folder",
                                  s["out_dir"] or "adt_output"))
    ask_run_params(s)
    ask_analysis_outputs(s)
    print_settings_summary(s, "single")
    if ask_yes_no("\nStart docking?", True):
        return execute_run(s, "single", config)
    warn("Cancelled.")
    return 0


def wizard_score(s, config):
    print()
    rule("RESCORE EXISTING POSES (SCORE ONLY) - AUTODOCK VINA")
    print(C.dim("  Re-scores poses previously produced by Vina (or any "
                "PDBQT with valid"))
    print(C.dim("  AutoDock atom types) without running a new search. "
                "Vina only:"))
    print(C.dim("  AutoDock-GPU always performs a search."))
    s["engine_sel"] = "vina"
    s["receptor"] = ask_path("Rigid receptor PDBQT", s["receptor"],
                             kind="file")
    raw = clean_path(ask("Pose file or folder with poses", s["ligand"]))
    if raw and Path(raw).is_dir():
        s["ligands_dir"] = raw
        s["ligand"] = ""
    else:
        s["ligand"] = raw
        s["ligands_dir"] = ""
    s["scoring"] = ask_choice("Scoring function",
                              ["vina", "vinardo", "ad4"], s["scoring"])
    if ask_yes_no("Use an automatic box around each pose (autobox)?",
                  bool(s["autobox"])):
        s["autobox"] = True
    else:
        s["autobox"] = False
        ask_grid(s)
    s["cpu"] = ask_int("CPU cores (0 = all)", s["cpu"], lo=0)
    if ask_yes_no("Edit scoring weights before rescoring?", False):
        weights_menu(s)
    print_settings_summary(s, "score")
    if ask_yes_no("\nStart rescoring?", True):
        return execute_run(s, "score", config)
    warn("Cancelled.")
    return 0


def wizard_about():
    print()
    rule("ABOUT ADTX-MANAGER")
    panel("MANAGER", [
        "%s - %s" % (APP_FULL_NAME, APP_TAGLINE),
        "Version %s" % APP_VERSION,
        "Website: %s" % APP_URL,
        "",
        "A dependency-free (pure Python standard library) manager and",
        "virtual screening front-end for AutoDock Vina and AutoDock-GPU,",
        "with replicate statistics, early hit prioritization, Ki and",
        "ligand-efficiency (LE) estimation, pure-Python interaction",
        "analysis (H-bonds, hydrophobic, salt bridges, pi-pi, pi-cation,",
        "halogen), receptor+ligand complex export, LigPlot-style SVG",
        "diagrams, charts (Excel + PNG) and CSV/JSON reports.",
        "",
        "Works on Windows, Linux and macOS (Python 3.7+).",
    ])
    panel("AUTHOR AND MAINTAINER", [
        C.bold(AUTHOR_INFO["name"]),
        AUTHOR_INFO["role"],
        AUTHOR_INFO["affiliation"],
        AUTHOR_INFO["research"],
        "",
        "Website: %s" % AUTHOR_INFO["website"],
        "GitHub:  %s" % AUTHOR_INFO["github"],
        AUTHOR_INFO["other"],
        "",
        AUTHOR_INFO["copyright"] + " - documentation licensed CC BY 4.0.",
    ])
    print()
    rule("CITATIONS")
    for label, citation in ALL_CITATIONS:
        print(C.bold(label))
        print("  " + citation)
        print()
    print("Ki = exp(dG / (R*T)) - an estimate that assumes the docking")
    print("score equals a binding free energy; use it for ranking, not as")
    print("a measured constant.")


def wizard():
    config = load_config()
    s = settings_from_config(config)
    try:
        show_splash(config)
        choose_engine(s, config)
    except InputClosed:
        print("\nBye.")
        return 0
    except KeyboardInterrupt:
        print()
        warn("Cancelled before the engine was selected.")
        return 0
    while True:
        status = _engine_status(config)
        choice = ask_menu(
            "MAIN MENU - ENGINE: %s" % ENGINE_LABEL[s["engine_sel"]],
            [
                ("vs", "Virtual screening", "dock a whole library"),
                ("single", "Dock a single ligand", "quick single run"),
                ("score", "Rescore existing poses", "Vina score-only"),
                ("prepare", "Prepare molecules", "receptor / ligand "
                 "library, from console"),
                ("engine", "Engines and executables", "switch Vina / "
                 "AutoDock-GPU, set paths"),
                ("params", "Docking parameters", "grid, search settings, "
                 "weights ..."),
                ("guide", "User guide", "how to use adtX-Manager"),
                ("about", "About and citations", "author, references"),
                ("exit", "Exit", "bye"),
            ],
            footer=status,
            prompt="Choose an option")
        try:
            if choice == "vs":
                wizard_vs(s, config)
            elif choice == "single":
                wizard_single(s, config)
            elif choice == "score":
                wizard_score(s, config)
            elif choice == "prepare":
                wizard_prepare(s, config)
            elif choice == "engine":
                sub = ask_menu(
                    "ENGINES AND EXECUTABLES",
                    [
                        ("switch", "Switch the docking engine",
                         "current: %s" % ENGINE_LABEL[s["engine_sel"]]),
                        ("vina", "Configure AutoDock Vina ...",
                         "detect / select the binary"),
                        ("gpu", "Configure AutoDock-GPU ...",
                         "detect / select the binary"),
                        ("back", "Back", ""),
                    ],
                    prompt="Choose")
                if sub == "switch":
                    s["engine_sel"] = choose_engine(s, config)
                elif sub == "vina":
                    wizard_engine_setup(config, "vina")
                elif sub == "gpu":
                    wizard_engine_setup(config, "gpu")
            elif choice == "params":
                params_menu(s)
            elif choice == "guide":
                wizard_guide()
            elif choice == "about":
                wizard_about()
            elif choice == "exit":
                print("Bye.")
                return 0
        except InputClosed:
            print("\nBye.")
            return 0
        except KeyboardInterrupt:
            print()
            warn("Cancelled.")
# ============================================================================
# Molecule preparation from the console (receptor + ligand library)
# ============================================================================

def _run_prep_tool(cmd, log_lines, timeout=900):
    """Run a preparation command; return (ok, output_text)."""
    print("  " + C.dim(fmt_cmd(cmd)))
    try:
        proc = subprocess.run([str(c) for c in cmd], stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=timeout)
        out = proc.stdout.decode("utf-8", "replace")
        ok = proc.returncode == 0
        log_lines.append("$ %s\n%s" % (fmt_cmd(cmd), out))
        return ok, out
    except Exception as exc:
        log_lines.append("$ %s\n%s: %s" % (fmt_cmd(cmd),
                                           type(exc).__name__, exc))
        return False, "%s: %s" % (type(exc).__name__, exc)


def prepare_receptor_with_tools(src, out_dir, s, config, tools,
                                log_lines):
    """
    Convert a receptor PDB into PDBQT using the best available tool:

      1. Meeko (mk_prepare_receptor)   - recommended by the AutoDock-GPU
         project; also writes the .gpf for autogrid
      2. MGLTools (prepare_receptor4.py) - the classic AutoDockTools path
      3. Open Babel (obabel) - quick fallback

    Returns (pdbqt_path, gpf_path_or_None).
    """
    src = Path(src)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    base = out_dir / (src.stem + "_prepared")

    if tools.get("meeko_receptor"):
        cmd = [tools["meeko_receptor"], "--read_pdb", str(src),
               "-o", str(base), "-p"]
        if s.get("_prep_flexres"):
            cmd += ["-f", s["_prep_flexres"]]
        if s.get("_prep_delete_bad"):
            cmd += ["-d"]
        has_box = any(s[k] > 0 for k in ("size_x", "size_y", "size_z"))
        if has_box:
            cmd += ["-g", "--box_center",
                    "%.3f" % s["center_x"], "%.3f" % s["center_y"],
                    "%.3f" % s["center_z"], "--box_size",
                    "%.3f" % s["size_x"], "%.3f" % s["size_y"],
                    "%.3f" % s["size_z"]]
        rc_tool, out = _run_prep_tool(cmd, log_lines)
        if rc_tool:
            rigid = Path(str(base) + "_rigid.pdbqt")
            if not rigid.exists():
                cands = sorted(Path(out_dir).glob(src.stem + "*.pdbqt"))
                rigid = cands[0] if cands else rigid
            gpf = Path(str(base) + ".gpf")
            ok("Receptor prepared: %s" % rigid)
            if gpf.exists():
                ok("AutoGrid input written: %s" % gpf)
                return str(rigid), str(gpf)
            return str(rigid), None
        err("Meeko failed to prepare the receptor:")
        print("  " + "\n  ".join(out.strip().splitlines()[-8:]))
        return None, None

    if tools.get("mgltools"):
        dst = out_dir / (src.stem + ".pdbqt")
        cmd = [tools["mgltools"], "-r", str(src), "-o", str(dst)]
        if s.get("_prep_delete_bad"):
            cmd += ["-A", "checkhydrogens"]
        rc_tool, out = _run_prep_tool(cmd, log_lines)
        if not rc_tool:
            # some installs need their own python interpreter
            cmd2 = [sys.executable, tools["mgltools"],
                    "-r", str(src), "-o", str(dst)]
            rc_tool, out = _run_prep_tool(cmd2, log_lines)
        if rc_tool and dst.exists():
            ok("Receptor prepared: %s" % dst)
            return str(dst), None
        err("MGLTools failed to prepare the receptor (see log).")
        return None, None

    if tools.get("obabel"):
        dst = out_dir / (src.stem + ".pdbqt")
        cmd = [tools["obabel"], "-ipdb", str(src), "-opdbqt",
               "-O", str(dst), "-xr"]
        rc_tool, out = _run_prep_tool(cmd, log_lines)
        if rc_tool and dst.exists():
            ok("Receptor prepared: %s" % dst)
            warn("Open Babel keeps the hydrogens/charges as found in the "
                 "PDB; Meeko or MGLTools are recommended for rigorous "
                 "protonation.")
            return str(dst), None
        err("Open Babel failed to prepare the receptor (see log).")
        return None, None

    return None, None


def wizard_prepare_receptor(s, config, tools):
    print()
    rule("PREPARE A RECEPTOR (PDB -> PDBQT)")
    print(C.dim("  adtX-Manager drives external preparation tools from the"))
    print(C.dim("  console; it does not add hydrogens itself (protonation"))
    print(C.dim("  is chemistry that belongs to the dedicated tools)."))
    print()
    best = ("Meeko (mk_prepare_receptor)" if tools.get("meeko_receptor")
            else "MGLTools (prepare_receptor4.py)" if tools.get("mgltools")
            else "Open Babel (obabel)" if tools.get("obabel") else None)
    if best:
        ok("Preparation tool found: %s" % best)
    else:
        err("No receptor preparation tool was found. Install any of:")
        print("    · Meeko:      pip install meeko   (recommended; "
              "https://meeko.readthedocs.io)")
        print("    · MGLTools:   https://ccsb.scripps.edu/mgltools/")
        print("    · Open Babel: https://openbabel.org (obabel)")
        return None
    src = ask_path("Receptor PDB (or mmCIF for Meeko)", "",
                   kind="file")
    out_dir = clean_path(ask("Output folder",
                             s["out_dir"] or "adt_output"))
    out_dir = Path(out_dir) / "prepared_receptor"
    if ask_yes_no("Do you have flexible residues (e.g. A:42,B:23)? "
                  "(Meeko only)", False):
        s["_prep_flexres"] = ask("Flexible residues (chain:resnum)", "")
    else:
        s["_prep_flexres"] = ""
    s["_prep_delete_bad"] = ask_yes_no(
        "Tolerate incomplete residues (delete instead of failing)?", False)
    if any(s[k] > 0 for k in ("size_x", "size_y", "size_z")):
        use = ask_yes_no("Write the AutoGrid .gpf for your current grid "
                         "box (center %s)?"
                         % ("(%.1f, %.1f, %.1f)"
                            % (s["center_x"], s["center_y"], s["center_z"])),
                         True)
        if use and s["size_x"] <= 0:
            ask_grid(s)
    else:
        if ask_yes_no("Also write an AutoGrid .gpf (needed for "
                      "AutoDock-GPU maps)?", True):
            ask_grid(s)
    log_lines = []
    pdbqt, gpf = prepare_receptor_with_tools(src, out_dir, s, config,
                                             tools, log_lines)
    log_path = Path(out_dir) / "preparation.log"
    with open(str(log_path), "w", encoding="utf-8") as fh:
        fh.write("\n\n".join(log_lines) + "\n")
    if not pdbqt:
        err("Preparation failed - see %s" % log_path)
        return None
    if ask_yes_no("Use this receptor PDBQT for the next run "
                  "(fills the wizard defaults)?", True):
        s["receptor"] = pdbqt
        s["flex"] = ""
        ok("Receptor set: %s" % pdbqt)
    return pdbqt


def wizard_prepare_ligands(s, config, tools):
    print()
    rule("PREPARE A LIGAND LIBRARY (SDF/MOL2/SMI -> PDBQT)")
    if not (tools.get("meeko") or tools.get("obabel")):
        err("No conversion tool found. Install one of:")
        print("    · Meeko:      pip install meeko   (recommended)")
        print("    · Open Babel: https://openbabel.org")
        return None
    names = []
    if tools.get("meeko"):
        names.append("Meeko")
    if tools.get("obabel"):
        names.append("Open Babel")
    ok("Converter(s) found: %s" % " + ".join(names))
    src = ask_path("Folder with the ligand files (.sdf/.mol2/.smi/.pdb)",
                   "", kind="dir")
    out_dir = clean_path(ask("Output folder",
                             s["out_dir"] or "adt_output"))
    out_dir = Path(out_dir) / "prepared_ligands"
    s["_prep_stage"] = {"ligands_dir": str(src)}
    files = collect_ligand_files({"ligand": "", "ligands_dir": str(src)})
    staged, skipped, log_lines = stage_ligands(files, out_dir, tools)
    for name, reason in skipped:
        warn("Skipped %s: %s" % (name, reason))
    log_path = Path(out_dir) / "conversion_log.txt"
    with open(str(log_path), "w", encoding="utf-8") as fh:
        fh.write("\n".join(log_lines) + "\n")
    if not staged:
        err("No ligands could be prepared - see %s" % log_path)
        return None
    ok("%d ligand(s) prepared in %s" % (len(staged), out_dir))
    if ask_yes_no("Use this folder as the ligands directory for the next "
                  "run?", True):
        s["ligands_dir"] = str(out_dir)
        s["ligand"] = ""
        ok("Ligands folder set: %s" % out_dir)
    return str(out_dir)


def wizard_prepare(s, config):
    tools = detect_tools(config)
    while True:
        choice = ask_menu(
            "PREPARE MOLECULES (FROM THE CONSOLE)",
            [
                ("receptor", "Prepare a receptor", "PDB -> PDBQT "
                 "(+ optional .gpf)"),
                ("ligands", "Prepare a ligand library",
                 "SDF/MOL2/SMI -> PDBQT"),
                ("status", "Show which preparation tools are available",
                 "Meeko / MGLTools / Open Babel / autogrid"),
                ("back", "Back", ""),
            ],
            prompt="Choose")
        if choice == "receptor":
            wizard_prepare_receptor(s, config, tools)
        elif choice == "ligands":
            wizard_prepare_ligands(s, config, tools)
        elif choice == "status":
            print()
            rule("PREPARATION TOOLS")
            rows = [
                ("Meeko ligands (mk_prepare_ligand)",
                 tools.get("meeko") or "not found"),
                ("Meeko receptor (mk_prepare_receptor)",
                 tools.get("meeko_receptor") or "not found"),
                ("MGLTools (prepare_receptor4.py)",
                 tools.get("mgltools") or "not found"),
                ("Open Babel (obabel)", tools.get("obabel") or "not found"),
                ("AutoGrid (autogrid)",
                 tools.get("autogrid") or "not found"),
            ]
            print_kv(rows, key_w=40)
            print()
            info("Install hints: pip install meeko | conda install "
                 "autogrid | https://openbabel.org")
        elif choice == "back":
            return


# ============================================================================
# Built-in user guide
# ============================================================================

GUIDE_SECTIONS = [
    ("1. What adtX-Manager is (and is not)", [
        "adtX-Manager organizes docking runs: it builds the command lines,",
        "prepares inputs, runs the engines in parallel, parses outputs and",
        "produces ranked tables, charts and statistics (Ki, replicates).",
        "",
        "It is NOT the docking software itself: AutoDock Vina and/or",
        "AutoDock-GPU must be installed on your computer (they are free",
        "and open source). adtX-Manager finds them automatically or lets",
        "you point to the binaries (wizard option 'Engines').",
    ]),
    ("2. Installing the engines", [
        "AutoDock Vina (CPU, classic):",
        "  Download the binary for Windows/macOS/Linux from",
        "  https://github.com/ccsb-scripps/AutoDock-Vina/releases",
        "  and put it on the PATH (or set VINA_EXE=/path/to/vina).",
        "",
        "AutoDock-GPU (GPU/OpenCL/CUDA accelerated AutoDock4):",
        "  Build it from https://github.com/forlilab/AutoDock-GPU",
        "  (binary name like autodock_gpu_64wi), then set",
        "  AUTODOCK_GPU_EXE=/path/to/autodock_gpu_64wi",
        "",
        "AutoDock-GPU also needs affinity maps: either a precomputed",
        ".maps.fld, or the 'autogrid' program (adtX-Manager writes the",
        ".gpf and runs autogrid for you). Get autogrid from",
        "https://github.com/ccsb-scripps/autogrid or conda: `conda",
        "install autogrid`.",
        "",
        "Optional helpers: Meeko (pip install meeko) prepares receptors",
        "and ligands; Open Babel converts SDF/MOL2/SMI inputs.",
    ]),
    ("3. Preparing the inputs", [
        "Receptor: a PDBQT file. Use wizard option 'Prepare molecules' -",
        "it drives Meeko / MGLTools / Open Babel from the console - or",
        "prepare it yourself (e.g. mk_prepare_receptor.py).",
        "",
        "Ligands: .pdbqt files are docked directly; .sdf/.mol2/.smi are",
        "converted automatically when Meeko or Open Babel is installed.",
        "",
        "Flexible residues: optional PDBQT with the side chains you want",
        "to let move (--flex for Vina, --flexres for AutoDock-GPU).",
        "Press Enter when asked to run a fully rigid receptor.",
    ]),
    ("4. Choosing the search space (grid box)", [
        "The box tells the engine where the ligand may explore. Center it",
        "on the binding site with 20-30 A per side; that covers most",
        "pockets (Jaghoori et al. 2016 used 18-66 A boxes).",
        "",
        "Where do the numbers come from?",
        "  · co-crystallized ligand: use its centroid (in PyMOL:",
        "    print cmd.centerofmass('resn LIG'))",
        "  · known catalytic residues: average their coordinates",
        "  · AutoDock Tools: Grid -> Grid Box shows the numbers",
        "  · blind docking (unknown site): a large box, 60-80 A per side",
        "",
        "The same box drives both engines; for AutoDock-GPU it becomes",
        "the autogrid map dimensions (npts = size / 0.375).",
    ]),
    ("5. Running a virtual screening", [
        "Interactive (recommended):  adtx-manager",
        "  pick the engine, then option 1 (Virtual screening).",
        "",
        "Command line, AutoDock Vina:",
        "  adtx-manager --receptor rec.pdbqt \\",
        "      --ligands-dir library/ --out-dir results/ \\",
        "      --center-x 11.2 --center-y -3.4 --center-z 8.9 \\",
        "      --size-x 24 --size-y 24 --size-z 24 --seed 2024 --yes",
        "",
        "Command line, AutoDock-GPU (maps via autogrid):",
        "  adtx-manager --engine gpu --receptor rec.pdbqt \\",
        "      --ligands-dir library/ --out-dir results/ \\",
        "      --center-x 11.2 --center-y -3.4 --center-z 8.9 \\",
        "      --size-x 24 --size-y 24 --size-z 24 --nrun 20 --yes",
        "",
        "Useful flags: --replicates N (statistics), --hit-cutoff -7.0",
        "(flag hits), --engine gpu|vina, --score-only (Vina rescoring),",
        "--report-only <dir> (rebuild reports from old outputs).",
    ]),
    ("6. Understanding the results", [
        "Binding energy (kcal/mol): more negative = stronger predicted",
        "binding. It is an empirical score, not a measured free energy.",
        "",
        "Ki: estimated as exp(dG/(R*T)). Use it to prioritize, not as an",
        "experimental constant.",
        "",
        "LE (ligand efficiency): LE = -dG / N_heavy atoms, the score per",
        "heavy atom (Hopkins et al. 2004). Guide for drug-like ligands:",
        ">= 0.45 excellent, 0.30-0.45 good, 0.20-0.30 moderate, < 0.20",
        "poor. LE lets you compare big and small ligands fairly.",
        "",
        "Replicates: with --replicates N each ligand is docked N times",
        "with independent seeds; the report gives mean +/- SD, SEM, 95%",
        "CI and CV so you can judge how stable each ranking position is.",
        "",
        "RMSD vs input: how far the docked pose is from the input ligand",
        "conformation (in-place, heavy atoms, no alignment). In",
        "re-docking experiments (pose taken from a co-crystal) values",
        "below ~2 A are usually considered a successful re-docking.",
        "With AutoDock-GPU the engine-reported reference RMSD is used",
        "when the DLG provides one.",
        "",
        "Rep RMSD mean/max: spread of the best pose of each replicate",
        "around the global best pose (reproducibility). Large values",
        "mean the engine found different binding modes across runs.",
        "",
        "Vina's per-pose RMSD l.b./u.b. (all_poses.csv): distance of each",
        "mode to the best mode OF THE SAME RUN, as printed by Vina - it",
        "measures pose diversity, not agreement with the input.",
        "",
        "Interaction analysis (pure Python, automatic when a receptor",
        "PDBQT is available): every pose is classified into hydrogen",
        "bonds, hydrophobic contacts, salt bridges, pi-pi stacking,",
        "pi-cation and halogen bonds by distance criteria, including",
        "the D-H...A angle of every hydrogen bond when the polar",
        "hydrogen is present in the PDBQT (PLIP-style geometry; the",
        "exact cutoffs are printed in the Run Configuration sheet). The",
        "per-residue interaction frequency (best pose per replicate)",
        "highlights the pocket hotspots, and the persistence of each",
        "residue across replicates is reported as",
        "Frequency % = replicates where it appears / N replicates x 100.",
        "",
        "Outputs in the run folder:",
        "  ranked_hits.csv / ranked_hits.xlsx  ranking + stats + charts",
        "       (+ LE, interaction counts, key residues per ligand)",
        "  all_poses.csv               every pose + its interactions",
        "  interactions.csv            one row per interaction",
        "       (with the D-H...A angle in degrees for hydrogen bonds)",
        "  ranked_hits.xlsx sheets: Interactions (detail), Interaction",
        "       Summary (matrix + replicate statistics + charts), Residue",
        "       Frequency (hotspot matrix + chart)",
        "  interactions_summary.png    interaction charts (PNG)",
        "  charts_summary.png          standalone chart image",
        "  complexes/                   receptor+ligand .pdb complexes",
        "       (ATOM receptor + HETATM ligand; PyMOL / LigPlot+ /",
        "        Discovery Studio / PLIP ready)",
        "  ligplots/                   LigPlot-style .svg diagrams (one",
        "       per ligand; the GLOBAL analysis of that ligand - the",
        "       union of its replicates: residues, contact types, mean",
        "       distances and persistence % - drawn over its global-best",
        "       pose; dotted lines by type, legend)",
        "  run_manifest.json           full reproducibility data",
        "  vina_commands.txt / gpu_commands.txt  exact commands executed",
        "  logs/                       per-job engine output",
        "The folders are chosen in the wizard (name + location) or with",
        "--complex-dir / --ligplot-dir.",
    ]),
    ("7. Reproducibility", [
        "With an explicit --seed, replicate i uses seed + i - 1: identical",
        "results when you re-run, but independent runs for statistics.",
        "With seed 0 every run is truly random (not reproducible).",
        "run_manifest.json stores every setting, command, seed and score",
        "so a reviewer can reproduce the whole screening.",
    ]),
    ("8. Troubleshooting / FAQ", [
        "Q: 'AutoDock Vina was not found' -> install it, set VINA_EXE, or",
        "   pick the binary in the wizard ('Engines and executables').",
        "Q: 'autogrid was not found' (GPU) -> install autogrid, or pass a",
        "   precomputed .maps.fld with --maps.",
        "Q: Some ligands fail -> see logs/; usually broken PDBQT inputs",
        "   (bad atom types) or missing converters (install Meeko).",
        "Q: Results differ between runs -> docking is stochastic; set a",
        "   --seed and/or use --replicates to quantify the variability.",
        "Q: GPU box vs Vina box -> same center/size questions; the GPU",
        "   edge is (npts-1)*spacing, e.g. 24 A -> 64 points at 0.375 A.",
    ]),
]


def wizard_guide():
    while True:
        items = [(str(i + 1), title, "") for i, (title, _body)
                 in enumerate(GUIDE_SECTIONS)]
        items.append(("all", "Print the whole guide", ""))
        items.append(("back", "Back", ""))
        choice = ask_menu("USER GUIDE", items, prompt="Section")
        if choice == "back":
            return
        if choice == "all":
            print_guide_all()
            return
        idx = int(choice) - 1
        title, body = GUIDE_SECTIONS[idx]
        print()
        rule(title.upper())
        for line in body:
            print("  " + line)
        print()


def print_guide_all():
    print()
    rule("ADTX-MANAGER - USER GUIDE")
    for title, body in GUIDE_SECTIONS:
        print()
        rule(title)
        for line in body:
            print("  " + line)
    print()
    rule("END OF GUIDE")
    print(C.dim("  adtX-Manager by Xavier Clemente García Cevallos - "
                "https://xavierclementegarcia.github.io/"))
    print(C.dim("  Provided by the author as open software, with no "
                "warranty."))
WEIGHT_FLAGS = [
    ("--weight-gauss1", "w_vina", "gauss1"),
    ("--weight-gauss2", "w_vina", "gauss2"),
    ("--weight-repulsion", "w_vina", "repulsion"),
    ("--weight-hydrophobic", "w_vina", "hydrophobic"),
    ("--weight-hydrogen", "w_vina", "hydrogen"),
    ("--weight-rot", "w_vina", "rot"),
    ("--weight-vinardo-gauss1", "w_vinardo", "gauss1"),
    ("--weight-vinardo-repulsion", "w_vinardo", "repulsion"),
    ("--weight-vinardo-hydrophobic", "w_vinardo", "hydrophobic"),
    ("--weight-vinardo-hydrogen", "w_vinardo", "hydrogen"),
    ("--weight-vinardo-rot", "w_vinardo", "rot"),
    ("--weight-ad4-vdw", "w_ad4", "vdw"),
    ("--weight-ad4-hb", "w_ad4", "hb"),
    ("--weight-ad4-elec", "w_ad4", "elec"),
    ("--weight-ad4-dsolv", "w_ad4", "dsolv"),
    ("--weight-ad4-rot", "w_ad4", "rot"),
    ("--weight-glue", None, "glue"),        # shared by all scoring functions
]

CLI_EPILOG = """examples:
  interactive wizard (engine selection menu first):
    adtx-manager   (or: python adtX-Manager.py)

  AutoDock Vina virtual screening, 3 replicates, hits at -7 kcal/mol:
    adtx-manager --engine vina -r rec.pdbqt -l library/ \\
        -o results/ --center-x 0 --center-y 0 --center-z 0 --size-x 24 \\
        --size-y 24 --size-z 24 --exhaustiveness 16 --replicates 3 \\
        --seed 2024 --hit-cutoff -7.0 --yes

  AutoDock-GPU screening (maps computed with autogrid):
    adtx-manager --engine gpu -r rec.pdbqt -l library/ \\
        -o results/ --center-x 11.2 --center-y -3.4 --center-z 8.9 \\
        --size-x 24 --size-y 24 --size-z 24 --nrun 20 --seed 2024 --yes

  screening + interaction analysis, complexes and LigPlot diagrams in
  folders of your choice:
    adtx-manager -r rec.pdbqt -l library/ -o results/ --center-x 0 \\
        --center-y 0 --center-z 0 --size-x 24 --size-y 24 --size-z 24 \\
        --complex-dir ~/docking/complexes --ligplot-dir ~/docking/plots

  rescore existing poses (Vina only):
    adtx-manager --score-only -r rec.pdbqt --ligand poses/ --yes

  prepare a receptor from the console (Meeko / MGLTools / Open Babel):
    adtx-manager --prepare-receptor protein.pdb --out-dir prep/

installation:
  pip install adtx-manager    (then run `adtx-manager` from any folder)
  or single-file: download adtX-Manager.py and run
  `python adtX-Manager.py` (standard library only, no dependencies)

citations (engines):
  """ + CITATION_VINA_ORIGINAL + "\n  " + CITATION_GPU + """
virtual screening workflow reference:
  """ + CITATION_1001WAYS + """

manager:
  %s - %s
  author: Xavier Clemente García - %s
""" % (APP_NAME, APP_URL, APP_URL)


def build_arg_parser():
    p = argparse.ArgumentParser(
        prog=APP_CONSOLE_SCRIPT,
        description="%s %s - manager and virtual screening front-end for "
                    "AutoDock Vina and AutoDock-GPU. adtX-Manager is a "
                    "front-end: the docking engines must be installed on "
                    "this computer. Interactive wizard when no arguments "
                    "are supplied." % (APP_NAME, APP_VERSION),
        epilog=CLI_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version",
                   version="%s %s" % (APP_NAME, APP_VERSION))
    p.add_argument("--wizard", action="store_true",
                   help="force the interactive wizard (default without "
                        "arguments)")
    p.add_argument("--check-setup", action="store_true",
                   help="verify engine/converter detection and exit")
    p.add_argument("--guide", action="store_true",
                   help="print the built-in user guide and exit")
    p.add_argument("--report-only", metavar="DIR",
                   help="regenerate reports (console/CSV/XLSX) from the "
                        "outputs of a previous run")
    p.add_argument("--vina", metavar="PATH",
                   help="path to the AutoDock Vina executable")
    p.add_argument("--gpu", metavar="PATH",
                   help="path to the AutoDock-GPU executable "
                        "(e.g. autodock_gpu_64wi)")
    p.add_argument("--autogrid", metavar="PATH",
                   help="path to the autogrid executable (GPU maps)")
    p.add_argument("--config", metavar="FILE",
                   help="load a settings preset (JSON) instead of the last "
                        "used ones")
    p.add_argument("--save-config", metavar="FILE",
                   help="save the current settings as a JSON preset and exit")

    g_eng = p.add_argument_group("docking engine")
    g_eng.add_argument("--engine", choices=["vina", "gpu"],
                       help="docking engine: vina (default) or gpu "
                            "(AutoDock-GPU; needs autogrid or .maps.fld)")
    g_eng.add_argument("--process-engine", choices=["parallel", "batch"],
                       help="parallel (one engine process per ligand, "
                            "default) or engine-native batch mode")

    g_in = p.add_argument_group("inputs")
    g_in.add_argument("-r", "--receptor", help="rigid receptor PDBQT")
    g_in.add_argument("--flex", help="flexible residues PDBQT (optional)")
    g_in.add_argument("--maps",
                      help="affinity maps (ad4 scoring in Vina; .maps.fld "
                           "for AutoDock-GPU)")
    g_in.add_argument("-l", "--ligand",
                      help="single ligand PDBQT (or pose file with "
                           "--score-only)")
    g_in.add_argument("--ligands-dir",
                      help="folder with the ligand library")
    g_in.add_argument("-o", "--out-dir",
                      help="output folder (default: adt_output)")

    g_grid = p.add_argument_group("search space")
    g_grid.add_argument("--center-x", type=float)
    g_grid.add_argument("--center-y", type=float)
    g_grid.add_argument("--center-z", type=float)
    g_grid.add_argument("--size-x", type=float)
    g_grid.add_argument("--size-y", type=float)
    g_grid.add_argument("--size-z", type=float)

    g_search = p.add_argument_group("AutoDock Vina scoring and search")
    g_search.add_argument("--scoring", choices=["vina", "vinardo", "ad4"])
    g_search.add_argument("-e", "--exhaustiveness", type=int)
    g_search.add_argument("--num-modes", type=int,
                          help="maximum number of binding modes (default 9)")
    g_search.add_argument("--min-rmsd", type=float)
    g_search.add_argument("--energy-range", type=float)
    g_search.add_argument("--max-evals", type=int)

    g_gpu = p.add_argument_group("AutoDock-GPU LGA search")
    g_gpu.add_argument("--nrun", type=int,
                       help="LGA runs per ligand (default 20; similar in "
                            "spirit to Vina's exhaustiveness)")
    g_gpu.add_argument("--nev", type=int,
                       help="max score evaluations per run (0 = heuristics)")
    g_gpu.add_argument("--ngen", type=int,
                       help="max generations per run (0 = default)")
    g_gpu.add_argument("--lsmet", choices=["ad", "sw"],
                       help="local-search method: ad = ADADELTA (default), "
                            "sw = Solis-Wets")
    g_gpu.add_argument("--lsit", type=int,
                       help="max local-search iterations (default 300)")
    g_gpu.add_argument("--psize", type=int,
                       help="population size (default 150)")
    g_gpu.add_argument("--heuristics", type=int, choices=[0, 1],
                       help="ligand-based automatic # evals (default 1)")
    g_gpu.add_argument("--autostop", type=int, choices=[0, 1],
                       help="automatic stopping on convergence (default 1)")
    g_gpu.add_argument("--devnum", type=int,
                       help="OpenCL/Cuda device number, 1-based (default 1)")

    g_tech = p.add_argument_group("technical")
    g_tech.add_argument("--seed", type=int,
                        help="explicit random seed (0 = random; with "
                             "replicates, rep i uses seed+i-1)")
    g_tech.add_argument("--cpu", type=int,
                        help="number of cores (0 = all)")
    g_tech.add_argument("--spacing", type=float,
                        help="grid spacing in A (default 0.375)")
    g_tech.add_argument("--verbosity", type=int)
    g_tech.add_argument("--force-even-voxels", action="store_true")
    g_tech.add_argument("--autobox", dest="autobox", action="store_true",
                        default=None,
                        help="with --score-only: automatic box around "
                             "each pose")

    g_vs = p.add_argument_group("virtual screening options")
    g_vs.add_argument("--replicates", type=int,
                      help="independent runs per ligand (mean +/- SD, "
                           "SEM, 95%% CI are reported)")
    g_vs.add_argument("--hit-cutoff", type=float,
                      help="flag hits with best affinity <= cutoff "
                           "(kcal/mol)")
    g_vs.add_argument("--top", type=int,
                      help="rows shown in the console ranking (default 15)")
    g_vs.add_argument("--temperature", type=float,
                      help="temperature for the Ki estimate in K "
                           "(default 298.15)")
    g_vs.add_argument("--no-charts", action="store_true",
                      help="skip chart generation (xlsx + png)")

    g_ana = p.add_argument_group(
        "interaction analysis and exports")
    g_ana.add_argument("--no-interactions", action="store_true",
                       help="skip the protein-ligand interaction "
                            "analysis (H-bonds, hydrophobic, salt "
                            "bridges, pi-pi, ...) of the docked poses")
    g_ana.add_argument("--no-complexes", action="store_true",
                       help="skip the receptor+ligand .pdb complex export")
    g_ana.add_argument("--complex-dir", metavar="DIR",
                       help="folder for the exported complexes (default: "
                            "<out-dir>/complexes; created if missing)")
    g_ana.add_argument("--no-ligplots", action="store_true",
                       help="skip the LigPlot-style .svg diagrams (one "
                            "per ligand)")
    g_ana.add_argument("--ligplot-dir", metavar="DIR",
                       help="folder for the LigPlot-style diagrams "
                            "(default: <out-dir>/ligplots)")

    g_prep = p.add_argument_group("preparation (from the console)")
    g_prep.add_argument("--prepare-receptor", metavar="PDB",
                        help="prepare a receptor PDBQT (Meeko / MGLTools / "
                             "Open Babel) and exit")
    g_prep.add_argument("--prepare-ligands", metavar="DIR",
                        help="convert a ligand library to PDBQT and exit")
    g_prep.add_argument("--prep-flexres", metavar="SPEC",
                        help="flexible residues for --prepare-receptor "
                             "(Meeko), e.g. A:42,B:23")
    g_prep.add_argument("--prep-tolerant", action="store_true",
                        help="delete incomplete residues instead of "
                             "failing during preparation")

    g_mode = p.add_argument_group("modes")
    g_mode.add_argument("--score-only", action="store_true",
                        help="rescore poses instead of docking (Vina only; "
                             "add --ligand with pose file(s))")

    g_w = p.add_argument_group("Vina scoring weights")
    g_w.add_argument("--weight-glue", type=float,
                     help="macrocycle glue weight (all scoring functions)")
    for flag, group, name in WEIGHT_FLAGS:
        if group is None:
            continue
        g_w.add_argument(flag, type=float, default=None)

    p.add_argument("-y", "--yes", action="store_true",
                   help="run without asking for confirmation")
    return p


def settings_from_args(args, base):
    """Map CLI flags (only the ones actually given) onto settings."""
    s = dict(base)
    direct = {
        "receptor", "flex", "maps", "ligand", "ligands_dir", "out_dir",
        "center_x", "center_y", "center_z", "size_x", "size_y", "size_z",
        "scoring", "exhaustiveness", "num_modes", "min_rmsd",
        "energy_range", "max_evals", "seed", "cpu", "spacing", "verbosity",
        "replicates", "hit_cutoff", "top", "temperature",
    }
    gpu_arg_map = {
        "nrun": "gpu_nrun", "nev": "gpu_nev", "ngen": "gpu_ngen",
        "lsmet": "gpu_lsmet", "lsit": "gpu_lsit", "psize": "gpu_psize",
        "heuristics": "gpu_heuristics", "autostop": "gpu_autostop",
        "devnum": "gpu_devnum",
    }
    for key in direct:
        value = getattr(args, key, None)
        if value is not None:
            s[key] = value
    for arg_name, setting in gpu_arg_map.items():
        value = getattr(args, arg_name, None)
        if value is not None:
            s[setting] = value
    if getattr(args, "engine", None):
        s["engine_sel"] = args.engine
    if getattr(args, "process_engine", None):
        s["engine"] = args.process_engine
    if args.force_even_voxels:
        s["force_even_voxels"] = True
    if args.autobox is not None:
        s["autobox"] = True
    if args.no_charts:
        s["charts"] = False
    if args.no_interactions:
        s["interactions"] = False
    if args.no_complexes:
        s["export_complexes"] = False
    if args.complex_dir:
        s["complex_dir"] = str(Path(args.complex_dir))
    if args.no_ligplots:
        s["ligplots"] = False
    if args.ligplot_dir:
        s["ligplot_dir"] = str(Path(args.ligplot_dir))
    for flag, group, name in WEIGHT_FLAGS:
        value = getattr(args, flag.lstrip("-").replace("-", "_"), None)
        if value is None:
            continue
        if group is None:      # glue: applies to all scoring functions
            for key in ("w_vina", "w_vinardo", "w_ad4"):
                s[key]["glue"] = value
        else:
            s[group][name] = value
    return s


def print_setup_report(config):
    rule("SETUP CHECK")
    print_kv([
        ("Python", platform.python_version()),
        ("System", platform.platform()),
        ("Config file", config_path()),
    ])
    print()
    any_engine = False
    for engine, cfg_key in (("vina", "vina_path"), ("gpu", "gpu_path")):
        if config.get(cfg_key):
            print_kv([("Saved %s path" % ENGINE_LABEL[engine],
                       config[cfg_key])])
    print()
    candidates = detect_vina_candidates(config)
    if candidates:
        any_engine = True
        ok("AutoDock Vina detected:")
        # NOTE: cand_path/cand_info - a bare 'info' would shadow the
        # module-level info() printer inside this function
        for cand_path, cand_info in candidates:
            print("  - %s" % cand_info.label())
            if cand_info.note:
                print("      (%s)" % cand_info.note)
    else:
        warn("AutoDock Vina: not found.")
        print("    https://github.com/ccsb-scripps/AutoDock-Vina/releases "
              "(set VINA_EXE or use the wizard)")
    print()
    gpu_candidates = detect_gpu_candidates(config)
    if gpu_candidates:
        any_engine = True
        ok("AutoDock-GPU detected:")
        for cand_path, cand_info in gpu_candidates:
            print("  - %s" % cand_info.label())
    else:
        warn("AutoDock-GPU: not found (optional).")
        print("    https://github.com/forlilab/AutoDock-GPU "
              "(set AUTODOCK_GPU_EXE)")
    print()
    tools = detect_tools(config)
    for label, key, hint in (
            ("Open Babel", "obabel", "converts SDF/MOL2/SMI to PDBQT"),
            ("Meeko (ligands)", "meeko",
             "recommended ligand preparation"),
            ("Meeko (receptor)", "meeko_receptor",
             "recommended receptor preparation (mk_prepare_receptor)"),
            ("MGLTools", "mgltools",
             "classic receptor preparation (prepare_receptor4.py)"),
            ("AutoGrid", "autogrid",
             "affinity maps for AutoDock-GPU")):
        if tools.get(key):
            ok("%s: %s (%s)" % (label, tools[key], hint))
        else:
            print("  %s : not found (optional, %s)" % (label, hint))
    return 0 if any_engine else 3


def cli_prepare(s, config, args):
    """Non-interactive preparation of receptors / ligand libraries."""
    tools = detect_tools(config)
    if args.autogrid:
        if Path(args.autogrid).exists():
            tools["autogrid"] = args.autogrid
        else:
            err("--autogrid path does not exist: %s" % args.autogrid)
            return 2
    rc = 0
    if args.prepare_receptor:
        s = dict(s)
        s["_prep_flexres"] = args.prep_flexres or ""
        s["_prep_delete_bad"] = bool(args.prep_tolerant)
        out_dir = Path(s["out_dir"] or "adt_output") / "prepared_receptor"
        log_lines = []
        pdbqt, _gpf = prepare_receptor_with_tools(
            args.prepare_receptor, out_dir, s, config, tools, log_lines)
        with open(str(out_dir / "preparation.log"), "w",
                  encoding="utf-8") as fh:
            fh.write("\n\n".join(log_lines) + "\n")
        if pdbqt:
            ok("Receptor ready: %s" % pdbqt)
        else:
            err("Receptor preparation failed (see %s)"
                % (out_dir / "preparation.log"))
            rc = 2
    if args.prepare_ligands:
        out_dir = Path(s["out_dir"] or "adt_output") / "prepared_ligands"
        try:
            files = collect_ligand_files({"ligand": "",
                                           "ligands_dir":
                                           str(args.prepare_ligands)})
        except ValueError as exc:
            err(str(exc))
            return 2
        staged, skipped, log_lines = stage_ligands(files, out_dir, tools)
        with open(str(out_dir / "conversion_log.txt"), "w",
                  encoding="utf-8") as fh:
            fh.write("\n".join(log_lines) + "\n")
        for name, reason in skipped:
            warn("Skipped %s: %s" % (name, reason))
        if staged:
            ok("%d ligand(s) ready in %s" % (len(staged), out_dir))
        else:
            err("No ligands could be prepared.")
            rc = 2
    return rc


def cli_main(args):
    config = load_config()
    if args.autogrid:
        if Path(args.autogrid).exists():
            config["autogrid_path"] = args.autogrid
        else:
            err("--autogrid path does not exist: %s" % args.autogrid)
            return 2
    if args.config:
        try:
            with open(args.config, "r", encoding="utf-8") as fh:
                preset = json.load(fh)
            base = merge_settings(DEFAULT_SETTINGS, preset)
        except Exception as exc:
            err("Could not read --config file: %s" % exc)
            return 2
    else:
        base = settings_from_config(config)

    s = settings_from_args(args, base)

    # a single explicit engine binary selects that engine (unless the
    # user forced one with --engine): passing --gpu clearly means an
    # AutoDock-GPU run, and vice versa
    if not args.engine and not args.score_only and \
            args.gpu and not args.vina:
        s["engine_sel"] = "gpu"
        info("Using AutoDock-GPU (a --gpu executable was supplied).")

    if args.save_config:
        Path(args.save_config).parent.mkdir(parents=True, exist_ok=True)
        with open(args.save_config, "w", encoding="utf-8") as fh:
            json.dump(s, fh, indent=2, ensure_ascii=False, default=str)
        ok("Settings preset saved to %s" % args.save_config)
        return 0

    if args.guide:
        print_guide_all()
        return 0

    if args.check_setup:
        return print_setup_report(config)

    if args.report_only:
        return report_only(args.report_only, s)

    if args.prepare_receptor or args.prepare_ligands:
        return cli_prepare(s, config, args)

    if args.ligand and args.ligands_dir:
        err("Use either --ligand or --ligands-dir, not both.")
        return 2

    if args.score_only and not args.ligand and not args.ligands_dir:
        err("--score-only needs the poses to rescore: pass --ligand "
            "<pose file> or --ligands-dir <folder>.")
        return 2

    mode = None
    if args.score_only:
        mode = "score"
    elif args.ligand:
        mode = "single"
    elif args.ligands_dir:
        mode = "vs"

    if mode is None:
        return wizard()

    # an explicitly given input must win over the STALE counterpart from
    # the persisted settings: collect_ligand_files() prefers s["ligand"],
    # so a leftover single-ligand path (from an earlier single/score run)
    # would silently hijack an explicit --ligands-dir (or make the run
    # fail when the old file no longer exists). The wizard already clears
    # the opposite key; the CLI path now does the same.
    if args.ligands_dir and not args.ligand:
        s["ligand"] = ""
    elif args.ligand and not args.ligands_dir:
        s["ligands_dir"] = ""

    # non-interactive summary + confirmation
    print_settings_summary(s, mode)
    if not args.yes:
        if not sys.stdin.isatty():
            warn("stdin is not interactive: proceeding (--yes is assumed "
                 "for pipelines/HPC).")
        elif not ask_yes_no("\nStart this run?", True):
            warn("Cancelled.")
            return 0
    # the explicit executable must match the SELECTED engine: with both
    # --vina and --gpu supplied only the selected one is used (warned)
    engine = s.get("engine_sel", "vina")
    engine_arg = args.vina if engine == "vina" else args.gpu
    if args.vina and args.gpu:
        warn("Both --vina and --gpu were supplied; using --%s with the "
             "selected %s engine." %
             ("vina" if engine == "vina" else "gpu",
              ENGINE_LABEL[engine]))
    return execute_run(s, mode, config, engine_arg=engine_arg,
                       assume_yes=args.yes)


def main():
    parser = build_arg_parser()
    args = parser.parse_args()
    try:
        return cli_main(args)
    except KeyboardInterrupt:
        print()
        warn("Interrupted.")
        return 130


if __name__ == "__main__":
    sys.exit(main())
