"""Minimal RINEX 3.0x navigation-file parser for GPS (G) and Galileo (E) records.

georinex mis-assigns Galileo fields when a file carries several records per SV and epoch (I/NAV and
F/NAV), so we parse the fixed-width format directly. Only the broadcast-orbit fields needed for the
IS-GPS-200 / Galileo OS-SIS-ICD propagation are kept.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

# Broadcast-orbit field names, in file order, after the SV/epoch/clock line (7 lines x 4 values).
_FIELDS = {
    "G": [
        "IODE", "Crs", "DeltaN", "M0",
        "Cuc", "e", "Cus", "sqrtA",
        "Toe", "Cic", "Omega0", "Cis",
        "i0", "Crc", "omega", "OmegaDot",
        "IDOT", "CodesL2", "Week", "L2Pflag",
        "SVacc", "health", "TGD", "IODC",
        "TransTime", "FitIntvl", "spare0", "spare1",
    ],
    "E": [
        "IODnav", "Crs", "DeltaN", "M0",
        "Cuc", "e", "Cus", "sqrtA",
        "Toe", "Cic", "Omega0", "Cis",
        "i0", "Crc", "omega", "OmegaDot",
        "IDOT", "DataSrc", "Week", "spare0",
        "SISA", "health", "BGDa", "BGDb",
        "TransTime", "spare1", "spare2", "spare3",
    ],
}


@dataclass(frozen=True)
class NavRecord:
    sv: str                 # e.g. "G05", "E11"
    toc: datetime           # clock reference epoch (system time, naive)
    af: tuple[float, float, float]
    p: dict                 # broadcast-orbit fields by name

    @property
    def system(self) -> str:
        return self.sv[0]


def _num(s: str) -> float:
    s = s.strip().replace("D", "E").replace("d", "e")
    return float(s) if s else 0.0


def _split19(line: str, start: int, n: int) -> list[float]:
    return [_num(line[start + 19 * k: start + 19 * (k + 1)]) for k in range(n)]


def read_nav(path: str | Path, systems: tuple[str, ...] = ("G", "E")) -> list[NavRecord]:
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        lines = fh.read().splitlines()

    i = 0
    while "END OF HEADER" not in lines[i]:
        if i == 0 and not lines[0][:9].strip().startswith("3"):
            raise ValueError(f"not a RINEX 3 file: {lines[0]!r}")
        i += 1
    i += 1

    # Lines per record by system (record line + broadcast-orbit lines).
    n_orbit_lines = {"G": 7, "E": 7, "J": 7, "C": 7, "I": 7, "R": 3, "S": 3}
    out: list[NavRecord] = []
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        sysc = line[0]
        if sysc not in n_orbit_lines:
            raise ValueError(f"unexpected record start at line {i + 1}: {line!r}")
        nlines = n_orbit_lines[sysc]
        if sysc in systems:
            sv = line[:3].replace(" ", "0")
            y, mo, d, h, mi, se = (int(line[4:8]), int(line[9:11]), int(line[12:14]),
                                   int(line[15:17]), int(line[18:20]), int(line[21:23]))
            af = tuple(_split19(line, 23, 3))
            vals: list[float] = []
            for k in range(1, nlines + 1):
                vals += _split19(lines[i + k].ljust(4 + 4 * 19), 4, 4)
            p = dict(zip(_FIELDS[sysc], vals))
            out.append(NavRecord(sv, datetime(y, mo, d, h, mi, se), af, p))
        i += 1 + nlines
    return out
