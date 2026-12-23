"""Build a portable viewer of the exact cell-centre masks and score arrays."""

import base64
import json
from pathlib import Path

import numpy as np

from .experiment import SITES, arrays, fields
from .p10 import support


def pack():
    def grid(mask, values, steps):
        return dict(
            shape=mask.shape,
            indices=np.flatnonzero(mask).tolist(),
            steps=steps,
            frames=[base64.b64encode(v.astype("<f4").tobytes()).decode("ascii") for v in values],
        )

    with arrays("placement") as f:
        mask = np.unpackbits(f["packed"][84], count=98, axis=-1).any(0)
        data = {"p10": grid(mask, [support(f["raw"][:, :33])[:, 9:]], [1, 0.25])}
    for site in SITES:
        mask, combined, daily = fields(site)
        frames = [combined, *daily] if len(daily) > 1 else [combined]
        data[site] = grid(mask, frames, [1, 1] if site == "shaft" else [4, 4])
    return data


def build(dest):
    root = Path(__file__).parent
    page = (root / "viewer.html").read_text()
    page = page.replace("/*render*/", (root / "render.js").read_text())
    page = page.replace("REPLAY_PAYLOAD", json.dumps(pack(), separators=(",", ":")))
    Path(dest).write_text(page)
