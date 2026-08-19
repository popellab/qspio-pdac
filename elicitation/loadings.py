"""pdac's between-patient axis elicitation: the vocabulary, and where it is read.

The arithmetic -- ``R = Lambda Lambda' + diag(psi^2)``, the communality clamp,
the dropped-axis report -- is :func:`vpop.prior.correlation_from_loadings` and is
not repeated here. What lives here is the part that is pdac's own: which words an
elicitor is allowed to say, what magnitude each word means, and how much of a
parameter the axes may explain. None of that is mathematics, so none of it
belongs in vpop.
"""
from __future__ import annotations

import json
from pathlib import Path

import yaml
from vpop.prior import correlation_from_loadings

__all__ = ["STRENGTH", "MAX_COMMUNALITY", "load_axes", "load_loadings",
           "build_correlation"]

#: Loading magnitude per strength bin. The squares are the share of a patient's
#: variation in that parameter the axis explains: 64%, 25%, 9%. Bins rather than
#: free numbers because an elicitation cannot support three significant figures,
#: and printing them invites a reader to believe them.
STRENGTH = {"primary": 0.8, "secondary": 0.5, "weak": 0.3}

#: Ceiling on a parameter's communality: at least 19% of every parameter's
#: variation stays idiosyncratic. Two claims at once, and both are pdac's. The
#: numerical one is that ``R`` comes out strictly positive definite, so eq:crn's
#: Cholesky cannot fail. The modelling one is that no parameter in this model is
#: fully determined by the axes -- a patient at the top of the desmoplasia axis
#: is not thereby pinned in every parameter loading on it.
MAX_COMMUNALITY = 0.81


def load_axes(path: Path | str) -> tuple[str, ...]:
    """The declared axis names, from ``parameters/omega_axes.yaml``."""
    doc = yaml.safe_load(Path(path).read_text()) or {}
    axes = doc.get("axes") or []
    return tuple(a["name"] if isinstance(a, dict) else str(a) for a in axes)


def load_loadings(path: Path | str) -> dict[str, list[dict]]:
    """``parameters/elicitation/drivers/loadings.json``, with this project's
    ``{strength, sign}`` vocabulary resolved to the signed number vpop takes.

    Resolved here rather than passed through, so a strength nobody defined is
    refused at the file that declared it. Left to vpop it would arrive as a
    ``KeyError`` on a dict the elicitor never saw.
    """
    # A list of per-parameter records, each carrying the elicitors' reasoning and
    # vote counts beside the loadings. Only ``name`` and ``loadings`` are read
    # here; the rest is the audit trail and belongs in the file rather than in a
    # matrix nobody can diff.
    records = json.loads(Path(path).read_text())
    out: dict[str, list[dict]] = {}
    for record in records:
        name, resolved = record["name"], []
        for load in record.get("loadings") or ():
            word = load["strength"]
            if word not in STRENGTH:
                raise ValueError(
                    f"{name}: loading strength {word!r} is not one this "
                    f"elicitation defines. Known: {sorted(STRENGTH)}")
            sign = -1.0 if str(load.get("sign", "+")).startswith("-") else 1.0
            resolved.append({"axis": load["axis"],
                             "loading": sign * STRENGTH[word]})
        out[name] = resolved
    return out


def build_correlation(names, *, axes_path: Path | str, loadings_path: Path | str):
    """eq:crn's ``R`` for ``names``, derived at call time. ``(R, axes)``.

    Derived rather than read from a stored matrix. A 271x271 matrix is not
    reviewable in a diff and would drift from the loadings that justify it; the
    two files are what a reader can actually argue with.

    An undeclared axis is FATAL here, where vpop only reports it. That split is
    deliberate: dropping the loading is the right arithmetic for a library, since
    inventing a factor nobody declared would be worse, but for this project an
    axis name that is not in ``omega_axes.yaml`` is a typo, and silently dropping
    it removes a correlation somebody asserted and argued for.
    """
    axes = load_axes(axes_path)
    R, _, unknown = correlation_from_loadings(
        names, load_loadings(loadings_path), axes,
        max_communality=MAX_COMMUNALITY)
    if unknown:
        raise ValueError(
            f"axis loadings name axes that {axes_path} does not declare: "
            f"{unknown}. An undeclared axis is a typo, and dropping it silently "
            f"would remove a correlation someone asserted.")
    return R, list(axes)
