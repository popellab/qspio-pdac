#!/usr/bin/env python3
"""Cross-model mechanistic audit of the QSPIO-PDAC model.

Bundles the immune/stromal-arm module code and sends it to an OpenAI model
(default gpt-5.5) for an *independent* code-grounded audit. The point is
decorrelation: three prior Claude passes share a blind spot (a verified
High-severity double-count was caught by only 1 of 3), so a different model
architecture is the right instrument for the lines Claude systematically skips.

Runs server-side (background) by default: a long blocking call can wedge on the held
connection (server done, but bytes never arrive) and only unblock at the read timeout,
so we submit + poll by stored ID instead — immune to client timeout / process death.

Usage:
    .venv/bin/python scripts/cross_model_audit.py                  # background (default)
    .venv/bin/python scripts/cross_model_audit.py --self-test      # fast plumbing check
    .venv/bin/python scripts/cross_model_audit.py --dry-run        # bundle only, no API call
    .venv/bin/python scripts/cross_model_audit.py --no-background  # fragile blocking call

Output: notes/model/mechanism_audit_gpt5/ (response.md + the exact prompt sent).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import sys
import time
from pathlib import Path

from openai import APITimeoutError, BadRequestError, OpenAI

REPO = Path(__file__).resolve().parent.parent

# Modules the three prior audits actually read (immune + stromal arms).
# Edit this list to widen/narrow scope; PK/drug modules are deliberately omitted.
BUNDLE_FILES = [
    "scripts/immune_oncology_model_PDAC.m",          # model assembly
    "core/model_compilation/simbio_init.m",
    "core/modules/cancer_module.m",
    "core/modules/Teff_module.m",
    "core/modules/Treg_module.m",
    "core/modules/Th_module.m",
    "core/modules/APC_module.m",
    "core/modules/gvax_module.m",
    "core/modules/macrophage_module.m",
    "core/modules/phagocytosis_module.m",
    "core/modules/cytokine_tcell_module.m",
    "core/modules/fibroblast_module_enhanced.m",
    "core/modules/antigen_module.m",
    "core/modules/antigen_rate.m",
    "core/modules/checkpoint_module.m",
    "core/modules/MDSC_module.m",
    "core/modules/NK_module.m",
    "core/modules/chemotaxis_module.m",
    "core/modules/CCL5_Treg_module.m",
    "core/modules/hypoxia_module.m",
    "core/modules/TCR_KPR_module.m",
    # Parameter defaults — needed to catch magnitude tells (e.g. a burst factor
    # multiplied on top of a division-destiny 2^N). Comment out to shrink the bundle.
    "parameters/parameters_PDAC.m",
]

SYSTEM_PROMPT = (
    "You are a quantitative systems pharmacology (QSP) modeler auditing a "
    "SimBiology model of pancreatic ductal adenocarcinoma (PDAC) immunotherapy. "
    "You reason from the reaction-rate code itself, not from prose descriptions. "
    "You never fabricate citations; when you cite, name a real paper you are "
    "confident exists, otherwise say 'estimated' or 'no specific source'."
)

AUDIT_PROMPT = """\
This is an **independent, code-grounded mechanistic audit** of a QSPIO-PDAC
SimBiology model. The bundled files are the model assembly and the immune/stromal
reaction modules. Each `addreaction(...)` / `set(reaction,'ReactionRate',...)` /
`addrule(...)` defines a mechanism. Audit the **adaptive/immune and stromal arms**:
GVAX vaccine priming, dendritic cells (cDC1/cDC2), CD8 effector/tumor-killing,
macrophages/TAM, CAFs+ECM, core tumor growth, the tumor carrying capacity, Treg,
and Th.

For each arm, identify mechanisms that are:
  (A) **implemented with a questionable functional form** — wrong Hill/driver/sign,
      double-counting, wrong target compartment, comment-contradicts-code, or a
      parameter magnitude that betrays a structural error;
  (B) **biologically required but absent**;
  (C) **extraneous, redundant, dead, or not real**.

**Prioritize category (A) code-level defects** — double-counts, wrong-compartment
targets, sign/driver errors, and places where an inline comment contradicts the
installed rule. These are where a fresh reviewer adds the most value. Use the
parameter defaults (parameters_PDAC.m) to check magnitudes where a functional-form
concern depends on the operating point.

For every finding give: a short ID, the tag (A/B/C), a severity (High/Medium/Low),
the specific file + the rate/rule expression you are reacting to (quote it), why it
is wrong from the biology, and a concrete fix. Justify from primary literature where
you can; do not invent DOIs or author/title tuples.

State up front whether this was a static read or whether you ran anything, and note
any file you found too truncated to audit. End with a summary table (ID, tag, arm,
severity, one-line).

Return a single prose/markdown response. Do NOT produce LaTeX, a BibTeX file, or a
formal reference list — cite papers inline in parentheses (author, year) only where
you are confident, and otherwise just state the biological reasoning.

=== BUNDLED MODEL CODE ===

{bundle}
"""


def load_env_key(env_path: Path, key_name: str) -> str:
    """Minimal .env parser (no python-dotenv dependency)."""
    if not env_path.exists():
        sys.exit(f"error: {env_path} not found")
    for raw in env_path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, _, v = line.partition("=")
        if k.strip() == key_name:
            return v.strip().strip('"').strip("'")
    sys.exit(f"error: {key_name} not found in {env_path}")


def build_bundle(files: list[str]) -> str:
    chunks = []
    for rel in files:
        p = REPO / rel
        if not p.exists():
            print(f"  warning: skipping missing file {rel}", file=sys.stderr)
            continue
        text = p.read_text(errors="replace")
        chunks.append(
            f"\n----- FILE: {rel} ({len(text.splitlines())} lines) -----\n{text}"
        )
        print(f"  bundled {rel} ({len(text):,} bytes)", file=sys.stderr)
    return "\n".join(chunks)


def _create_with_summary_fallback(client, request, args, **extra):
    """responses.create that drops ONLY the summary param on a summary-specific
    BadRequest (summary is org-gated); never lowers the effort."""
    reasoning = {"effort": args.reasoning_effort}
    if args.reasoning_summary != "none":
        reasoning["summary"] = args.reasoning_summary
    try:
        return client.responses.create(reasoning=reasoning, **extra, **request)
    except BadRequestError as exc:
        if "summary" in str(exc).lower() and args.reasoning_summary != "none":
            print(
                f"  summary rejected ({exc}); retrying effort-only "
                "(effort preserved, NOT degraded)",
                file=sys.stderr,
            )
            return client.responses.create(
                reasoning={"effort": args.reasoning_effort}, **extra, **request
            )
        raise


def call_with_effort(client, request, args):
    """One call at the requested reasoning effort. Returns (resp, elapsed_seconds).

    Foreground (default): a single blocking call; timeouts propagate so the caller
    can fail loudly instead of degrading to the server-default effort.

    Background (--background): submits with background=True (returns immediately with
    a stored ID), then polls retrieve(id) until terminal. Immune to client timeout
    and to this process dying — the server finishes it and it stays retrievable by ID.
    """
    t0 = time.monotonic()
    if getattr(args, "background", False):
        resp = _create_with_summary_fallback(client, request, args, background=True)
        rid = resp.id
        print(
            f"  BACKGROUND id={rid} status={resp.status} — server-side; "
            "recoverable by this ID even if the script/host dies.",
            file=sys.stderr,
        )
        terminal = {"completed", "failed", "cancelled", "incomplete", "expired"}
        while resp.status not in terminal:
            time.sleep(args.poll_interval)
            resp = client.responses.retrieve(rid)
            print(
                f"  [{int(time.monotonic() - t0)}s] status={resp.status}",
                file=sys.stderr,
            )
        return resp, time.monotonic() - t0
    resp = _create_with_summary_fallback(client, request, args)
    return resp, time.monotonic() - t0


def applied_effort(resp):
    """The reasoning effort the server actually applied (echoed in the response)."""
    return getattr(getattr(resp, "reasoning", None), "effort", None)


def run_self_test(args) -> int:
    """Fast plumbing check: tiny prompt, confirm the APPLIED effort == requested."""
    key = load_env_key(REPO / ".env", args.key_name)
    client = OpenAI(api_key=key, timeout=args.timeout, max_retries=args.max_retries)
    request = dict(
        model=args.model,
        input=[{"role": "user", "content": "Reply with exactly: SELFTEST_OK"}],
        text={"verbosity": "low"},
    )
    print(
        f"[self-test] model={args.model} requested_effort={args.reasoning_effort} "
        f"timeout={args.timeout}s max_retries={args.max_retries}",
        file=sys.stderr,
    )
    # Self-test forces the foreground path: a trivial prompt returns in seconds and
    # never wedges, so polling would only add latency to a plumbing check.
    fg_args = argparse.Namespace(**{**vars(args), "background": False})
    try:
        resp, elapsed = call_with_effort(client, request, fg_args)
    except APITimeoutError:
        print(
            f"[self-test] FAIL: timed out after {args.timeout}s even on a trivial prompt.",
            file=sys.stderr,
        )
        return 1
    applied = applied_effort(resp)
    u = getattr(resp, "usage", None)
    rt = getattr(getattr(u, "output_tokens_details", None), "reasoning_tokens", None)
    print(f"[self-test] elapsed={elapsed:.1f}s status={resp.status}", file=sys.stderr)
    print(f"[self-test] output_text={resp.output_text!r}", file=sys.stderr)
    if u is not None:
        print(
            f"[self-test] usage: input={u.input_tokens} output={u.output_tokens} "
            f"reasoning={rt}",
            file=sys.stderr,
        )
    ok = applied == args.reasoning_effort
    verdict = "PASS" if ok else "FAIL"
    print(
        f"[self-test] {verdict}: requested_effort={args.reasoning_effort} "
        f"APPLIED_effort={applied}",
        file=sys.stderr,
    )
    if not ok:
        print(
            "[self-test] The server did NOT apply your requested effort. "
            "A real audit run would be mislabeled — do not trust it.",
            file=sys.stderr,
        )
    return 0 if ok else 1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default="gpt-5.5", help="OpenAI model id")
    ap.add_argument(
        "--key-name",
        default="OPENAI_API_KEY",
        help="Env var name in .env holding the API key",
    )
    ap.add_argument(
        "--reasoning-effort",
        default="xhigh",
        choices=["none", "minimal", "low", "medium", "high", "xhigh"],
        help="Reasoning effort; xhigh is the deepest (ignored if model rejects it)",
    )
    ap.add_argument(
        "--verbosity",
        default="high",
        choices=["low", "medium", "high"],
        help="Output verbosity (text.verbosity)",
    )
    ap.add_argument(
        "--reasoning-summary",
        default="auto",
        choices=["auto", "concise", "detailed", "none"],
        help="Capture a summary of the model's reasoning trace",
    )
    ap.add_argument(
        "--timeout",
        type=float,
        default=5400.0,
        help="Client read timeout in seconds (default 5400 = 90 min, so xhigh can finish)",
    )
    ap.add_argument(
        "--max-retries",
        type=int,
        default=0,
        help="SDK retries on timeout/transient errors (default 0 — fail fast, don't burn time)",
    )
    ap.add_argument(
        "--background",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run server-side (DEFAULT): returns an ID immediately, survives client "
        "timeout / process death; the script polls the stored response by ID. A long "
        "blocking call (--no-background) can wedge on the held connection — server done "
        "but bytes never arrive — and only unblock at the read timeout. Use "
        "--no-background only for short jobs.",
    )
    ap.add_argument(
        "--poll-interval",
        type=float,
        default=30.0,
        help="Seconds between status polls in --background mode (default 30)",
    )
    ap.add_argument(
        "--out-dir",
        default="notes/model/mechanism_audit_gpt5",
        help="Directory for the response + prompt",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Bundle files and write the prompt, but do not call the API",
    )
    ap.add_argument(
        "--self-test",
        action="store_true",
        help="Send a tiny prompt (not the bundle) to verify plumbing: confirms the "
        "server APPLIES the requested effort and the timeout works. Seconds, ~free.",
    )
    args = ap.parse_args()

    if args.self_test:
        sys.exit(run_self_test(args))

    print("Bundling files...", file=sys.stderr)
    bundle = build_bundle(BUNDLE_FILES)
    prompt = AUDIT_PROMPT.format(bundle=bundle)
    approx_tokens = len(prompt) // 4
    print(
        f"Prompt: {len(prompt):,} chars (~{approx_tokens:,} tokens)", file=sys.stderr
    )

    out_dir = REPO / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    (out_dir / f"prompt_{stamp}.md").write_text(prompt)
    print(f"Wrote prompt -> {out_dir / f'prompt_{stamp}.md'}", file=sys.stderr)

    if args.dry_run:
        print("Dry run — no API call made.", file=sys.stderr)
        return

    key = load_env_key(REPO / ".env", args.key_name)
    print(f"Using key {args.key_name}=***{key[-4:]} model={args.model}", file=sys.stderr)
    client = OpenAI(api_key=key, timeout=args.timeout, max_retries=args.max_retries)

    print(
        f"Calling API (requested effort={args.reasoning_effort}, verbosity={args.verbosity}, "
        f"timeout={args.timeout}s, max_retries={args.max_retries})...",
        file=sys.stderr,
    )
    request = dict(
        model=args.model,
        input=[
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": prompt},
        ],
        text={"verbosity": args.verbosity},
    )

    wall_start = _dt.datetime.now()
    try:
        resp, elapsed = call_with_effort(client, request, args)
    except APITimeoutError:
        print(
            f"\nERROR: timed out after {args.timeout}s at effort={args.reasoning_effort}. "
            "NOT falling back to a weaker effort. Raise --timeout or lower "
            "--reasoning-effort, then re-run.",
            file=sys.stderr,
        )
        raise
    mins, secs = divmod(int(elapsed), 60)
    elapsed_str = f"{mins}m {secs}s ({elapsed:.1f}s)"
    print(f"\nAPI call took {elapsed_str}", file=sys.stderr)

    # The effort the SERVER actually applied (echoed in the response), not requested.
    eff_applied = applied_effort(resp)
    if eff_applied == args.reasoning_effort:
        print(f"Confirmed applied effort = {eff_applied}", file=sys.stderr)
    else:
        print(
            f"WARNING: requested effort={args.reasoning_effort} but server APPLIED "
            f"effort={eff_applied} — this run is NOT the effort you asked for.",
            file=sys.stderr,
        )

    text = resp.output_text
    # Pull any reasoning-summary text the model emitted.
    summary_parts = []
    for item in getattr(resp, "output", []) or []:
        if getattr(item, "type", None) == "reasoning":
            for s in getattr(item, "summary", []) or []:
                summary_parts.append(getattr(s, "text", str(s)))
    summary_text = "\n\n".join(p for p in summary_parts if p)

    # Token usage, if the API returned it.
    usage = getattr(resp, "usage", None)
    usage_d = {}
    if usage is not None:
        for k in ("input_tokens", "output_tokens", "total_tokens"):
            usage_d[k] = getattr(usage, k, None)
        details = getattr(usage, "output_tokens_details", None)
        if details is not None:
            usage_d["reasoning_tokens"] = getattr(details, "reasoning_tokens", None)
    usage_str = (
        ", ".join(f"{k}={v}" for k, v in usage_d.items() if v is not None)
        or "unavailable"
    )
    print(f"Token usage: {usage_str}", file=sys.stderr)

    out_path = out_dir / f"response_{stamp}.md"
    eff_note = (
        f"effort={eff_applied}"
        if eff_applied == args.reasoning_effort
        else f"effort={eff_applied} (requested {args.reasoning_effort} — DEGRADED)"
    )
    header = (
        f"# Cross-model audit ({args.model}, {eff_note}, "
        f"verbosity={args.verbosity})\n\n"
        f"_Generated {stamp} | wall time {elapsed_str} | "
        f"tokens: {usage_str}_\n\n"
    )
    body = ""
    if summary_text:
        body += f"## Reasoning summary\n\n{summary_text}\n\n## Audit\n\n"
    out_path.write_text(header + body + text + "\n")
    print(f"Wrote response -> {out_path}", file=sys.stderr)

    # Append a persistent run-log entry (one JSON object per line).
    log_path = out_dir / "run_log.jsonl"
    log_entry = {
        "stamp": stamp,
        "started": wall_start.isoformat(timespec="seconds"),
        "model": args.model,
        "reasoning_effort_requested": args.reasoning_effort,
        "reasoning_effort_applied": eff_applied,
        "verbosity": args.verbosity,
        "timeout_s": args.timeout,
        "elapsed_seconds": round(elapsed, 1),
        "prompt_chars": len(prompt),
        "prompt_tokens_est": approx_tokens,
        "response_id": getattr(resp, "id", None),
        "response_path": str(out_path.relative_to(REPO)),
        **{f"usage_{k}": v for k, v in usage_d.items()},
    }
    with log_path.open("a") as fh:
        fh.write(json.dumps(log_entry) + "\n")
    print(f"Logged run -> {log_path}", file=sys.stderr)

    print("\n" + "=" * 70 + "\n")
    print(text)


if __name__ == "__main__":
    main()
