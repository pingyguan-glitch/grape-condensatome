#!/usr/bin/env python3
"""Minimal PlantLLPS web scoring client (stdlib only).

Posts FASTA to POST /api/score against the public Fly host or a local server.

Examples:
  python3 examples/score_client.py
  python3 examples/score_client.py --base-url http://127.0.0.1:8765
  python3 examples/score_client.py --fasta public/examples/score_demo.fasta
  python3 examples/score_client.py --sequence MTMTHWPKILFCFSLPNVSL --id F6HET4
"""

from __future__ import annotations

import argparse
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

DEFAULT_BASE = "https://grape-condensatome.fly.dev"
LOCAL_BASE = "http://127.0.0.1:8765"
# Short MAP65-1 N-terminal window (demo only; full sample is score_demo.fasta).
DEMO_FASTA = (
    ">F6HET4_demo\n"
    "MTMTHWPKILFCFSLPNVSLMRGICPPFCHQQIWDEVGESDEERDKMLLQLEQECLDVYK\n"
)


def post_score(
    base_url: str,
    *,
    fasta: str,
    protein_id: str = "QUERY",
    timeout: float = 120.0,
) -> dict:
    url = base_url.rstrip("/") + "/api/score"
    body = json.dumps({"fasta": fasta, "protein_id": protein_id}).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=body,
        method="POST",
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "plantllps-score-client/1.0",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        raw = e.read().decode("utf-8", errors="replace")
        try:
            return json.loads(raw)
        except json.JSONDecodeError:
            return {"ok": False, "error": raw or str(e), "status": e.code}


def load_fasta(path: Path | None, sequence: str | None, default_id: str) -> str:
    if path is not None:
        text = path.read_text(encoding="utf-8")
        if not text.strip():
            raise SystemExit(f"Empty FASTA: {path}")
        return text
    if sequence:
        seq = "".join(sequence.split()).upper()
        return f">{default_id}\n{seq}\n"
    return DEMO_FASTA


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description="POST FASTA to PlantLLPS /api/score (Fly or localhost)."
    )
    p.add_argument(
        "--base-url",
        default=DEFAULT_BASE,
        help=f"API origin (default: {DEFAULT_BASE}; local: {LOCAL_BASE})",
    )
    p.add_argument(
        "--local",
        action="store_true",
        help=f"Shortcut for --base-url {LOCAL_BASE}",
    )
    p.add_argument(
        "--fasta",
        type=Path,
        help="Multi-FASTA file (default: short built-in demo)",
    )
    p.add_argument("--sequence", help="Single raw amino-acid sequence")
    p.add_argument(
        "--id",
        default="QUERY",
        help="Default protein_id when paste has no FASTA header",
    )
    p.add_argument(
        "--timeout",
        type=float,
        default=120.0,
        help="HTTP timeout seconds (default 120)",
    )
    p.add_argument(
        "--pretty",
        action="store_true",
        default=True,
        help="Pretty-print JSON (default)",
    )
    p.add_argument(
        "--compact",
        action="store_true",
        help="One-line JSON",
    )
    args = p.parse_args(argv)
    base = LOCAL_BASE if args.local else args.base_url
    fasta = load_fasta(args.fasta, args.sequence, args.id)
    payload = post_score(base, fasta=fasta, protein_id=args.id, timeout=args.timeout)
    indent = None if args.compact else 2
    print(json.dumps(payload, indent=indent, sort_keys=args.compact is False))
    if not payload.get("ok"):
        return 1
    # Brief human summary to stderr so JSON on stdout stays pipeable.
    n = payload.get("n")
    ver = payload.get("version")
    results = payload.get("results") or []
    print(f"# ok n={n} version={ver} base={base}", file=sys.stderr)
    for r in results[:10]:
        pid = r.get("protein_id")
        score = r.get("score_plantllps")
        tier = r.get("tier")
        pct = r.get("percentile_grape")
        print(
            f"#   {pid}: PlantLLPS={score} tier={tier} grape%ile={pct}",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
