"""Portable OpenFDA FAERS & Fisher Exact DDI Helper (Golden Science Kit).

100% portable: zero hardcoded user paths. Optionally accelerates via the
fleet's shared Bio-API cache when BIO_API_CACHE_DIR is set in the environment,
and falls back seamlessly to standalone urllib + local .cache/ for external
reproducibility on GitHub.

Enforces strict OpenFDA error semantics:
  - Returns empty match (0 count) ONLY when error.code == "NOT_FOUND" AND
    "no matches found" appears in error.message.
  - Raises RuntimeError on "Unknown resource", other 404/NOT_FOUND errors,
    429/5xx failures, or malformed responses.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special, stats

USER_AGENT = "jmbailey-bio-open-science/1.0"


def is_validated_openfda_not_found(err_obj: Any) -> bool:
    """Return True ONLY for validated OpenFDA zero-match NOT_FOUND payloads."""
    if not isinstance(err_obj, dict):
        return False
    code = str(err_obj.get("code", "")).upper()
    msg = str(err_obj.get("message", "")).lower()
    return code == "NOT_FOUND" and "no matches found" in msg


def fetch_openfda_json(
    url: str,
    cache_dir: Path | None = None,
    retries: int = 4,
    timeout: int = 30,
    min_sleep_s: float = 0.28,
) -> dict[str, Any]:
    """Fetch OpenFDA JSON with strict validated NOT_FOUND->0 vs real-error exception semantics."""
    if os.environ.get("BIO_API_CACHE_DIR"):
        try:
            import bio_api_cache  # type: ignore

            payload = bio_api_cache.fetch_openfda_json(url, timeout=timeout, retries=retries)
            if "error" in payload:
                if is_validated_openfda_not_found(payload["error"]):
                    return {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                raise RuntimeError(f"OpenFDA API error: {payload['error']}")
            return payload
        except ImportError:
            pass

    cfile: Path | None = None
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cfile = cache_dir / f"openfda_{hashlib.sha256(url.encode('utf-8')).hexdigest()[:24]}.json"
        if cfile.exists():
            cached = json.loads(cfile.read_text(encoding="utf-8"))
            if isinstance(cached, dict) and "error" in cached:
                if is_validated_openfda_not_found(cached["error"]):
                    return {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                raise RuntimeError(f"Cached OpenFDA API error: {cached['error']}")
            return cached

    last_err: Exception | None = None
    for attempt in range(retries + 1):
        if attempt > 0:
            time.sleep(min(2.0 ** attempt, 15.0))
        else:
            time.sleep(min_sleep_s)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
                if not isinstance(payload, dict):
                    raise RuntimeError(f"Non-object JSON from OpenFDA: {url}")
                if "error" in payload:
                    if is_validated_openfda_not_found(payload["error"]):
                        empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                        if cfile is not None:
                            cfile.write_text(json.dumps(empty), encoding="utf-8")
                        return empty
                    raise RuntimeError(f"OpenFDA API error: {payload['error']}")
                if "count=" not in url and "meta" not in payload:
                    raise RuntimeError(f"OpenFDA payload missing meta block: {url}")
                if cfile is not None:
                    cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as exc:
            raw = exc.read().decode("utf-8", errors="replace") if exc.fp else ""
            if exc.code == 404:
                try:
                    parsed = json.loads(raw)
                    err = parsed.get("error", {}) if isinstance(parsed, dict) else {}
                    if is_validated_openfda_not_found(err):
                        empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                        if cfile is not None:
                            cfile.write_text(json.dumps(empty), encoding="utf-8")
                        return empty
                    raise RuntimeError(f"OpenFDA HTTP 404 ({err.get('code', '')}): {err.get('message', raw[:200])}") from exc
                except RuntimeError:
                    raise
                except Exception as parse_exc:
                    raise RuntimeError(f"OpenFDA HTTP 404 unparseable body: {raw[:200]}") from parse_exc
            if exc.code in {429, 500, 502, 503, 504} and attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA HTTP {exc.code}: {raw[:200]}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA network failure after {retries + 1} tries: {exc}") from exc

    raise RuntimeError(f"OpenFDA exhausted retries for {url}: {last_err}")


def haldane_or_ci95(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    """Compute Odds Ratio and Woolf 95% CI with Haldane-Anscombe 0.5 continuity correction when needed."""
    if min(a, b, c, d) < 0:
        raise ValueError(f"Invalid negative 2x2 cell: a={a}, b={b}, c={c}, d={d}")
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if 0.0 in (aa, bb, cc, dd):
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    odds_ratio = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(odds_ratio) - 1.959963984540054 * se)
    hi = math.exp(math.log(odds_ratio) + 1.959963984540054 * se)
    return odds_ratio, lo, hi


def _log_comb(n: float, k: float) -> float:
    return float(special.gammaln(n + 1.0) - special.gammaln(k + 1.0) - special.gammaln(n - k + 1.0))


def exact_fisher_with_log10p(a: int, b: int, c: int, d: int) -> tuple[float, float, str]:
    """Two-sided exact Fisher test retaining full float precision plus exact underflow -log10(p).

    Returns (p_float, neg_log10_p, p_display) where p_display uses '<1e-308' whenever
    IEEE-754 float64 underflows to literal 0.0, paired with exact hypergeometric -log10(p).
    """
    if min(a, b, c, d) < 0:
        raise ValueError(f"Invalid negative 2x2 cell for Fisher exact: a={a}, b={b}, c={c}, d={d}")
    _, p_raw = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    p_val = float(p_raw)
    if p_val > 0.0:
        neg_log10 = max(0.0, -math.log10(p_val))
        return p_val, neg_log10, f"{p_val:.6g}"

    # IEEE-754 float64 underflow (p < ~1e-308): exact two-sided probability-order log-hypergeometric sum
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n_tot = r1 + r2
    lo_k = max(0, c1 - r2)
    hi_k = min(r1, c1)
    log_denom = _log_comb(n_tot, c1)
    ks = np.arange(lo_k, hi_k + 1, dtype=np.float64)
    log_pmfs = (
        special.gammaln(r1 + 1.0) - special.gammaln(ks + 1.0) - special.gammaln(r1 - ks + 1.0)
        + special.gammaln(r2 + 1.0) - special.gammaln(c1 - ks + 1.0) - special.gammaln(r2 - (c1 - ks) + 1.0)
        - log_denom
    )
    obs_logp = float(log_pmfs[a - lo_k])
    tail_lp = log_pmfs[log_pmfs <= obs_logp + 1e-12]
    max_lp = float(np.max(tail_lp))
    two_sided_logp = min(0.0, max_lp + math.log(float(np.sum(np.exp(tail_lp - max_lp)))))
    neg_log10 = -two_sided_logp / math.log(10.0)
    return 0.0, neg_log10, "<1e-308"
