"""Import and export tanaylab/misha.browser YAML configurations.

Schema reference: https://github.com/tanaylab/misha.browser
(vignettes/misha-browser-yaml.Rmd and R/config.R).
"""

from __future__ import annotations

import math
import os
import re
from pathlib import Path
from typing import Any

import yaml


# Subset of common R named colors that are not valid CSS hex strings (plus grey0..grey100).
_R_COLOR_MAP: dict[str, str] = {
    "black": "#000000",
    "white": "#ffffff",
    "red": "#ef4444",
    "blue": "#3b82f6",
    "green": "#22c55e",
    "orange": "#f97316",
    "darkorange": "#ff8c00",
    "purple": "#a855f7",
    "navy": "#1e3a8a",
    "yellow": "#eab308",
    "gold": "#ffd700",
    "cyan": "#06b6d4",
    "magenta": "#d946ef",
    "pink": "#ec4899",
    "brown": "#a52a2a",
    "violet": "#8b5cf6",
    "darkred": "#8b0000",
    "darkblue": "#00008b",
    "darkgreen": "#006400",
    "steelblue": "#4682b4",
    "firebrick": "#b22222",
    "forestgreen": "#228b22",
    "royalblue": "#4169e1",
    "dodgerblue": "#1e90ff",
    "tomato": "#ff6347",
    "salmon": "#fa8072",
    "coral": "#ff7f50",
    "turquoise": "#40e0d0",
    "teal": "#14b8a6",
    "maroon": "#800000",
    "olive": "#808000",
    "slategray": "#708090",
    "slategrey": "#708090",
    "grey": "#808080",
    "gray": "#808080",
    "lightgrey": "#d3d3d3",
    "lightgray": "#d3d3d3",
    "darkgrey": "#a9a9a9",
    "darkgray": "#a9a9a9",
}

_DEFAULT_PALETTE = [
    "#38bdf8",
    "#a855f7",
    "#22c55e",
    "#f97316",
    "#ec4899",
    "#14b8a6",
    "#eab308",
    "#6366f1",
    "#fb7185",
    "#84cc16",
]

_STYLE_TO_PLOT_TYPE = {
    "line": "line",
    "area": "area",
    "bar": "histogram",
    "points": "point",
}

_PLOT_TYPE_TO_STYLE = {
    "line": "line",
    "area": "area",
    "histogram": "bar",
    "bar": "bar",
    "point": "points",
    "points": "points",
}


def r_color_to_hex(color: Any, fallback: str = "#38bdf8") -> str:
    """Convert an R/ggplot color name or hex color into a browser-safe CSS hex color."""
    if not color or not isinstance(color, str):
        return fallback
    s = color.strip()
    if re.match(r"^#[0-9a-fA-F]{3,8}$", s):
        return s
    low = s.lower()
    if low in _R_COLOR_MAP:
        return _R_COLOR_MAP[low]
    m = re.match(r"^gr[ae]y(\d{1,3})$", low)
    if m:
        pct = max(0, min(100, int(m.group(1))))
        v = round(pct * 255 / 100)
        return f"#{v:02x}{v:02x}{v:02x}"
    if re.match(r"^[a-zA-Z]{3,20}$", s):
        return low
    return fallback


def py_expr_to_r(expr: str) -> str:
    """Best-effort translation of common pymisha NumPy expressions to R misha syntax."""
    out = expr.strip()
    replacements = [
        (r"\bnp\.isnan\s*\(", "is.na("),
        (r"\bnp\.where\s*\(", "ifelse("),
        (r"\bnp\.maximum\s*\(", "pmax("),
        (r"\bnp\.minimum\s*\(", "pmin("),
        (r"\bnp\.log2\s*\(", "log2("),
        (r"\bnp\.log10\s*\(", "log10("),
        (r"\bnp\.log\s*\(", "log("),
        (r"\bnp\.sqrt\s*\(", "sqrt("),
        (r"\bnp\.abs\s*\(", "abs("),
    ]
    for pat, repl in replacements:
        out = re.sub(pat, repl, out)
    return out


def _rewrite_variadic_r_call(expr: str, r_name: str, py_fn: str) -> str:
    """Rewrite R variadic ``pmax``/``pmin`` calls into nested binary NumPy calls."""
    out: list[str] = []
    n = len(expr)
    name_len = len(r_name)
    i = 0
    while i < n:
        ch = expr[i]
        if ch in ("'", '"'):
            quote = ch
            j = i + 1
            while j < n:
                if expr[j] == "\\" and j + 1 < n:
                    j += 2
                    continue
                if expr[j] == quote:
                    j += 1
                    break
                j += 1
            out.append(expr[i:j])
            i = j
            continue
        if (
            expr[i : i + name_len] == r_name
            and (i == 0 or (not expr[i - 1].isalnum() and expr[i - 1] not in ("_", ".")))
        ):
            j = i + name_len
            while j < n and expr[j].isspace():
                j += 1
            if j < n and expr[j] == "(":
                depth = 1
                k = j + 1
                args: list[str] = []
                arg_start = k
                while k < n and depth > 0:
                    ck = expr[k]
                    if ck in ("'", '"'):
                        q = ck
                        k += 1
                        while k < n:
                            if expr[k] == "\\" and k + 1 < n:
                                k += 2
                                continue
                            if expr[k] == q:
                                k += 1
                                break
                            k += 1
                        continue
                    if ck == "(":
                        depth += 1
                    elif ck == ")":
                        depth -= 1
                        if depth == 0:
                            args.append(expr[arg_start:k])
                            break
                    elif ck == "," and depth == 1:
                        args.append(expr[arg_start:k])
                        arg_start = k + 1
                    k += 1
                if depth == 0:
                    cleaned_args: list[str] = []
                    for a in args:
                        a_s = a.strip()
                        if not a_s or re.match(r"^na\.rm\s*=", a_s):
                            continue
                        cleaned_args.append(_rewrite_variadic_r_call(a_s, r_name, py_fn))
                    if len(cleaned_args) >= 2:
                        folded = cleaned_args[-1]
                        for prev in reversed(cleaned_args[:-1]):
                            folded = f"{py_fn}({prev}, {folded})"
                        out.append(folded)
                    elif len(cleaned_args) == 1:
                        out.append(cleaned_args[0])
                    else:
                        out.append(expr[i : k + 1])
                    i = k + 1
                    continue
        out.append(ch)
        i += 1
    return "".join(out)


def r_expr_to_py(expr: str) -> str:
    """Best-effort translation of common R misha expressions to pymisha NumPy syntax."""
    out = expr.strip()
    out = _rewrite_variadic_r_call(out, "pmax", "np.maximum")
    out = _rewrite_variadic_r_call(out, "pmin", "np.minimum")
    replacements = [
        (r"\bis\.na\s*\(", "np.isnan("),
        (r"\bifelse\s*\(", "np.where("),
        (r"(?<!\.)\blog2\s*\(", "np.log2("),
        (r"(?<!\.)\blog10\s*\(", "np.log10("),
        (r"(?<!\.)\blog\s*\(", "np.log("),
        (r"(?<!\.)\bsqrt\s*\(", "np.sqrt("),
        (r"(?<!\.)\babs\s*\(", "np.abs("),
    ]
    for pat, repl in replacements:
        out = re.sub(pat, repl, out)
    return out


def _sanitize_vtrack_name(raw: str, used: set[str]) -> str:
    base = re.sub(r"[^A-Za-z0-9_.]+", "_", raw.strip()).strip("._") or "vt"
    base = re.sub(r"\.{2,}", ".", base)
    if base[0].isdigit():
        base = f"v_{base}"
    if base.startswith("_mb_"):
        base = f"u{base}"
    cand = base
    i = 2
    while cand in used:
        cand = f"{base}_{i}"
        i += 1
    used.add(cand)
    return cand


_YAML11_BOOL_KEYS = frozenset({"y", "n", "yes", "no", "on", "off", "true", "false"})


class _RCompatSafeDumper(yaml.SafeDumper):
    """SafeDumper that quotes YAML 1.1 bool-like mapping keys for R's yaml::read_yaml()."""

    def represent_mapping(self, tag: str, mapping: Any, flow_style: bool | None = None) -> yaml.MappingNode:
        node = super().represent_mapping(tag, mapping, flow_style=flow_style)
        for k_node, _v_node in node.value:
            if (
                isinstance(k_node, yaml.ScalarNode)
                and k_node.tag == "tag:yaml.org,2002:str"
                and k_node.value.lower() in _YAML11_BOOL_KEYS
            ):
                k_node.style = '"'
        return node


def _parse_positive_int(val: Any) -> int | None:
    if isinstance(val, bool) or val is None:
        return None
    if isinstance(val, int):
        return val if val >= 1 else None
    if isinstance(val, str):
        s = val.strip()
        if s.isdigit():
            n = int(s)
            return n if n >= 1 else None
    return None


def resolve_yaml_misha_root(yaml_path: str | Path, profile: str | None = None) -> str | None:
    """Resolve misha_root from a misha.browser YAML file's profiles section."""
    p = Path(yaml_path).expanduser().resolve()
    data = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    if not isinstance(data, dict):
        return None
    env_root = os.environ.get("MISHA_BROWSER_SERVER_ROOT", "").strip()
    if env_root:
        return env_root
    profiles = data.get("profiles")
    if profile is not None and str(profile).strip() != "":
        if not (isinstance(profiles, dict) and profile in profiles):
            avail = ", ".join(sorted(str(k) for k in profiles)) if isinstance(profiles, dict) else "(none)"
            raise ValueError(f"Profile '{profile}' not found in {p}. Available profiles: {avail}.")
        chosen = profiles[profile]
        if isinstance(chosen, dict) and chosen.get("misha_root"):
            root = str(chosen["misha_root"]).strip()
            if root and not root.startswith("<"):
                return root
    elif isinstance(profiles, dict) and profiles:
        chosen = None
        if (
            "server" in profiles
            and isinstance(profiles["server"], dict)
            and profiles["server"].get("misha_root")
            and Path(str(profiles["server"]["misha_root"])).expanduser().exists()
        ):
            chosen = profiles["server"]
        elif "local" in profiles and isinstance(profiles["local"], dict):
            chosen = profiles["local"]
        else:
            first = next(iter(profiles.values()))
            if isinstance(first, dict):
                chosen = first
        if isinstance(chosen, dict) and chosen.get("misha_root"):
            root = str(chosen["misha_root"]).strip()
            if root and not root.startswith("<"):
                return root
    if data.get("misha_root"):
        root = str(data["misha_root"]).strip()
        if root and not root.startswith("<"):
            return root
    return None


def export_misha_browser_yaml(
    session: dict[str, Any],
    *,
    db_path: str,
    genome: str = "",
    gene_sets: dict[str, Any] | None = None,
    cytoband_set: str | None = None,
) -> str:
    """Export a mishadb-browser session dict into a tanaylab/misha.browser YAML string."""
    gene_sets = gene_sets or {}
    locus = session.get("locus") or {}
    chrom = str(locus.get("chrom") or "chr1")
    start = int(locus.get("start") or 0)
    end = int(locus.get("end") or 50_000)
    span = max(1, end - start)

    tracks = session.get("tracks") or []
    user_vtracks = session.get("vtracks") or []

    # Collect numeric binsizes & smoothing to choose plot.iterator & extraction_mode
    numeric_bins: list[int] = []
    any_auto = False
    any_smooth = False
    for t in tracks:
        if t.get("kind") in ("track", "expr", "heatmap"):
            parsed_b = _parse_positive_int(t.get("binsize", "auto"))
            if parsed_b is not None:
                numeric_bins.append(parsed_b)
            else:
                any_auto = True
            if int(t.get("smoothWindow") or 0) > 1:
                any_smooth = True

    base_iter = min(numeric_bins) if numeric_bins else 32
    # misha.browser skips smooth transforms in dynamic mode, so prefer fixed when smoothing is used
    extraction_mode = "fixed" if (any_smooth or (numeric_bins and not any_auto)) else "dynamic"

    used_vt_names: set[str] = set()
    yaml_vtracks: list[dict[str, Any]] = []
    colors: dict[str, str] = {}

    # 1. Export existing session virtual tracks
    for vt in user_vtracks:
        vname = str(vt.get("name") or "").strip()
        if not vname:
            continue
        used_vt_names.add(vname)
        entry: dict[str, Any] = {"name": vname}
        func = str(vt.get("func") or "avg")
        if func in ("kmer.frac", "kmer.count"):
            entry["func"] = func
            params: dict[str, Any] = {"kmer": str(vt.get("kmer") or "CG")}
            if vt.get("strand") not in (None, 0):
                params["strand"] = int(vt["strand"])
            entry["params"] = params
        else:
            if vt.get("src"):
                entry["src"] = str(vt["src"])
            entry["func"] = func
            if vt.get("params") not in (None, ""):
                entry["params"] = vt["params"]
        if vt.get("sshift"):
            entry["sshift"] = int(vt["sshift"])
        if vt.get("eshift"):
            entry["eshift"] = int(vt["eshift"])
        yaml_vtracks.append(entry)

    # 2. Build panels
    panels: list[dict[str, Any]] = []
    if cytoband_set:
        panels.append(
            {
                "name": "ideogram",
                "type": "ideogram",
                "cytoband_track": cytoband_set,
                "highlight_current": True,
                "height": 0.3,
            }
        )

    used_panel_names: set[str] = {"ideogram"}

    def unique_panel_name(raw: str) -> str:
        base = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw.strip()).strip("_") or "panel"
        cand = base
        k = 2
        while cand in used_panel_names:
            cand = f"{base}_{k}"
            k += 1
        used_panel_names.add(cand)
        return cand

    def build_transforms(t: dict[str, Any]) -> list[dict[str, Any]]:
        transforms: list[dict[str, Any]] = []
        sw = int(t.get("smoothWindow") or 0)
        if sw > 1:
            transforms.append({"type": "smooth", "window": sw})
        if t.get("logScale") or t.get("transform") == "log2":
            transforms.append({"type": "log2", "offset": 1})
        if t.get("zscore") or t.get("transform") == "zscore":
            transforms.append({"type": "zscore"})
        return transforms

    def build_hlines(t: dict[str, Any]) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        for hl in t.get("hlines") or []:
            if not isinstance(hl, dict):
                continue
            item: dict[str, Any] = {}
            if hl.get("y") is not None:
                try:
                    item["y"] = float(hl["y"])
                except (TypeError, ValueError):
                    continue
            elif hl.get("stat") in ("mean", "median", "quantile", "quantile_global"):
                item["stat"] = str(hl["stat"])
                if item["stat"] in ("quantile", "quantile_global"):
                    item["q"] = float(hl.get("q", 0.95))
            else:
                continue
            item["color"] = str(hl.get("color") or "#94a3b8")
            item["linetype"] = str(hl.get("linetype") or "dashed")
            if hl.get("label"):
                item["label"] = str(hl["label"])
            out.append(item)
        return out

    omitted_models = 0
    omitted_frags = 0
    for idx, t in enumerate(tracks):
        kind = t.get("kind")
        if kind in ("model", "model_2d"):
            omitted_models += 1
            continue
        if kind == "fragments":
            omitted_frags += 1
            continue
        height_px = float(t.get("height") or 86)
        panel_h = round(max(0.5, min(10.0, height_px / 45.0)), 2)

        if kind == "genes":
            panel: dict[str, Any] = {
                "name": unique_panel_name("genes"),
                "type": "annotation",
                "exon_source": gene_sets.get("exons") or "intervs.global.exon",
                "tss_source": gene_sets.get("tss") or "intervs.global.tss",
                "gene_label_field": gene_sets.get("label_field") or "geneSymbol",
                "color": str(t.get("color") or "navy"),
                "show_strand_arrows": True,
                "height": round(max(0.6, height_px / 65.0), 2),
            }
            panels.append(panel)

        elif kind == "interval":
            iv_name = str(t.get("intervalName") or "")
            if not iv_name:
                continue
            panels.append(
                {
                    "name": unique_panel_name(t.get("label") or iv_name),
                    "type": "intervals",
                    "intervals": iv_name,
                    "color": str(t.get("color") or "#14b8a6"),
                    "show_labels": True,
                    "height": round(max(0.5, height_px / 55.0), 2),
                }
            )

        elif kind == "track":
            tname = str(t.get("track") or "").strip()
            if not tname:
                continue
            func = str(t.get("func") or "avg")
            sshift = int(t.get("sshift") or 0)
            eshift = int(t.get("eshift") or 0)
            nan_as_zero = bool(t.get("nanAsZero"))

            ref_name = tname
            if sshift or eshift or nan_as_zero or func != "avg":
                ref_name = _sanitize_vtrack_name(f"vt_{tname.split('.')[-1]}_{idx + 1}", used_vt_names)
                vt_entry: dict[str, Any] = {
                    "name": ref_name,
                    "src": tname,
                    "func": func,
                }
                if sshift:
                    vt_entry["sshift"] = sshift
                if eshift:
                    vt_entry["eshift"] = eshift
                if nan_as_zero:
                    vt_entry["expression"] = f"ifelse(is.na({ref_name}), 0, {ref_name})"
                yaml_vtracks.append(vt_entry)

            color = str(t.get("color") or "#38bdf8")
            color_conflict = ref_name in colors and colors[ref_name] != color
            colors.setdefault(ref_name, color)
            plot_type = _STYLE_TO_PLOT_TYPE.get(str(t.get("style") or "area"), "area")
            panel_iter = _parse_positive_int(t.get("binsize")) or base_iter
            panel = {
                "name": unique_panel_name(t.get("label") or tname.split(".")[-1]),
                "type": "data",
                "tracks": [ref_name],
                "plot_type": plot_type,
                "color": color,
                "height": panel_h,
                "y_title": str(t.get("label") or tname),
                "show_legend": False,
            }
            if color_conflict:
                panel["colors"] = {ref_name: color}
            if panel_iter != base_iter:
                panel["iterator"] = panel_iter
            if plot_type == "area":
                panel["fill"] = color
            elif plot_type == "histogram":
                # Do NOT set `fill:` on histogram panels: misha.browser skips
                # scale_color_manual / scale_fill_manual when panel$fill is set.
                panel["bar_width"] = max(1, round(panel_iter * 0.85))
            if t.get("scaleMode") == "fixed" and t.get("yMin") is not None and t.get("yMax") is not None:
                panel["ylim"] = [float(t["yMin"]), float(t["yMax"])]
            elif isinstance(t.get("scaleMode"), str) and t["scaleMode"].startswith("group:"):
                panel["x_mishadb_scale_group"] = t["scaleMode"]
            sw = int(t.get("smoothWindow") or 0)
            if sw > 1:
                panel["smooth_window"] = sw
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            hlines = build_hlines(t)
            if hlines:
                panel["hlines"] = hlines
            panels.append(panel)

        elif kind == "expr":
            raw_expr = str(t.get("expr") or "").strip()
            if not raw_expr:
                continue
            r_expr = py_expr_to_r(raw_expr)
            if t.get("nanAsZero"):
                r_expr = f"ifelse(is.na({r_expr}), 0, {r_expr})"
            # If the expression is just an existing session vtrack name, reference it directly.
            if raw_expr in used_vt_names and not t.get("nanAsZero"):
                ref_name = raw_expr
            else:
                ref_name = _sanitize_vtrack_name(f"expr_{t.get('label') or idx + 1}", used_vt_names)
                yaml_vtracks.append({"name": ref_name, "expression": r_expr})

            color = str(t.get("color") or "#38bdf8")
            color_conflict = ref_name in colors and colors[ref_name] != color
            colors.setdefault(ref_name, color)
            plot_type = _STYLE_TO_PLOT_TYPE.get(str(t.get("style") or "area"), "line")
            panel_iter = _parse_positive_int(t.get("binsize")) or base_iter
            panel = {
                "name": unique_panel_name(t.get("label") or ref_name),
                "type": "data",
                "tracks": [ref_name],
                "plot_type": plot_type,
                "color": color,
                "height": panel_h,
                "y_title": str(t.get("label") or ref_name),
                "show_legend": False,
            }
            if color_conflict:
                panel["colors"] = {ref_name: color}
            if panel_iter != base_iter:
                panel["iterator"] = panel_iter
            if plot_type == "area":
                panel["fill"] = color
            elif plot_type == "histogram":
                panel["bar_width"] = max(1, round(panel_iter * 0.85))
            if t.get("scaleMode") == "fixed" and t.get("yMin") is not None and t.get("yMax") is not None:
                panel["ylim"] = [float(t["yMin"]), float(t["yMax"])]
            elif isinstance(t.get("scaleMode"), str) and t["scaleMode"].startswith("group:"):
                panel["x_mishadb_scale_group"] = t["scaleMode"]
            sw = int(t.get("smoothWindow") or 0)
            if sw > 1:
                panel["smooth_window"] = sw
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            hlines = build_hlines(t)
            if hlines:
                panel["hlines"] = hlines
            panels.append(panel)

        elif kind == "heatmap":
            hm_tracks = [str(x).strip() for x in (t.get("tracks") or []) if str(x).strip()]
            if not hm_tracks:
                continue
            func = str(t.get("func") or "")
            sshift = int(t.get("sshift") or 0)
            eshift = int(t.get("eshift") or 0)
            nan_as_zero = bool(t.get("nanAsZero"))

            ref_tracks: list[str] = []
            for r_i, rname in enumerate(hm_tracks):
                if sshift or eshift or nan_as_zero or (func and func not in ("auto", "avg")):
                    vname = _sanitize_vtrack_name(f"hm_{idx + 1}_{rname.split('.')[-1]}_{r_i + 1}", used_vt_names)
                    vt_entry = {
                        "name": vname,
                        "src": rname,
                        "func": func if func and func != "auto" else "avg",
                    }
                    if sshift:
                        vt_entry["sshift"] = sshift
                    if eshift:
                        vt_entry["eshift"] = eshift
                    if nan_as_zero:
                        vt_entry["expression"] = f"ifelse(is.na({vname}), 0, {vname})"
                    yaml_vtracks.append(vt_entry)
                    ref_tracks.append(vname)
                else:
                    ref_tracks.append(rname)

            # Strip shared dotted namespace prefix in ggplot facet strip labels via grouping regex
            hm_grouping: dict[str, Any] | None = None
            facet_col = "track"
            if len(ref_tracks) > 1 and all("." in r for r in ref_tracks):
                parts_list = [r.split(".") for r in ref_tracks]
                min_len = min(len(p) for p in parts_list)
                shared = 0
                while shared < min_len - 1 and len({p[shared] for p in parts_list}) == 1:
                    shared += 1
                if shared > 0:
                    prefix = ".".join(parts_list[0][:shared]) + "."
                    hm_grouping = {
                        "color_by": "row",
                        "pattern": f"^{re.escape(prefix)}(?<row>.+)$",
                    }
                    facet_col = "row"

            hm_iter = _parse_positive_int(t.get("binsize"))
            panel = {
                "name": unique_panel_name(t.get("label") or f"heatmap_{idx + 1}"),
                "type": "data",
                "tracks": ref_tracks,
                "facet_by": facet_col,
                "plot_type": "area",
                "height": round(max(1.5, min(12.0, height_px / 40.0)), 2),
                "y_title": str(t.get("label") or "Heatmap"),
                "show_legend": False,
                # Unknown keys are ignored by misha.browser and allow lossless re-import here.
                "x_mishadb_kind": "heatmap",
                "x_mishadb_colormap": str(t.get("colormap") or "viridis"),
                "x_mishadb_scale": str(t.get("scaleMode") or "p98"),
                "x_mishadb_transform": str(t.get("transform") or "none"),
                "x_mishadb_source_tracks": hm_tracks,
                "x_mishadb_hm_func": func or "auto",
                "x_mishadb_hm_sshift": sshift,
                "x_mishadb_hm_eshift": eshift,
                "x_mishadb_hm_nan_as_zero": nan_as_zero,
            }
            if hm_iter is not None:
                panel["x_mishadb_hm_iterator"] = hm_iter
                if hm_iter != base_iter:
                    panel["iterator"] = hm_iter
            if hm_grouping is not None:
                panel["grouping"] = hm_grouping
            if t.get("scaleMode") == "fixed" and t.get("yMin") is not None and t.get("yMax") is not None:
                panel["ylim"] = [float(t["yMin"]), float(t["yMax"])]
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            panels.append(panel)

    cfg: dict[str, Any] = {
        "profiles": {
            "local": {
                "misha_root": db_path,
            }
        },
        "start": {
            "coords": {
                "chrom": chrom,
                "start": start,
                "end": end,
            }
        },
        "ui": {
            "title": f"{genome or 'Misha'} Genome Browser",
            "span_default": span,
            "smooth_window_default": 1,
            "show_coordinates": True,
        },
        "plot": {
            "iterator": int(base_iter),
            "expansion": 0,
            "extraction_mode": extraction_mode,
            "target_points": 2000,
            "theme": "bw",
        },
    }
    if gene_sets.get("tss"):
        cfg["navigator"] = {
            "source": gene_sets["tss"],
            "label_field": gene_sets.get("label_field") or "geneSymbol",
            "extension": max(50_000, span),
        }
    if colors:
        colors["_default"] = "grey50"
        cfg["colors"] = colors
    if yaml_vtracks:
        cfg["vtracks"] = yaml_vtracks
    cfg["panels"] = panels

    dumped = yaml.dump(cfg, Dumper=_RCompatSafeDumper, sort_keys=False, default_flow_style=False, allow_unicode=True)
    header = "# Exported from mishadb-browser for tanaylab/misha.browser\n"
    if omitted_models:
        header += (
            f"# Note: {omitted_models} live ML model virtual track(s) were omitted "
            "(materialize with pymisha_nn.gtrack_create_from_model to plot in R misha.browser).\n"
        )
    if omitted_frags:
        header += (
            f"# Note: {omitted_frags} 2D pyvplot fragment track(s) were omitted "
            "(not stored in Misha DB; plot directly with pyvplot.FragmentStore.locus_vplot()).\n"
        )
    return header + dumped


def import_misha_browser_yaml(yaml_text: str, engine: Any) -> dict[str, Any]:
    """Parse a tanaylab/misha.browser YAML config into a mishadb-browser session + warnings."""
    raw = yaml.safe_load(yaml_text)
    if not isinstance(raw, dict):
        raise ValueError("YAML root must be a mapping/object.")

    warnings: list[str] = []
    db_tracks = set(engine._track_names)
    db_intervals = set(engine._interval_names)

    # 1. Colors map (global)
    global_colors: dict[str, str] = {}
    if isinstance(raw.get("colors"), dict):
        for k, v in raw["colors"].items():
            if k != "_default":
                global_colors[str(k)] = r_color_to_hex(v)

    # 2. Plot defaults
    plot_cfg = raw.get("plot") if isinstance(raw.get("plot"), dict) else {}
    ext_mode = str(plot_cfg.get("extraction_mode") or "dynamic").lower()
    raw_iter = plot_cfg.get("iterator")
    default_binsize: str | int = "auto"
    if ext_mode == "fixed" and raw_iter is not None:
        try:
            default_binsize = max(1, int(raw_iter))
        except (TypeError, ValueError):
            default_binsize = "auto"

    # 3. Start locus (coords or gene)
    locus: dict[str, Any] | None = None
    start_cfg = raw.get("start")
    if isinstance(start_cfg, dict):
        coords = start_cfg.get("coords")
        if isinstance(coords, dict) and coords.get("chrom") is not None:
            resolved = engine.resolve_chrom(str(coords["chrom"]))
            if resolved:
                raw_s = coords.get("start")
                raw_e = coords.get("end")
                try:
                    if raw_s is None or raw_e is None:
                        warnings.append(
                            f"Start coordinates ({raw_s!r}, {raw_e!r}) contained null — defaulted missing bound."
                        )
                    s_in = 0 if raw_s is None else int(raw_s)
                    e_in = 50_000 if raw_e is None else int(raw_e)
                    c, s, e = engine.clamp_region(resolved, s_in, e_in)
                    locus = {"chrom": c, "start": s, "end": e}
                except (TypeError, ValueError):
                    warnings.append(f"Invalid start coordinates ({raw_s!r}, {raw_e!r}) — ignored.")
            else:
                warnings.append(f"Start chromosome '{coords.get('chrom')}' not found in current DB.")
        elif isinstance(coords, str):
            parsed = engine.parse_locus(coords)
            if parsed:
                locus = parsed
        elif start_cfg.get("gene"):
            gene_q = str(start_cfg["gene"]).strip()
            hits = [r for r in engine.search_genes(gene_q, limit=5) if r.get("type") == "gene"]
            if hits:
                g = hits[0]
                span_bp = start_cfg.get("span_bp")
                if span_bp:
                    try:
                        want_span = max(1000, int(span_bp))
                        half = want_span // 2
                        mid = (int(g.get("gene_start", g["start"])) + int(g.get("gene_end", g["end"]))) // 2
                        chrom_len = engine.chrom_sizes.get(g["chrom"], mid + half)
                        s0 = mid - half
                        e0 = s0 + want_span
                        if s0 < 0:
                            e0 = min(chrom_len, e0 - s0)
                            s0 = 0
                        if e0 > chrom_len:
                            s0 = max(0, s0 - (e0 - chrom_len))
                            e0 = chrom_len
                        c, s, e = engine.clamp_region(g["chrom"], s0, e0)
                        locus = {"chrom": c, "start": s, "end": e}
                    except (TypeError, ValueError):
                        locus = {"chrom": g["chrom"], "start": g["start"], "end": g["end"]}
                else:
                    locus = {"chrom": g["chrom"], "start": g["start"], "end": g["end"]}
            else:
                warnings.append(f"Start gene '{gene_q}' not found in current DB.")

    # 4. Parse vtracks into:
    #    - session_vtracks (real pymisha vtracks)
    #    - vt_expressions (wrapper or pure-expression map: name -> python expr)
    #    - vt_transforms (per-vtrack transform lists)
    session_vtracks: list[dict[str, Any]] = []
    vt_defs: dict[str, dict[str, Any]] = {}
    vt_expressions: dict[str, str] = {}
    pure_vt_exprs: set[str] = set()
    vt_transforms: dict[str, list[dict[str, Any]]] = {}

    for vt in raw.get("vtracks") or []:
        if not isinstance(vt, dict) or not vt.get("name"):
            continue
        vname = str(vt["name"]).strip()
        src = vt.get("src") or vt.get("track")
        func = vt.get("func")
        expr = vt.get("expression") or vt.get("expr")
        if isinstance(vt.get("transforms"), list):
            vt_transforms[vname] = [x for x in vt["transforms"] if isinstance(x, dict)]

        it_cfg = vt.get("iterator") if isinstance(vt.get("iterator"), dict) else {}
        sshift = int(vt.get("sshift") if vt.get("sshift") is not None else (it_cfg.get("sshift") or 0))
        eshift = int(vt.get("eshift") if vt.get("eshift") is not None else (it_cfg.get("eshift") or 0))

        # Pure expression vtrack (no src and no func)
        if expr and not src and not func:
            vt_expressions[vname] = r_expr_to_py(str(expr))
            pure_vt_exprs.add(vname)
            continue

        # Sequence-based vtrack (kmer.*)
        if not src and func in ("kmer.frac", "kmer.count"):
            params = vt.get("params")
            kmer = None
            strand = None
            if isinstance(params, dict):
                kmer = params.get("kmer")
                strand = params.get("strand")
            elif isinstance(params, str):
                kmer = params
            kmer = kmer or vt.get("kmer")
            if kmer:
                spec = {
                    "name": vname,
                    "src": None,
                    "func": str(func),
                    "sshift": sshift,
                    "eshift": eshift,
                    "kmer": str(kmer).upper(),
                    "strand": int(strand) if strand is not None else None,
                }
                session_vtracks.append(spec)
                vt_defs[vname] = spec
                if expr and str(expr).strip() != vname:
                    vt_expressions[vname] = r_expr_to_py(str(expr))
            else:
                warnings.append(f"Skipped k-mer vtrack '{vname}': missing kmer parameter.")
            continue

        if not src:
            warnings.append(f"Skipped unsupported sequence vtrack '{vname}' (func={func}).")
            continue

        src_str = str(src).strip()
        if src_str not in db_tracks and src_str not in db_intervals:
            warnings.append(f"VTrack '{vname}' references missing source '{src_str}' — skipped.")
            continue

        vt_func = str(func or "sum")
        raw_params = vt.get("params")
        if isinstance(raw_params, list) and len(raw_params) == 1:
            raw_params = raw_params[0]
        if isinstance(raw_params, dict):
            warnings.append(
                f"VTrack '{vname}': dict params are not supported for func='{vt_func}' and were dropped."
            )
            raw_params = None
        spec = {
            "name": vname,
            "src": src_str,
            "func": vt_func,
            "sshift": sshift,
            "eshift": eshift,
            "params": raw_params,
        }
        session_vtracks.append(spec)
        vt_defs[vname] = spec
        if expr and str(expr).strip() != vname:
            vt_expressions[vname] = r_expr_to_py(str(expr))

    # Topologically expand chained references to pure-expression vtracks (with cycle detection).
    _ident_or_str_re = re.compile(
        r"""('(?:\\.|[^'\\])*'|"(?:\\.|[^"\\])*"|(?<![A-Za-z0-9_.])[A-Za-z_][A-Za-z0-9_.]*(?![A-Za-z0-9_.]))"""
    )
    expanded_pure_cache: dict[str, str] = {}
    warned_cycles: set[tuple[str, ...]] = set()

    def _expand_expr_refs(expr_str: str, owner: str | None, stack: tuple[str, ...]) -> str:
        def _sub(m: re.Match[str]) -> str:
            tok = m.group(0)
            if tok[0] in ("'", '"') or tok not in pure_vt_exprs:
                return tok
            if tok == owner or tok in stack:
                cycle = stack + (tok,)
                if cycle not in warned_cycles:
                    warned_cycles.add(cycle)
                    warnings.append(
                        f"Cycle detected while expanding expression vtrack chain: {' -> '.join(cycle)}."
                    )
                return tok
            if tok in expanded_pure_cache:
                return f"({expanded_pure_cache[tok]})"
            inner_exp = _expand_expr_refs(vt_expressions[tok], tok, stack + (tok,))
            return f"({inner_exp})"

        return _ident_or_str_re.sub(_sub, expr_str)

    if pure_vt_exprs:
        for vname in list(vt_expressions):
            start_stack = (vname,) if vname in pure_vt_exprs else ()
            prev_len = len(warned_cycles)
            exp_val = _expand_expr_refs(vt_expressions[vname], vname, start_stack)
            vt_expressions[vname] = exp_val
            if vname in pure_vt_exprs and len(warned_cycles) == prev_len:
                expanded_pure_cache[vname] = exp_val

    def _parse_height(val: Any, default: float, pname_ctx: str) -> float:
        if val is None or val == "":
            return default
        try:
            h_f = float(val)
            if not math.isfinite(h_f) or h_f <= 0:
                warnings.append(f"Panel '{pname_ctx}': invalid height '{val}' — using default.")
                return default
            return h_f
        except (TypeError, ValueError):
            warnings.append(f"Panel '{pname_ctx}': invalid height '{val}' — using default.")
            return default

    def resolve_color(track_name: str, panel_cfg: dict[str, Any], idx_fallback: int, single_item: bool) -> str:
        p_colors = panel_cfg.get("colors") if isinstance(panel_cfg.get("colors"), dict) else {}
        candidates = [track_name]
        # misha.browser fallback: strip trailing .k4 / .k27 or last dotted segment
        if "." in track_name:
            candidates.append(track_name.rsplit(".", 1)[0])
            candidates.append(track_name.split(".")[-1])
        for c in candidates:
            if c in p_colors:
                return r_color_to_hex(p_colors[c])
        if single_item and panel_cfg.get("color"):
            return r_color_to_hex(panel_cfg["color"])
        for c in candidates:
            if c in global_colors:
                return global_colors[c]
        if panel_cfg.get("color"):
            return r_color_to_hex(panel_cfg["color"])
        if panel_cfg.get("fill"):
            return r_color_to_hex(panel_cfg["fill"])
        return _DEFAULT_PALETTE[idx_fallback % len(_DEFAULT_PALETTE)]

    def parse_transforms(tlist: list[Any]) -> tuple[int, bool, bool]:
        smooth_w = 0
        log_scale = False
        zscore = False
        for tr in tlist or []:
            if not isinstance(tr, dict):
                continue
            ttype = str(tr.get("type") or "").lower()
            if ttype == "smooth":
                try:
                    smooth_w = max(0, int(tr.get("window") or 10))
                except (TypeError, ValueError):
                    smooth_w = 10
            elif ttype in ("log2", "log10"):
                log_scale = True
            elif ttype == "zscore":
                zscore = True
        return smooth_w, log_scale, zscore

    def parse_hlines(hlist: list[Any]) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        for hl in hlist or []:
            if not isinstance(hl, dict):
                continue
            item: dict[str, Any] = {
                "color": r_color_to_hex(hl.get("color"), "#94a3b8"),
                "linetype": str(hl.get("linetype") or "dashed"),
            }
            if hl.get("label"):
                item["label"] = str(hl["label"])
            # Also handle YAML 1.1 quirk where unquoted `y:` may parse as True key
            y_val = hl.get("y") if "y" in hl else hl.get(True)
            if y_val is not None:
                try:
                    item["y"] = float(y_val)
                    out.append(item)
                except (TypeError, ValueError):
                    pass
            elif hl.get("stat") in ("mean", "median", "quantile", "quantile_global"):
                item["stat"] = str(hl["stat"])
                if hl.get("q") is not None:
                    try:
                        item["q"] = float(hl["q"])
                    except (TypeError, ValueError):
                        item["q"] = 0.95
                out.append(item)
        return out

    # 5. Convert panels to mishadb-browser tracks
    out_tracks: list[dict[str, Any]] = []
    hm_generated_vts: set[str] = set()
    used_non_hm_vts: set[str] = set()
    color_idx = 0
    group_letters = ["A", "B", "C"]
    group_cursor = 0

    for panel in raw.get("panels") or []:
        if not isinstance(panel, dict):
            continue
        ptype = str(panel.get("type") or "data").lower()
        pname = str(panel.get("name") or "panel")

        if ptype == "ideogram":
            continue  # always displayed in fixed top stack

        if ptype == "annotation":
            if engine.exons_set:
                out_tracks.append(
                    {
                        "kind": "genes",
                        "label": "Gene Models",
                        "height": max(64, min(140, round(_parse_height(panel.get("height"), 1.0, pname) * 76))),
                        "collapseIsoforms": True,
                        "color": r_color_to_hex(panel.get("color"), "#60a5fa"),
                    }
                )
            else:
                warnings.append("Skipped annotation panel: DB has no exons interval set.")
            continue

        if ptype == "intervals":
            iv_name = panel.get("intervals") or (panel.get("source") if panel.get("source") != "file" else None)
            if isinstance(iv_name, str) and iv_name in db_intervals:
                out_tracks.append(
                    {
                        "kind": "interval",
                        "intervalName": iv_name,
                        "label": pname or iv_name,
                        "height": max(44, min(120, round(_parse_height(panel.get("height"), 1.0, pname) * 54))),
                        "color": r_color_to_hex(panel.get("color"), _DEFAULT_PALETTE[color_idx % len(_DEFAULT_PALETTE)]),
                    }
                )
                color_idx += 1
            else:
                warnings.append(f"Skipped intervals panel '{pname}': interval set '{iv_name}' not found in DB.")
            continue

        if ptype != "data":
            warnings.append(f"Skipped unsupported panel type '{ptype}' ({pname}).")
            continue

        raw_panel_tracks = panel.get("tracks") or []
        if isinstance(raw_panel_tracks, str):
            raw_panel_tracks = [raw_panel_tracks]

        panel_smooth, panel_log, panel_z = parse_transforms(panel.get("transforms") or [])
        if panel_smooth == 0 and panel.get("smooth_window") is not None:
            try:
                sw_val = int(panel["smooth_window"])
                if sw_val > 1:
                    panel_smooth = sw_val
            except (TypeError, ValueError):
                warnings.append(f"Panel '{pname}': invalid smooth_window '{panel.get('smooth_window')}' — ignored.")
        panel_binsize: str | int = default_binsize
        if panel.get("iterator") is not None:
            p_iter = _parse_positive_int(panel.get("iterator"))
            if p_iter is not None:
                panel_binsize = p_iter
            else:
                warnings.append(f"Panel '{pname}': invalid iterator '{panel.get('iterator')}' — using default.")
        panel_hlines = parse_hlines(panel.get("hlines") or [])
        style = _PLOT_TYPE_TO_STYLE.get(str(panel.get("plot_type") or "line").lower(), "line")
        ylim = panel.get("ylim")
        has_ylim = False
        y_min = 0.0
        y_max = 10.0
        if isinstance(ylim, (list, tuple)) and len(ylim) == 2:
            if ylim[0] is not None and ylim[1] is not None:
                try:
                    y0 = float(ylim[0])
                    y1 = float(ylim[1])
                    if math.isfinite(y0) and math.isfinite(y1):
                        y_min, y_max = y0, y1
                        has_ylim = True
                    else:
                        warnings.append(f"Panel '{pname}': non-finite ylim {ylim!r} — using auto scale.")
                except (TypeError, ValueError):
                    warnings.append(f"Panel '{pname}': invalid ylim {ylim!r} — using auto scale.")
            else:
                warnings.append(f"Panel '{pname}': partial ylim {ylim!r} with null bound — using auto scale.")
        raw_h = _parse_height(panel.get("height"), 2.0, pname)
        px_h = max(60, min(320, round(raw_h * 45)))

        # Check explicit heatmap metadata or very large multi-track panel
        is_explicit_hm = panel.get("x_mishadb_kind") == "heatmap" or str(panel.get("plot_type") or "").lower() == "heatmap"
        if is_explicit_hm:
            has_src_tracks = isinstance(panel.get("x_mishadb_source_tracks"), list) and len(panel["x_mishadb_source_tracks"]) > 0
            src_list = panel["x_mishadb_source_tracks"] if has_src_tracks else raw_panel_tracks
            valid_hm = [
                str(x) for x in src_list
                if isinstance(x, str) and (x in db_tracks or x in vt_defs)
            ]
            if valid_hm:
                hm_func = str(panel.get("x_mishadb_hm_func") or "auto")
                hm_sshift = int(panel.get("x_mishadb_hm_sshift") or 0)
                hm_eshift = int(panel.get("x_mishadb_hm_eshift") or 0)
                hm_nan_zero = bool(panel.get("x_mishadb_hm_nan_as_zero", False))
                hm_iter_raw = panel.get("x_mishadb_hm_iterator")
                hm_binsize = _parse_positive_int(hm_iter_raw) if hm_iter_raw is not None else panel_binsize
                if hm_binsize is None:
                    hm_binsize = panel_binsize
                # Fallback: recover func/shifts/nanAsZero from generated hm_* vtracks if metadata absent
                if has_src_tracks:
                    ref_vts = [
                        str(x) for x in raw_panel_tracks
                        if isinstance(x, str) and x in vt_defs and x not in valid_hm and x.startswith("hm_")
                    ]
                    if ref_vts:
                        hm_generated_vts.update(ref_vts)
                        if "x_mishadb_hm_func" not in panel:
                            first_vt = vt_defs[ref_vts[0]]
                            hm_func = str(first_vt.get("func") or hm_func)
                            hm_sshift = int(first_vt.get("sshift") or 0)
                            hm_eshift = int(first_vt.get("eshift") or 0)
                            if ref_vts[0] in vt_expressions and "np.isnan(" in vt_expressions[ref_vts[0]]:
                                hm_nan_zero = True
                hm_transform = str(panel.get("x_mishadb_transform") or ("zscore" if panel_z else ("log2" if panel_log else "none")))
                out_tracks.append(
                    {
                        "kind": "heatmap",
                        "label": str(panel.get("y_title") or pname),
                        "tracks": valid_hm,
                        "binsize": hm_binsize,
                        "func": hm_func,
                        "colormap": str(panel.get("x_mishadb_colormap") or "viridis"),
                        "scaleMode": "fixed" if has_ylim else str(panel.get("x_mishadb_scale") or "p98"),
                        "yMin": y_min,
                        "yMax": y_max,
                        "transform": hm_transform,
                        "nanAsZero": hm_nan_zero,
                        "sshift": hm_sshift,
                        "eshift": hm_eshift,
                        "showLabels": len(valid_hm) <= 24,
                        "height": max(80, min(360, round(raw_h * 42))),
                        "color": "#38bdf8",
                    }
                )
            else:
                warnings.append(f"Skipped heatmap panel '{pname}': no tracks found in DB.")
            continue

        # Resolve individual items inside this data panel
        resolved_items: list[dict[str, Any]] = []
        for entry in raw_panel_tracks:
            if isinstance(entry, dict):
                # Inline expression or inline vtrack
                in_expr = entry.get("expr") or entry.get("expression")
                in_name = str(entry.get("name") or in_expr or "expr")
                if in_expr:
                    exp_py = r_expr_to_py(str(in_expr))
                    if pure_vt_exprs:
                        exp_py = _expand_expr_refs(exp_py, None, ())
                    resolved_items.append(
                        {"mode": "expr", "name": in_name, "expr": exp_py}
                    )
                elif entry.get("src"):
                    src_s = str(entry["src"])
                    if src_s in db_tracks:
                        resolved_items.append(
                            {
                                "mode": "track",
                                "name": src_s,
                                "label": str(entry.get("name") or src_s),
                                "func": str(entry.get("func") or "avg"),
                                "sshift": int(entry.get("sshift") or 0),
                                "eshift": int(entry.get("eshift") or 0),
                            }
                        )
                    else:
                        warnings.append(f"Panel '{pname}': inline track '{src_s}' not found in DB — skipped.")
                else:
                    warnings.append(f"Panel '{pname}': skipped unrecognized inline track entry.")
                continue

            tname = str(entry).strip()
            if tname in vt_expressions:
                used_non_hm_vts.add(tname)
                resolved_items.append({"mode": "expr", "name": tname, "expr": vt_expressions[tname]})
            elif tname in vt_defs:
                used_non_hm_vts.add(tname)
                # If a vtrack wraps a plain DB track without extra params, we can either plot as expr (vtrack name)
                # or as a native track row; using expr keeps the exact vtrack name & sshift/eshift!
                resolved_items.append({"mode": "expr", "name": tname, "expr": tname})
            elif tname in db_tracks:
                resolved_items.append({"mode": "track", "name": tname, "label": tname})
            else:
                warnings.append(f"Panel '{pname}': track '{tname}' not found in DB — skipped.")

        if not resolved_items:
            continue

        # If a single data panel has > 12 plain tracks/vtracks, render it cleanly as a heatmap row
        if len(resolved_items) > 12 and all(
            it["mode"] == "track" or (it["mode"] == "expr" and it["expr"] in vt_defs)
            for it in resolved_items
        ):
            hm_names = [it["name"] for it in resolved_items]
            out_tracks.append(
                {
                    "kind": "heatmap",
                    "label": str(panel.get("y_title") or pname),
                    "tracks": hm_names,
                    "binsize": panel_binsize,
                    "func": "auto",
                    "colormap": "viridis",
                    "scaleMode": "fixed" if has_ylim else "p98",
                    "yMin": y_min,
                    "yMax": y_max,
                    "transform": "zscore" if panel_z else ("log2" if panel_log else "none"),
                    "nanAsZero": False,
                    "sshift": 0,
                    "eshift": 0,
                    "showLabels": len(hm_names) <= 24,
                    "height": max(100, min(320, len(hm_names) * 8)),
                    "color": "#38bdf8",
                }
            )
            continue

        # Share a group autoscale when a panel has multiple tracks and no fixed ylim
        scale_mode = "fixed" if has_ylim else str(panel.get("x_mishadb_scale_group") or "auto")
        if not has_ylim and len(resolved_items) > 1 and scale_mode == "auto":
            scale_mode = f"group:{group_letters[group_cursor % len(group_letters)]}"
            group_cursor += 1

        per_track_h = max(62, min(140, round(px_h / max(1, min(len(resolved_items), 3)))))
        single_item = len(resolved_items) == 1
        for it in resolved_items:
            col = resolve_color(it["name"], panel, color_idx, single_item)
            color_idx += 1
            vt_sw, vt_log, vt_z = parse_transforms(vt_transforms.get(it["name"]) or [])
            eff_smooth = vt_sw or panel_smooth
            eff_log = panel_log or vt_log
            eff_z = panel_z or vt_z

            if it["mode"] == "track":
                tr_obj: dict[str, Any] = {
                    "kind": "track",
                    "track": it["name"],
                    "label": str(panel.get("y_title")) if single_item and panel.get("y_title") else it.get("label", it["name"]),
                    "binsize": panel_binsize,
                    "func": it.get("func") or "avg",
                    "style": style,
                    "color": col,
                    "height": per_track_h,
                    "scaleMode": scale_mode,
                    "yMin": y_min,
                    "yMax": y_max,
                    "logScale": eff_log,
                    "smoothWindow": eff_smooth,
                    "zscore": eff_z,
                    "hlines": [dict(h) for h in panel_hlines],
                    "nanAsZero": False,
                    "sshift": int(it.get("sshift") or 0),
                    "eshift": int(it.get("eshift") or 0),
                }
            else:
                tr_obj = {
                    "kind": "expr",
                    "expr": it["expr"],
                    "label": str(panel.get("y_title")) if single_item and panel.get("y_title") else it["name"],
                    "binsize": panel_binsize,
                    "func": "expr",
                    "style": style,
                    "color": col,
                    "height": per_track_h,
                    "scaleMode": scale_mode,
                    "yMin": y_min,
                    "yMax": y_max,
                    "logScale": eff_log,
                    "smoothWindow": eff_smooth,
                    "zscore": eff_z,
                    "hlines": [dict(h) for h in panel_hlines],
                    "nanAsZero": False,
                    "sshift": 0,
                    "eshift": 0,
                }
            out_tracks.append(tr_obj)

    if hm_generated_vts:
        # Drop synthetic hm_* vtracks exported strictly for R heatmap panels if unused elsewhere.
        orphan_hm = set()
        for cand in hm_generated_vts:
            if cand in used_non_hm_vts:
                continue
            cand_pat = re.compile(rf"(?<![A-Za-z0-9_.]){re.escape(cand)}(?![A-Za-z0-9_.])")
            referenced_in_expr = any(
                tr.get("kind") == "expr" and cand_pat.search(str(tr.get("expr") or ""))
                for tr in out_tracks
            )
            if not referenced_in_expr:
                orphan_hm.add(cand)
        if orphan_hm:
            session_vtracks = [vt for vt in session_vtracks if vt["name"] not in orphan_hm]

    if raw.get("vlines"):
        warnings.append(
            f"Note: {len(raw['vlines'])} vlines layer(s) in YAML are not yet rendered as vertical overlays."
        )

    session = {
        "version": 1,
        "genome": engine.genome_name,
        "db_path": engine.db_path,
        "locus": locus,
        "tracks": out_tracks,
        "vtracks": session_vtracks,
        "customPssms": [],
    }
    return {"session": session, "warnings": warnings}
