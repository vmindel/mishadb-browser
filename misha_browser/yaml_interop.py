"""Import and export tanaylab/misha.browser YAML configurations.

Schema reference: https://github.com/tanaylab/misha.browser
(vignettes/misha-browser-yaml.Rmd and R/config.R).
"""

from __future__ import annotations

import contextlib
import math
import os
import re
import reprlib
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
    # CSS-only names (not in R's colors()) that hand-written configs tend to use.
    "aqua": "#00ffff",
    "crimson": "#dc143c",
    "fuchsia": "#ff00ff",
    "indigo": "#4b0082",
    "lime": "#00ff00",
    "silver": "#c0c0c0",
}

# The rest of R's colors() (the grey ramp is computed in r_color_to_hex) as "name:rrggbb",
# numbered variants as "base:hex1,hex2,hex3,hex4". Entries above take precedence.
_R_COLORS_PLAIN = """
    aliceblue:f0f8ff antiquewhite:faebd7 aquamarine:7fffd4 azure:f0ffff beige:f5f5dc
    bisque:ffe4c4 blanchedalmond:ffebcd blueviolet:8a2be2 burlywood:deb887 cadetblue:5f9ea0
    chartreuse:7fff00 chocolate:d2691e cornflowerblue:6495ed cornsilk:fff8dc darkcyan:008b8b
    darkgoldenrod:b8860b darkkhaki:bdb76b darkmagenta:8b008b darkolivegreen:556b2f
    darkorchid:9932cc darksalmon:e9967a darkseagreen:8fbc8f darkslateblue:483d8b
    darkslategray:2f4f4f darkslategrey:2f4f4f darkturquoise:00ced1 darkviolet:9400d3
    deeppink:ff1493 deepskyblue:00bfff dimgray:696969 dimgrey:696969 floralwhite:fffaf0
    gainsboro:dcdcdc ghostwhite:f8f8ff goldenrod:daa520 greenyellow:adff2f honeydew:f0fff0
    hotpink:ff69b4 indianred:cd5c5c ivory:fffff0 khaki:f0e68c lavender:e6e6fa
    lavenderblush:fff0f5 lawngreen:7cfc00 lemonchiffon:fffacd lightblue:add8e6
    lightcoral:f08080 lightcyan:e0ffff lightgoldenrod:eedd82 lightgoldenrodyellow:fafad2
    lightgreen:90ee90 lightpink:ffb6c1 lightsalmon:ffa07a lightseagreen:20b2aa
    lightskyblue:87cefa lightslateblue:8470ff lightslategray:778899 lightslategrey:778899
    lightsteelblue:b0c4de lightyellow:ffffe0 limegreen:32cd32 linen:faf0e6
    mediumaquamarine:66cdaa mediumblue:0000cd mediumorchid:ba55d3 mediumpurple:9370db
    mediumseagreen:3cb371 mediumslateblue:7b68ee mediumspringgreen:00fa9a
    mediumturquoise:48d1cc mediumvioletred:c71585 midnightblue:191970 mintcream:f5fffa
    mistyrose:ffe4e1 moccasin:ffe4b5 navajowhite:ffdead navyblue:000080 oldlace:fdf5e6
    olivedrab:6b8e23 orangered:ff4500 orchid:da70d6 palegoldenrod:eee8aa palegreen:98fb98
    paleturquoise:afeeee palevioletred:db7093 papayawhip:ffefd5 peachpuff:ffdab9 peru:cd853f
    plum:dda0dd powderblue:b0e0e6 rosybrown:bc8f8f saddlebrown:8b4513 sandybrown:f4a460
    seagreen:2e8b57 seashell:fff5ee sienna:a0522d skyblue:87ceeb slateblue:6a5acd snow:fffafa
    springgreen:00ff7f tan:d2b48c thistle:d8bfd8 violetred:d02090 wheat:f5deb3
    whitesmoke:f5f5f5 yellowgreen:9acd32
"""
_R_COLORS_NUMBERED = """
    antiquewhite:ffefdb,eedfcc,cdc0b0,8b8378 aquamarine:7fffd4,76eec6,66cdaa,458b74
    azure:f0ffff,e0eeee,c1cdcd,838b8b bisque:ffe4c4,eed5b7,cdb79e,8b7d6b
    blue:0000ff,0000ee,0000cd,00008b brown:ff4040,ee3b3b,cd3333,8b2323
    burlywood:ffd39b,eec591,cdaa7d,8b7355 cadetblue:98f5ff,8ee5ee,7ac5cd,53868b
    chartreuse:7fff00,76ee00,66cd00,458b00 chocolate:ff7f24,ee7621,cd661d,8b4513
    coral:ff7256,ee6a50,cd5b45,8b3e2f cornsilk:fff8dc,eee8cd,cdc8b1,8b8878
    cyan:00ffff,00eeee,00cdcd,008b8b darkgoldenrod:ffb90f,eead0e,cd950c,8b6508
    darkolivegreen:caff70,bcee68,a2cd5a,6e8b3d darkorange:ff7f00,ee7600,cd6600,8b4500
    darkorchid:bf3eff,b23aee,9a32cd,68228b darkseagreen:c1ffc1,b4eeb4,9bcd9b,698b69
    darkslategray:97ffff,8deeee,79cdcd,528b8b deeppink:ff1493,ee1289,cd1076,8b0a50
    deepskyblue:00bfff,00b2ee,009acd,00688b dodgerblue:1e90ff,1c86ee,1874cd,104e8b
    firebrick:ff3030,ee2c2c,cd2626,8b1a1a gold:ffd700,eec900,cdad00,8b7500
    goldenrod:ffc125,eeb422,cd9b1d,8b6914 green:00ff00,00ee00,00cd00,008b00
    honeydew:f0fff0,e0eee0,c1cdc1,838b83 hotpink:ff6eb4,ee6aa7,cd6090,8b3a62
    indianred:ff6a6a,ee6363,cd5555,8b3a3a ivory:fffff0,eeeee0,cdcdc1,8b8b83
    khaki:fff68f,eee685,cdc673,8b864e lavenderblush:fff0f5,eee0e5,cdc1c5,8b8386
    lemonchiffon:fffacd,eee9bf,cdc9a5,8b8970 lightblue:bfefff,b2dfee,9ac0cd,68838b
    lightcyan:e0ffff,d1eeee,b4cdcd,7a8b8b lightgoldenrod:ffec8b,eedc82,cdbe70,8b814c
    lightpink:ffaeb9,eea2ad,cd8c95,8b5f65 lightsalmon:ffa07a,ee9572,cd8162,8b5742
    lightskyblue:b0e2ff,a4d3ee,8db6cd,607b8b lightsteelblue:cae1ff,bcd2ee,a2b5cd,6e7b8b
    lightyellow:ffffe0,eeeed1,cdcdb4,8b8b7a magenta:ff00ff,ee00ee,cd00cd,8b008b
    maroon:ff34b3,ee30a7,cd2990,8b1c62 mediumorchid:e066ff,d15fee,b452cd,7a378b
    mediumpurple:ab82ff,9f79ee,8968cd,5d478b mistyrose:ffe4e1,eed5d2,cdb7b5,8b7d7b
    navajowhite:ffdead,eecfa1,cdb38b,8b795e olivedrab:c0ff3e,b3ee3a,9acd32,698b22
    orange:ffa500,ee9a00,cd8500,8b5a00 orangered:ff4500,ee4000,cd3700,8b2500
    orchid:ff83fa,ee7ae9,cd69c9,8b4789 palegreen:9aff9a,90ee90,7ccd7c,548b54
    paleturquoise:bbffff,aeeeee,96cdcd,668b8b palevioletred:ff82ab,ee799f,cd6889,8b475d
    peachpuff:ffdab9,eecbad,cdaf95,8b7765 pink:ffb5c5,eea9b8,cd919e,8b636c
    plum:ffbbff,eeaeee,cd96cd,8b668b purple:9b30ff,912cee,7d26cd,551a8b
    red:ff0000,ee0000,cd0000,8b0000 rosybrown:ffc1c1,eeb4b4,cd9b9b,8b6969
    royalblue:4876ff,436eee,3a5fcd,27408b salmon:ff8c69,ee8262,cd7054,8b4c39
    seagreen:54ff9f,4eee94,43cd80,2e8b57 seashell:fff5ee,eee5de,cdc5bf,8b8682
    sienna:ff8247,ee7942,cd6839,8b4726 skyblue:87ceff,7ec0ee,6ca6cd,4a708b
    slateblue:836fff,7a67ee,6959cd,473c8b slategray:c6e2ff,b9d3ee,9fb6cd,6c7b8b
    snow:fffafa,eee9e9,cdc9c9,8b8989 springgreen:00ff7f,00ee76,00cd66,008b45
    steelblue:63b8ff,5cacee,4f94cd,36648b tan:ffa54f,ee9a49,cd853f,8b5a2b
    thistle:ffe1ff,eed2ee,cdb5cd,8b7b8b tomato:ff6347,ee5c42,cd4f39,8b3626
    turquoise:00f5ff,00e5ee,00c5cd,00868b violetred:ff3e96,ee3a8c,cd3278,8b2252
    wheat:ffe7ba,eed8ae,cdba96,8b7e66 yellow:ffff00,eeee00,cdcd00,8b8b00
"""
for _tok in _R_COLORS_PLAIN.split():
    _name, _hex = _tok.split(":")
    _R_COLOR_MAP.setdefault(_name, f"#{_hex}")
for _tok in _R_COLORS_NUMBERED.split():
    _name, _hexes = _tok.split(":")
    for _i, _hex in enumerate(_hexes.split(","), start=1):
        _R_COLOR_MAP[f"{_name}{_i}"] = f"#{_hex}"

_NEUTRAL_COLOR = "#94a3b8"

# What misha.browser's validate_vtrack() (R/config.R) assigns to a vtrack without `func`,
# both for top-level `vtracks` and for inline panel entries. (misha's own default is "avg".)
_DEFAULT_VTRACK_FUNC = "sum"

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


def r_color_to_hex(color: Any, fallback: str = "#38bdf8", warnings: list[str] | None = None) -> str:
    """Convert an R/ggplot color name or hex color into ``#rrggbb``.

    ``<input type="color">`` accepts nothing else. A missing color gives ``fallback``;
    an unrecognised one gives a neutral grey and is reported in ``warnings``.
    """
    if color is None or (isinstance(color, str) and not color.strip()):
        return fallback
    if isinstance(color, str):
        s = color.strip()
        m = re.fullmatch(r"#([0-9a-fA-F]{3}|[0-9a-fA-F]{6}(?:[0-9a-fA-F]{2})?)", s)
        if m:
            digits = m.group(1)
            if len(digits) == 3:
                digits = "".join(ch * 2 for ch in digits)
            return f"#{digits[:6]}"
        low = s.lower()
        if low in _R_COLOR_MAP:
            return _R_COLOR_MAP[low]
        m = re.fullmatch(r"gr[ae]y([0-9]{1,3})", low)
        if m and int(m.group(1)) <= 100:
            v = round(int(m.group(1)) * 255 / 100)
            return f"#{v:02x}{v:02x}{v:02x}"
    if warnings is not None:
        msg = f"Unrecognised color {reprlib.repr(color)} — using {_NEUTRAL_COLOR}."
        if msg not in warnings:
            warnings.append(msg)
    return _NEUTRAL_COLOR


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


class _NoAliasSafeLoader(yaml.SafeLoader):
    """SafeLoader that rejects YAML anchors and aliases (blocks billion-laughs DoS)."""

    def compose_node(self, parent: yaml.Node | None, index: Any) -> yaml.Node:
        if self.check_event(yaml.AliasEvent):
            raise yaml.YAMLError("YAML aliases/anchors are not supported.")
        event = self.peek_event()
        if getattr(event, "anchor", None) is not None:
            raise yaml.YAMLError("YAML aliases/anchors are not supported.")
        return super().compose_node(parent, index)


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
        if s.isdecimal():
            try:
                n = int(s)
            except ValueError:  # beyond Python's int-from-str digit limit
                return None
            return n if n >= 1 else None
    return None


def _to_int(val: Any) -> int:
    """``int(val)`` for untrusted input; every failure is a ``ValueError``."""
    if isinstance(val, bool):
        raise ValueError("boolean is not an integer")
    try:
        if isinstance(val, str) and not val.strip().lstrip("+-").isdecimal():
            val = float(val)  # "100.0", "1e3"
        return int(val)
    except (TypeError, OverflowError) as exc:
        raise ValueError(str(exc)) from exc


def _to_float(val: Any) -> float:
    """Finite ``float(val)`` for untrusted input; every failure is a ``ValueError``."""
    try:
        out = float(val)
    except (TypeError, OverflowError) as exc:
        raise ValueError(str(exc)) from exc
    if not math.isfinite(out):
        raise ValueError(f"non-finite number: {out}")
    return out


def _export_int(val: Any, what: str, default: int = 0) -> int:
    if not val:
        return default
    try:
        return _to_int(val)
    except ValueError:
        raise ValueError(f"{what} must be an integer, got {reprlib.repr(val)}.") from None


def _export_float(val: Any, what: str) -> float:
    try:
        return _to_float(val)
    except ValueError:
        raise ValueError(f"{what} must be a finite number, got {reprlib.repr(val)}.") from None


def _export_dict_list(session: dict[str, Any], key: str) -> list[dict[str, Any]]:
    items = session.get(key) or []
    if not isinstance(items, (list, tuple)):
        raise ValueError(f"Session '{key}' must be a list.")
    for i, item in enumerate(items):
        if not isinstance(item, dict):
            raise ValueError(f"Session '{key}[{i}]' must be an object, got {type(item).__name__}.")
    return list(items)


def resolve_yaml_misha_root(yaml_path: str | Path, profile: str | None = None) -> str | None:
    """Resolve misha_root from a misha.browser YAML file's profiles section."""
    p = Path(yaml_path).expanduser().resolve()
    data = yaml.load(p.read_text(encoding="utf-8"), Loader=_NoAliasSafeLoader) or {}
    if not isinstance(data, dict):
        if profile is not None and str(profile).strip() != "":
            raise ValueError(f"Profile '{profile}' not found in {p}. Available profiles: (none).")
        return None
    env_root = os.environ.get("MISHA_BROWSER_SERVER_ROOT", "").strip()
    profiles = data.get("profiles")
    if profile is not None and str(profile).strip() != "":
        if not (isinstance(profiles, dict) and profile in profiles):
            avail = ", ".join(sorted(str(k) for k in profiles)) if isinstance(profiles, dict) else "(none)"
            raise ValueError(f"Profile '{profile}' not found in {p}. Available profiles: {avail}.")
        if env_root:
            return env_root
        chosen = profiles[profile]
        if isinstance(chosen, dict) and chosen.get("misha_root"):
            root = str(chosen["misha_root"]).strip()
            if root and not root.startswith("<"):
                return root
    if env_root:
        return env_root
    if isinstance(profiles, dict) and profiles:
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
    if not isinstance(session, dict):
        raise ValueError("Session must be an object.")
    locus = session.get("locus") or {}
    if not isinstance(locus, dict):
        raise ValueError("Session 'locus' must be an object.")
    chrom = str(locus.get("chrom") or "chr1")
    start = _export_int(locus.get("start"), "locus 'start'")
    end = _export_int(locus.get("end"), "locus 'end'", 50_000)
    span = max(1, end - start)

    tracks = _export_dict_list(session, "tracks")
    user_vtracks = _export_dict_list(session, "vtracks")
    raw_track_groups = _export_dict_list(session, "trackGroups")
    yaml_track_groups: list[dict[str, Any]] = []
    known_group_ids: set[str] = set()
    for g in raw_track_groups:
        gid = str(g.get("id") or "").strip()
        if not gid or gid in known_group_ids:
            continue
        known_group_ids.add(gid)
        yaml_track_groups.append(
            {
                "id": gid,
                "label": str(g.get("label") or "Group"),
                "color": str(g.get("color") or "#38bdf8"),
                "collapsed": bool(g.get("collapsed", False)),
                "sharedScale": bool(g.get("sharedScale", False)),
            }
        )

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
            if _export_int(t.get("smoothWindow"), "track 'smoothWindow'") > 1:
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
                params["strand"] = _export_int(vt["strand"], "vtrack 'strand'")
            entry["params"] = params
        else:
            if vt.get("src"):
                entry["src"] = str(vt["src"])
            entry["func"] = func
            if vt.get("params") not in (None, ""):
                entry["params"] = vt["params"]
        if vt.get("sshift"):
            entry["sshift"] = _export_int(vt["sshift"], "vtrack 'sshift'")
        if vt.get("eshift"):
            entry["eshift"] = _export_int(vt["eshift"], "vtrack 'eshift'")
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

    def unique_panel_name(raw: Any) -> str:
        base = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(raw).strip()).strip("_") or "panel"
        cand = base
        k = 2
        while cand in used_panel_names:
            cand = f"{base}_{k}"
            k += 1
        used_panel_names.add(cand)
        return cand

    def build_transforms(t: dict[str, Any]) -> list[dict[str, Any]]:
        transforms: list[dict[str, Any]] = []
        sw = _export_int(t.get("smoothWindow"), "track 'smoothWindow'")
        if sw > 1:
            transforms.append({"type": "smooth", "window": sw})
        if t.get("logScale") or t.get("transform") == "log2":
            transforms.append({"type": "log2", "offset": 1})
        if t.get("zscore") or t.get("transform") == "zscore":
            transforms.append({"type": "zscore"})
        return transforms

    def build_hlines(t: dict[str, Any]) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        hlines = t.get("hlines") or []
        if not isinstance(hlines, (list, tuple)):
            raise ValueError("Track 'hlines' must be a list.")
        for hl in hlines:
            if not isinstance(hl, dict):
                continue
            item: dict[str, Any] = {}
            if hl.get("y") is not None:
                try:
                    item["y"] = _to_float(hl["y"])
                except ValueError:
                    continue
            elif hl.get("stat") in ("mean", "median", "quantile", "quantile_global"):
                item["stat"] = str(hl["stat"])
                if item["stat"] in ("quantile", "quantile_global"):
                    try:
                        item["q"] = _to_float(hl.get("q", 0.95))
                    except ValueError:
                        item["q"] = 0.95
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
    omitted_hic = 0
    omitted_motifs = 0
    for idx, t in enumerate(tracks):
        kind = t.get("kind")
        if kind in ("model", "model_2d"):
            omitted_models += 1
            continue
        if kind == "fragments":
            omitted_frags += 1
            continue
        if kind in ("hic", "model_hic"):
            omitted_hic += 1
            continue
        if kind in ("pwm", "pssm_hits"):
            omitted_motifs += 1
            continue
        try:
            height_px = min(_to_float(t.get("height") or 86), 10_000.0)
        except ValueError:
            height_px = 86.0
        panel_h = round(max(0.5, min(10.0, height_px / 45.0)), 2)
        track_gid = str(t.get("groupId") or "").strip()
        panel_gid = track_gid if track_gid and track_gid in known_group_ids else None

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
            if t.get("collapseIsoforms") is False:
                panel["x_mishadb_collapse_isoforms"] = False
            if panel_gid:
                panel["x_mishadb_group_id"] = panel_gid
            panels.append(panel)

        elif kind == "interval":
            iv_name = str(t.get("intervalName") or "")
            if not iv_name:
                continue
            iv_panel: dict[str, Any] = {
                "name": unique_panel_name(t.get("label") or iv_name),
                "type": "intervals",
                "intervals": iv_name,
                "color": str(t.get("color") or "#14b8a6"),
                "show_labels": True,
                "height": round(max(0.5, height_px / 55.0), 2),
            }
            raw_color_by = t.get("colorBy")
            if isinstance(raw_color_by, str):
                cb = raw_color_by.strip()
                if cb and cb != "auto":
                    iv_panel["x_mishadb_color_by"] = cb
            if panel_gid:
                iv_panel["x_mishadb_group_id"] = panel_gid
            panels.append(iv_panel)

        elif kind == "track":
            tname = str(t.get("track") or "").strip()
            if not tname:
                continue
            func = str(t.get("func") or "avg")
            sshift = _export_int(t.get("sshift"), "track 'sshift'")
            eshift = _export_int(t.get("eshift"), "track 'eshift'")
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
                panel["ylim"] = [_export_float(t["yMin"], "track 'yMin'"), _export_float(t["yMax"], "track 'yMax'")]
            elif isinstance(t.get("scaleMode"), str) and t["scaleMode"].startswith("group:"):
                panel["x_mishadb_scale_group"] = t["scaleMode"]
            sw = _export_int(t.get("smoothWindow"), "track 'smoothWindow'")
            if sw > 1:
                panel["smooth_window"] = sw
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            hlines = build_hlines(t)
            if hlines:
                panel["hlines"] = hlines
            if panel_gid:
                panel["x_mishadb_group_id"] = panel_gid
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
                panel["ylim"] = [_export_float(t["yMin"], "track 'yMin'"), _export_float(t["yMax"], "track 'yMax'")]
            elif isinstance(t.get("scaleMode"), str) and t["scaleMode"].startswith("group:"):
                panel["x_mishadb_scale_group"] = t["scaleMode"]
            sw = _export_int(t.get("smoothWindow"), "track 'smoothWindow'")
            if sw > 1:
                panel["smooth_window"] = sw
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            hlines = build_hlines(t)
            if hlines:
                panel["hlines"] = hlines
            if panel_gid:
                panel["x_mishadb_group_id"] = panel_gid
            panels.append(panel)

        elif kind == "heatmap":
            raw_hm_tracks = t.get("tracks") or []
            if not isinstance(raw_hm_tracks, (list, tuple)):
                raise ValueError(f"Session 'tracks[{idx}].tracks' must be a list.")
            hm_tracks = [str(x).strip() for x in raw_hm_tracks if str(x).strip()]
            if not hm_tracks:
                continue
            func = str(t.get("func") or "")
            sshift = _export_int(t.get("sshift"), "track 'sshift'")
            eshift = _export_int(t.get("eshift"), "track 'eshift'")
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
                panel["ylim"] = [_export_float(t["yMin"], "track 'yMin'"), _export_float(t["yMax"], "track 'yMax'")]
            transforms = build_transforms(t)
            if transforms:
                panel["transforms"] = transforms
            if panel_gid:
                panel["x_mishadb_group_id"] = panel_gid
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
    if yaml_track_groups:
        cfg["x_mishadb_track_groups"] = yaml_track_groups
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
    if omitted_hic:
        header += (
            f"# Note: {omitted_hic} 2D Hi-C / contact-map track(s) (hic / model_hic) were omitted "
            "(not supported in R misha.browser YAML panels).\n"
        )
    if omitted_motifs:
        header += (
            f"# Note: {omitted_motifs} motif / PSSM track(s) (pwm / pssm_hits) were omitted "
            "(not supported in R misha.browser YAML panels).\n"
        )
    return header + dumped


def import_misha_browser_yaml(yaml_text: str, engine: Any) -> dict[str, Any]:
    """Parse a tanaylab/misha.browser YAML config into a mishadb-browser session + warnings."""
    try:
        raw = yaml.load(yaml_text, Loader=_NoAliasSafeLoader)
    except (AttributeError, RecursionError) as exc:  # malformed tags / absurd nesting
        raise ValueError(f"Could not parse YAML ({type(exc).__name__}).") from exc
    if not isinstance(raw, dict):
        raise ValueError("YAML root must be a mapping/object.")

    warnings: list[str] = []
    # One consistent view of the catalog: other threads may switch the DB or mount datasets.
    # The lock must not be held around search_genes (gene-index lock order).
    lock = getattr(engine, "_lock", None)
    with lock if lock is not None else contextlib.nullcontext():
        db_tracks = set(engine._track_names)
        db_intervals = set(engine._interval_names)
        track_info_cache = getattr(engine, "_track_info_cache", None) or {}
        track_header_cache = getattr(engine, "_track_header_cache", None) or {}
        db_tracks_2d: set[str] = set()
        for t in db_tracks:
            info = track_info_cache.get(t) or track_header_cache.get(t)
            if isinstance(info, dict):
                try:
                    if int(info.get("dimensions", 1)) == 2:
                        db_tracks_2d.add(t)
                except (TypeError, ValueError):
                    pass
        exons_set = getattr(engine, "exons_set", None)
        chrom_sizes = dict(getattr(engine, "chrom_sizes", None) or {})
        genome_name = engine.genome_name
        db_path = engine.db_path

    def _coerce_int(val: Any, default: int | None, ctx: str) -> int | None:
        if val is None or val == "":
            return default
        try:
            return _to_int(val)
        except ValueError:
            msg = f"{ctx}: invalid integer {reprlib.repr(val)} — using {default}."
            if msg not in warnings:
                warnings.append(msg)
            return default

    def _as_list(val: Any, ctx: str) -> list[Any]:
        if val is None:
            return []
        if isinstance(val, list):
            return val
        warnings.append(f"Ignored {ctx}: expected a list, got {type(val).__name__}.")
        return []

    # 1. Colors map (global)
    global_colors: dict[str, str] = {}
    if isinstance(raw.get("colors"), dict):
        for k, v in raw["colors"].items():
            if k != "_default":
                global_colors[str(k)] = r_color_to_hex(v, warnings=warnings)

    # 2. Plot defaults
    plot_cfg = raw.get("plot") if isinstance(raw.get("plot"), dict) else {}
    ext_mode = str(plot_cfg.get("extraction_mode") or "dynamic").lower()
    raw_iter = plot_cfg.get("iterator")
    default_binsize: str | int = "auto"
    if ext_mode == "fixed" and raw_iter is not None:
        try:
            default_binsize = max(1, _to_int(raw_iter))
        except ValueError:
            warnings.append(f"Invalid plot.iterator {reprlib.repr(raw_iter)} — using auto.")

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
                    s_in = 0 if raw_s is None else _to_int(raw_s)
                    e_in = 50_000 if raw_e is None else _to_int(raw_e)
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
            from .engine import StaleRequestError

            try:
                hits = [r for r in engine.search_genes(gene_q, limit=5) if r.get("type") == "gene"]
            except StaleRequestError:
                warnings.append("DB changed during import — start gene was not resolved.")
                hits = []
            if hits:
                g = hits[0]
                span_bp = start_cfg.get("span_bp")
                if span_bp:
                    try:
                        want_span = max(1000, _to_int(span_bp))
                        half = want_span // 2
                        mid = (int(g.get("gene_start", g["start"])) + int(g.get("gene_end", g["end"]))) // 2
                        chrom_len = chrom_sizes.get(g["chrom"], mid + half)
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
                        warnings.append(f"Invalid start.span_bp {reprlib.repr(span_bp)} — using the gene's span.")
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

    for vt in _as_list(raw.get("vtracks"), "'vtracks'"):
        if not isinstance(vt, dict) or not vt.get("name"):
            warnings.append("Skipped a vtracks entry that is not a mapping with a 'name'.")
            continue
        vname = str(vt["name"]).strip()
        src = vt.get("src") or vt.get("track")
        func = vt.get("func")
        expr = vt.get("expression") or vt.get("expr")
        if isinstance(vt.get("transforms"), list):
            vt_transforms[vname] = [x for x in vt["transforms"] if isinstance(x, dict)]

        it_cfg = vt.get("iterator") if isinstance(vt.get("iterator"), dict) else {}
        raw_ss = vt.get("sshift") if vt.get("sshift") is not None else it_cfg.get("sshift")
        raw_es = vt.get("eshift") if vt.get("eshift") is not None else it_cfg.get("eshift")
        sshift = _coerce_int(raw_ss, 0, f"VTrack '{vname}' sshift")
        eshift = _coerce_int(raw_es, 0, f"VTrack '{vname}' eshift")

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
                    "strand": _coerce_int(strand, None, f"VTrack '{vname}' strand"),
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

        vt_func = str(func or _DEFAULT_VTRACK_FUNC)
        raw_params = vt.get("params")
        if isinstance(raw_params, list) and len(raw_params) == 1:
            raw_params = raw_params[0]
        if isinstance(raw_params, dict):
            warnings.append(
                f"VTrack '{vname}': dict params are not supported for func='{vt_func}' and were dropped."
            )
            raw_params = None
        # The session is returned as JSON, which has no NaN/inf, dates or bytes.
        if raw_params is not None and not all(
            isinstance(x, (str, int)) or (isinstance(x, float) and math.isfinite(x))
            for x in (raw_params if isinstance(raw_params, list) else [raw_params])
        ):
            warnings.append(f"VTrack '{vname}': unsupported params {reprlib.repr(raw_params)} were dropped.")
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
            return min(h_f, 1000.0)  # callers clamp further; this keeps h * px finite
        except (TypeError, ValueError, OverflowError):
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
                return r_color_to_hex(p_colors[c], warnings=warnings)
        if single_item and panel_cfg.get("color"):
            return r_color_to_hex(panel_cfg["color"], warnings=warnings)
        for c in candidates:
            if c in global_colors:
                return global_colors[c]
        if panel_cfg.get("color"):
            return r_color_to_hex(panel_cfg["color"], warnings=warnings)
        if panel_cfg.get("fill"):
            return r_color_to_hex(panel_cfg["fill"], warnings=warnings)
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
                smooth_w = max(0, _coerce_int(tr.get("window") or 10, 10, "Smooth transform window"))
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
                "color": r_color_to_hex(hl.get("color"), "#94a3b8", warnings=warnings),
                "linetype": str(hl.get("linetype") or "dashed"),
            }
            if hl.get("label"):
                item["label"] = str(hl["label"])
            # Also handle YAML 1.1 quirk where unquoted `y:` may parse as True key
            y_val = hl.get("y") if "y" in hl else hl.get(True)
            if y_val is not None:
                try:
                    item["y"] = _to_float(y_val)
                    out.append(item)
                except ValueError:
                    warnings.append(f"Skipped hline with invalid y {reprlib.repr(y_val)}.")
            elif hl.get("stat") in ("mean", "median", "quantile", "quantile_global"):
                item["stat"] = str(hl["stat"])
                if hl.get("q") is not None:
                    try:
                        item["q"] = _to_float(hl["q"])
                    except ValueError:
                        warnings.append(f"Invalid hline q {reprlib.repr(hl['q'])} — using 0.95.")
                        item["q"] = 0.95
                out.append(item)
        return out

    # 5. Restore optional track group definitions
    session_track_groups: list[dict[str, Any]] = []
    valid_group_ids: set[str] = set()
    for raw_g in _as_list(raw.get("x_mishadb_track_groups"), "'x_mishadb_track_groups'"):
        if not isinstance(raw_g, dict):
            warnings.append("Skipped a track group entry that is not a mapping.")
            continue
        gid_raw = raw_g.get("id")
        if not isinstance(gid_raw, (str, int)) or isinstance(gid_raw, bool):
            warnings.append("Skipped a track group entry missing a valid 'id'.")
            continue
        gid = str(gid_raw).strip()[:128]
        if not gid:
            warnings.append("Skipped a track group entry missing a valid 'id'.")
            continue
        if gid in valid_group_ids:
            continue
        valid_group_ids.add(gid)
        g_label_raw = raw_g.get("label")
        g_label = (str(g_label_raw).strip()[:120] if g_label_raw is not None else "") or "Group"
        session_track_groups.append(
            {
                "id": gid,
                "label": g_label,
                "color": r_color_to_hex(raw_g.get("color"), "#38bdf8", warnings=warnings),
                "collapsed": raw_g.get("collapsed") is True,
                "sharedScale": raw_g.get("sharedScale") is True,
            }
        )

    # 6. Convert panels to mishadb-browser tracks
    out_tracks: list[dict[str, Any]] = []
    hm_generated_vts: set[str] = set()
    used_non_hm_vts: set[str] = set()
    color_idx = 0
    group_letters = ["A", "B", "C"]
    group_cursor = 0

    for panel in _as_list(raw.get("panels"), "'panels'"):
        if not isinstance(panel, dict):
            warnings.append("Skipped a panels entry that is not a mapping.")
            continue
        ptype = str(panel.get("type") or "data").lower()
        pname = str(panel.get("name") or "panel")

        raw_panel_gid = panel.get("x_mishadb_group_id")
        panel_group_id: str | None = None
        if raw_panel_gid is not None:
            if isinstance(raw_panel_gid, (str, int)) and not isinstance(raw_panel_gid, bool):
                cand_gid = str(raw_panel_gid).strip()[:128]
                if cand_gid in valid_group_ids:
                    panel_group_id = cand_gid
                elif cand_gid:
                    warnings.append(
                        f"Panel '{pname}': unknown x_mishadb_group_id '{cand_gid}' — ignored."
                    )
            else:
                warnings.append(f"Panel '{pname}': invalid x_mishadb_group_id — ignored.")

        if ptype == "ideogram":
            continue  # always displayed in fixed top stack

        if ptype == "annotation":
            if exons_set:
                raw_collapse = panel.get("x_mishadb_collapse_isoforms")
                collapse_isoforms = False if raw_collapse is False else True
                if raw_collapse is not None and not isinstance(raw_collapse, bool):
                    warnings.append(
                        f"Panel '{pname}': invalid x_mishadb_collapse_isoforms — using True."
                    )
                genes_obj: dict[str, Any] = {
                    "kind": "genes",
                    "label": "Gene Models",
                    "height": max(64, min(140, round(_parse_height(panel.get("height"), 1.0, pname) * 76))),
                    "collapseIsoforms": collapse_isoforms,
                    "color": r_color_to_hex(panel.get("color"), "#60a5fa", warnings=warnings),
                }
                if panel_group_id:
                    genes_obj["groupId"] = panel_group_id
                out_tracks.append(genes_obj)
            else:
                warnings.append("Skipped annotation panel: DB has no exons interval set.")
            continue

        if ptype == "intervals":
            iv_name = panel.get("intervals") or (panel.get("source") if panel.get("source") != "file" else None)
            if isinstance(iv_name, str) and iv_name in db_intervals:
                iv_obj: dict[str, Any] = {
                    "kind": "interval",
                    "intervalName": iv_name,
                    "label": pname or iv_name,
                    "height": max(44, min(120, round(_parse_height(panel.get("height"), 1.0, pname) * 54))),
                    "color": r_color_to_hex(
                        panel.get("color"), _DEFAULT_PALETTE[color_idx % len(_DEFAULT_PALETTE)], warnings=warnings
                    ),
                }
                raw_cb = panel.get("x_mishadb_color_by")
                if isinstance(raw_cb, str) and raw_cb.strip():
                    iv_obj["colorBy"] = raw_cb.strip()[:128]
                elif raw_cb is not None:
                    warnings.append(f"Panel '{pname}': invalid x_mishadb_color_by — ignored.")
                if panel_group_id:
                    iv_obj["groupId"] = panel_group_id
                out_tracks.append(iv_obj)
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
        raw_panel_tracks = _as_list(raw_panel_tracks, f"Panel '{pname}' tracks")

        panel_smooth, panel_log, panel_z = parse_transforms(
            _as_list(panel.get("transforms"), f"Panel '{pname}' transforms")
        )
        if panel_smooth == 0 and panel.get("smooth_window") is not None:
            try:
                sw_val = _to_int(panel["smooth_window"])
                if sw_val > 1:
                    panel_smooth = sw_val
            except ValueError:
                warnings.append(f"Panel '{pname}': invalid smooth_window '{panel.get('smooth_window')}' — ignored.")
        panel_binsize: str | int = default_binsize
        if panel.get("iterator") is not None:
            p_iter = _parse_positive_int(panel.get("iterator"))
            if p_iter is not None:
                panel_binsize = p_iter
            else:
                warnings.append(f"Panel '{pname}': invalid iterator '{panel.get('iterator')}' — using default.")
        panel_hlines = parse_hlines(_as_list(panel.get("hlines"), f"Panel '{pname}' hlines"))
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
                except (TypeError, ValueError, OverflowError):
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
            valid_hm = []
            for x in src_list:
                if not isinstance(x, str):
                    continue
                if x in db_tracks_2d:
                    warnings.append(
                        f"Panel '{pname}': track '{x}' is a 2D track and cannot be plotted in a 1D heatmap — skipped."
                    )
                    continue
                if x in db_tracks or x in vt_defs:
                    valid_hm.append(x)
            if valid_hm:
                hm_func = str(panel.get("x_mishadb_hm_func") or "auto")
                hm_sshift = _coerce_int(panel.get("x_mishadb_hm_sshift"), 0, f"Panel '{pname}' heatmap sshift")
                hm_eshift = _coerce_int(panel.get("x_mishadb_hm_eshift"), 0, f"Panel '{pname}' heatmap eshift")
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
                hm_obj: dict[str, Any] = {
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
                if panel_group_id:
                    hm_obj["groupId"] = panel_group_id
                out_tracks.append(hm_obj)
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
                    if src_s in db_tracks_2d:
                        warnings.append(
                            f"Panel '{pname}': inline track '{src_s}' is a 2D track and cannot be plotted as a 1D data panel — skipped."
                        )
                    elif src_s in db_tracks:
                        resolved_items.append(
                            {
                                "mode": "track",
                                "name": src_s,
                                "label": str(entry.get("name") or src_s),
                                "func": str(entry.get("func") or _DEFAULT_VTRACK_FUNC),
                                "sshift": _coerce_int(entry.get("sshift"), 0, f"Inline track '{src_s}' sshift"),
                                "eshift": _coerce_int(entry.get("eshift"), 0, f"Inline track '{src_s}' eshift"),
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
            elif tname in db_tracks_2d:
                warnings.append(
                    f"Panel '{pname}': track '{tname}' is a 2D track and cannot be plotted as a 1D data panel — skipped."
                )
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
            auto_hm_obj: dict[str, Any] = {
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
            if panel_group_id:
                auto_hm_obj["groupId"] = panel_group_id
            out_tracks.append(auto_hm_obj)
            continue

        # Share a group autoscale when a panel has multiple tracks and no fixed ylim
        raw_scale_group = panel.get("x_mishadb_scale_group")
        scale_mode = (
            "fixed"
            if has_ylim
            else (
                raw_scale_group.strip()
                if isinstance(raw_scale_group, str) and raw_scale_group.strip()
                else "auto"
            )
        )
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
            if panel_group_id:
                tr_obj["groupId"] = panel_group_id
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

    vlines = raw.get("vlines")
    if vlines:
        n_vlines = len(vlines) if isinstance(vlines, (list, dict)) else 1
        warnings.append(
            f"Note: {n_vlines} vlines layer(s) in YAML are not yet rendered as vertical overlays."
        )

    session = {
        "version": 1,
        "genome": genome_name,
        "db_path": db_path,
        "locus": locus,
        "tracks": out_tracks,
        "trackGroups": session_track_groups,
        "vtracks": session_vtracks,
        "customPssms": [],
    }
    return {"session": session, "warnings": warnings}
