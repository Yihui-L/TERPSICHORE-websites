"""TOML front end and lossless adapter for the TERPSICHORE 1.2 control records.

The TOML file, not an inferred NFP or pressure profile, defines the perturbation
spectrum, kinetic model, parity, current treatment and wall. Keep the complete
fixed-width masks (including inactive trailing columns) for reproducible import.
"""
from __future__ import annotations

import json
import math
import re
from functools import lru_cache
from pathlib import Path

try:
    import tomllib
except ImportError:  # Python 3.10
    import tomli as tomllib

# The packaged parameter dictionary also drives the website. Only integration
# and runtime options have defaults. No implicit defaults for the MHD problem.
PARAMETERS = json.loads(Path(__file__).with_name("parameters.json").read_text("utf8"))
_SCHEMA = {}
for _field in PARAMETERS:
    _group, _name = _field["name"].split(".")
    _SCHEMA.setdefault(_group, {})[_name] = _field

_HEAD = "mm nmin nmax mms nsmin nsmax nprocs insol".split()
_GRID = "nj nk ivac lssl lssd mmaxdf nmaxdf".split()
_FLAGS = (
    "llampr lvmtpr lmetpr lfoupr", "llhspr lrhspr leigpr lefcpr",
    "lxyzpr liotpl ldw2pl lefcpl", "lcurrf lmeshp lmeshv liters",
    "lxyzpl lefpls leqvpl lpress",
)
_REALS = (
    "pvac parfac qonax qn dsvac qvac nowall",
    "awall ewall dwall gwall drwal dzwal npwall",
    "rplmin xplo deltajp wct curfac",
)
_EIGEN = "nev nitmax al0 epspam igreen mpinit".split()


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _checked(config):
    """Check key sets and TOML types before indexing fields or resolving paths."""
    _require(isinstance(config, dict), "expected TOML tables")
    extra = config.keys() - _SCHEMA.keys()
    _require(not extra, f"unknown section(s): {sorted(extra)}")
    result = {}
    for group, schema in _SCHEMA.items():
        section = config.get(group, {})
        _require(isinstance(section, dict), f"expected table [{group}]")
        extra = section.keys() - schema.keys()
        _require(not extra, f"unknown key(s) in [{group}]: {sorted(extra)}")
        result[group] = {}
        for key, meta in schema.items():
            field = meta["name"]
            _require(key in section or meta["default"] != "必填", f"missing {field}")
            v = section.get(key, meta["default"])
            kind = meta["type"]
            if kind == "real":
                _require(type(v) in (int, float) and math.isfinite(v), f"{field}: finite real required")
                v = float(v)
            else:
                expected = {"text": str, "integer": int, "table": list, "boolean": bool}
                _require(type(v) is expected[kind], f"{field}: expected {kind}")
            result[group][key] = v
    return result


def _modes(spec, kind):
    """Yield table-row n and the active m's, after applying the mask cutoff."""
    boozer = kind == "boozer"
    first, last, mmax, width, offset = (
        (spec["nmin"], spec["nmax"], spec["mm"], 37, 0) if boozer else
        (spec["nsmin"], spec["nsmax"], spec["mms"], 56, spec["mpinit"])
    )
    rows = spec[kind]
    _require(len(rows) == last - first + 1, f"{kind}: wrong row count for n={first}..{last}")
    for n, row in enumerate(rows, first):
        _require(isinstance(row, str) and len(row) == width and not set(row) - {"0", "1"},
                 f"{kind} n={n}: expected exactly {width} binary digits")
        active = tuple(m + offset for m in range(mmax + 1) if row[m] == "1")
        if active:
            yield n, active


@lru_cache(maxsize=512)
def _coupling_mask(a, b, sign):
    """Minkowski sum or difference of two short m rows, stored as a bit set."""
    # Use the smallest m of the product as a common offset, including MPINIT.
    origin = min(a) + sign * (min(b) if sign > 0 else max(b))
    bits = 0
    for i in a:
        for j in b:
            bits |= 1 << (i + sign * j - origin)
    return origin, bits


def _capacity(rows, period, grid, name):
    """Exact union of the sum/difference modes, including negative differences.

    STABIN only stores pairs with (n1 +/- n2) divisible by NSTA; FOURIN
    nevertheless indexes the discarded terms using truncating division.
    Check the array bounds before either stage can write outside allocation.
    """
    masks = {}
    # Size integers by the occupied spectrum, not the overallocated MMAXDF.
    centre = 2 * max(abs(m) for modes in rows.values() for m in modes)
    for n, a in rows.items():
        for k, b in rows.items():
            for sign in (1, -1):
                q = n + sign * k
                origin, bits = _coupling_mask(a, b, sign)
                _require(abs(q) // period <= grid["nmaxdf"], f"nmaxdf too small for {name}")
                _require(max(abs(origin), abs(origin + bits.bit_length() - 1)) <= grid["mmaxdf"],
                         f"mmaxdf too small for {name}")
                if q % period == 0:
                    idx = q // period
                    masks[idx] = masks.get(idx, 0) | (bits << (origin + centre))
    count = sum(bits.bit_count() for bits in masks.values())
    _require(0 < count <= grid[name], f"{name}={grid[name]}: required {count} distinct products")
    return count


def _check_displacement_grid(rows, grid, nsta, parfac):
    """Check sampled basis vectors, not the sum/difference quadrature bins.

    Each n is a mask row. STABIN multiplies by NFP/NSTA and FOURIN covers
    NSTA field periods, so the toroidal modulus for these rows is NK*NSTA.
    For either pure parity (MATERP), one component uses sines and the other
    cosines. Mixed phases need not identify conjugate frequencies.
    """
    nj, nk = grid["nj"], grid["nk"] * nsta
    pure = parfac % 0.5 == 0. or abs(math.cos(math.tau * parfac)) == 1.
    seen = {}
    for n, modes in rows.items():
        for m in modes:
            mode = (m, n)
            if mode == (0, 0) and (pure or grid["ivac"]):
                raise ValueError("displacement (0, 0) has a null component for this parity or vacuum")
            slot = (m % nj, n % nk)
            conjugate = (-m % nj, -n % nk)
            if pure and slot == conjugate:
                raise ValueError(f"displacement {mode} aliases its conjugate; increase nj/nk")
            key = min(slot, conjugate) if pure else slot
            if key in seen:
                raise ValueError(f"displacement {mode} aliases {seen[key]}; check spectrum and nj/nk")
            seen[key] = mode


def mode_counts(config):
    """Compute active mode counts and *required* product counts, not capacities."""
    spec, grid = config["spectrum"], config["grid"]
    b = dict(_modes(spec, "boozer"))
    d = dict(_modes(spec, "displacement"))
    _require(0 in b.get(0, ()), "boozer must include (m,n)=(0,0)")
    _require(1 in b.get(0, ()), "boozer must include (m,n)=(1,0)")
    for group, table in (("boozer", b), ("displacement", d)):
        for n, modes in table.items():
            if n < 0 and 0 in modes:
                _require(0 not in table.get(-n, ()), f"{group}: duplicate m=0, n=±{-n}")
    _require(d, "displacement has no active modes")
    _check_displacement_grid(d, grid, spec["nsta"], config["physics"]["parfac"])
    if grid["ivac"] and config["boundary"]["nowall"] == -1:
        _require(any(0 in b.get(n, ()) for n in (-1, 1)),
                 "nowall=-1 requires an m=0, |n|=1 Boozer mode")
    lmnb = sum(map(len, b.values()))
    b[0] = b[0][1:]  # exclude the constant from the lambda reconstruction
    return {"lmnb": lmnb, "lmns": sum(map(len, d.values())),
            "lssl": _capacity(b, 1, grid, "lssl"),
            "lssd": _capacity(d, spec["nsta"], grid, "lssd")}


def _validate(config):
    c = _checked(config)
    title = c["case"]["title"]
    _require(0 < len(title) <= 8 and title.isascii() and title.isprintable() and title.strip() == title,
             "case.title must be 1..8 printable ASCII characters without surrounding spaces")
    eq, run = c["equilibrium"], c["runtime"]
    _require(eq["format"] in ("vmec", "vmec852", "desc", "fort18"), "equilibrium.format: vmec, vmec852, desc or fort18")
    _require(eq["path"].strip() and "\0" not in eq["path"], "empty or invalid equilibrium.path")
    _require(eq["format"] == "desc" or not any(eq[k] for k in ("surfaces", "mpol", "ntor")),
             "surfaces/mpol/ntor are for DESC export only")
    _require(eq["surfaces"] == 0 or 5 <= eq["surfaces"] <= 997, "surfaces: 0 or 5..997")
    _require(0 <= eq["mpol"] <= 36 and 0 <= eq["ntor"] <= 30, "mpol/ntor outside 0..36/0..30")
    _require(run["solver"] in ("python", "reference"), "solver: python or reference")
    _require(run["device"] in ("cpu", "cuda", "warp-cpu"), "device: cpu, cuda or warp-cpu")
    _require(run["solver"] != "reference" or run["device"] == "cpu", "reference solver is CPU only")
    _require(run["solver"] != "reference" or run["eigenpairs"] == 1,
             "reference solver returns one eigenpair only")
    _require(run["threads"] > 0 and run["max_iterations"] > 0, "threads/max_iterations must be positive")
    _require(0 < run["residual_tolerance"] < 1, "residual_tolerance must be in (0,1)")
    _require(1 <= run["eigenpairs"] <= 8 and run["krylov_dimension"] >= run["eigenpairs"] + 2,
             "eigenpairs must be 1..8 and krylov_dimension >= eigenpairs + 2")
    spec, grid, phys, wall, it = (c[k] for k in ("spectrum", "grid", "physics", "boundary", "iteration"))
    _require(grid["insol"] == 0 and grid["nprocs"] == 1, "requires insol=0, nprocs=1")
    _require(1 <= grid["nj"] <= 999 and 1 <= grid["nk"] <= 999, "nj/nk outside 1..999")
    _require(1 <= spec["mm"] <= 36 and 0 <= spec["mms"] <= 55, "mm/mms outside 1..36/0..55")
    _require(-30 <= spec["nmin"] <= 0 <= spec["nmax"] <= 30, "require -30 <= nmin <= 0 <= nmax <= 30")
    _require(-99 <= spec["nsmin"] <= spec["nsmax"] <= 999, "nsmin/nsmax must fit I3 and be ordered")
    _require(spec["nsta"] >= 1, "nsta must be positive")
    _require(110 <= grid["mmaxdf"] <= 9999999, "mmaxdf must accommodate 56 fixed columns (>=110)")
    _require(grid["nmaxdf"] >= max(abs(spec[k]) for k in ("nmin", "nmax", "nsmin", "nsmax")),
             "nmaxdf does not cover all row indices")
    _require(phys["modelk"] in range(4), "modelk must be 0..3")
    _require(phys["qonax"] != 0, "qonax must not be zero")
    _require(phys["lcurrf"] in (1, 2, 9), "lcurrf must be 1, 2 or 9")
    _require(phys["deltajp"] >= 0, "deltajp must be nonnegative")
    _require(wall["igreen"] == 0, "only igreen=0 is supported")
    _require(wall["nowall"] in (-2, -1, 0, 1), "nowall must be -2, -1, 0 or 1")
    _require(grid["ivac"] >= 0 and wall["qvac"] > 1, "require ivac >= 0 and qvac > 1")
    if grid["ivac"]:
        _require(grid["lmeshv"] >= 0 and wall["dsvac"] > 0 and wall["pvac"] > 1,
                 "pseudo-vacuum requires lmeshv >= 0, dsvac > 0 and pvac > 1")
        _require(wall["nowall"] >= 0 or wall["awall"] > 1, "scaled wall requires awall > 1")
        # A formally positive step may round back to the interface in float64.
        step = (math.exp(1 - grid["ivac"]) if not grid["lmeshv"]
                else (1.0 / grid["ivac"]) ** grid["lmeshv"])
        _require(1.0 + wall["dsvac"] * step > 1.0, "first vacuum cell collapses at float64 precision")
    _require(it["nev"] == 1, "use nev=1; request Python eigenpairs via runtime.eigenpairs")
    _require(it["nitmax"] >= 2 and it["epspam"] > 0, "require nitmax >= 2 and epspam > 0")
    mode_counts(c)
    return c


def validate_equilibrium(config, nfp, ns, mnmax=None):
    """Cross-check physical periods and array bounds after loading equilibrium data."""
    _require(nfp > 0 and nfp % config["spectrum"]["nsta"] == 0, "nsta must divide NFP")
    _require(5 <= ns <= 997, "equilibrium requires 5..997 radial surfaces")
    if mnmax is not None:
        # EQINVM allocates ML(LMNB-1) but indexes ML through LMNV=MPNT.
        lmnb = sum(len(m) for _, m in _modes(config["spectrum"], "boozer"))
        _require(0 < mnmax < lmnb, f"require LMNB={lmnb} > MPNT={mnmax} for EQINVM")


def validate_modes(config, nfp, ns, modes):
    """Validate actual (m, signed xn/NFP), for both array and legacy inputs."""
    validate_equilibrium(config, nfp, ns, len(modes))
    table = dict(_modes(config["spectrum"], "boozer"))
    # Check the same sampled lambda basis before a native export as before
    # the Python solve. The constant is a gauge, not an unknown.
    nj, nk = config["grid"]["nj"], config["grid"]["nk"]
    bins = set()
    for n, row in table.items():
        for m in row:
            if (m, n) == (0, 0):
                continue
            slot, opposite = (m % nj, n % nk), (-m % nj, -n % nk)
            key = min(slot, opposite)
            _require(slot != opposite and key not in bins,
                     f"lambda spectrum aliases at {(m, n)}; increase nj/nk")
            bins.add(key)
    wall = config["boundary"]
    if config["grid"]["ivac"] and wall["nowall"] == 1:
        # EQINVM: every non-axisymmetric term includes the fundamental
        # NPWALL; DWALL also produces its second harmonic.
        active = (wall["drwal"] or wall["dzwal"] or wall["dwall"]
                  or (wall["awall"] and wall["ewall"] != 1.))
        _require(not active or wall["npwall"] % nfp == 0,
                 "prescribed wall harmonics must respect equilibrium field periodicity")
    seen = set()
    for m, xn in modes:
        _require(int(m) == m and int(xn) == xn and xn % nfp == 0, "non-integral equilibrium mode")
        m, n = int(m), int(xn) // nfp
        _require(m in table.get(n, ()), f"boozer missing equilibrium mode m={m}, n={n} (xn={xn})")
        _require((m, n) not in seen, f"duplicate equilibrium mode {(m, n)}")
        seen.add((m, n))


def validate_fort18(config, path):
    """Check a compatibility export's header and first spectral table."""
    with Path(path).open(encoding="ascii") as f:
        head = f.readline()
        inverse = _float(head[36:48])
        _require(1e-4 <= inverse <= 1, "invalid inverse NFP in fort.18")
        nfp = round(1.0 / inverse)
        _require(abs(nfp * inverse - 1) <= 6e-6, "inconsistent inverse NFP in fort.18")
        mpnt = int(head[60:64])
        validate_equilibrium(config, nfp, int(head[64:68]), mpnt)
        modes = []
        for _ in range(mpnt):
            line = f.readline()
            modes.append((_float(line[1:23]), _float(line[23:45])))
            _require(f.readline(), "incomplete fort.18 mode")
        validate_modes(config, nfp, int(head[64:68]), modes)


def load_config(path, *, device=None, threads=None, solver=None):
    """Return a checked copy with the equilibrium file relative to this TOML file."""
    path = Path(path)
    with path.open("rb") as fp:
        cfg = tomllib.load(fp)
    runtime = cfg.setdefault("runtime", {})
    _require(isinstance(runtime, dict), "expected table [runtime]")
    for key, value in (("device", device), ("threads", threads), ("solver", solver)):
        if value is not None:
            runtime[key] = value
    cfg = _validate(cfg)
    eq = cfg["equilibrium"]
    eq["path"] = str((path.parent / Path(eq["path"]).expanduser()).resolve())
    return cfg


def write_toml(config, path):
    """Write explicit inputs, preserving signs and unused mask columns."""
    cfg = _validate(config)
    out = []
    for key, section in cfg.items():
        out.append(f"[{key}]")
        for field, value in section.items():
            if isinstance(value, list):
                first = section["nmin" if field == "boozer" else "nsmin"]
                out.append(f"{field} = [")
                out.extend(f'  "{row}",  # n = {n}' for n, row in enumerate(value, first))
                out.append("]")
            else:
                out.append(f"{field} = {json.dumps(value, ensure_ascii=False, allow_nan=False)}")
        out.append("")
    Path(path).write_text("\n".join(out), encoding="utf8")


def _integer(v, width):
    result = f"{v:{width}d}"
    _require(len(result) == width, f"{v} cannot be represented in I{width}")
    return result


def _exponential(v):
    # 1P E12 input: include an explicit exponent and decimal point so Fortran
    # neither scales the number nor inserts an implied decimal. Never silently
    # round a model parameter to the old template's 4 decimal places.
    for precision in (4, 5, 6):
        candidate = f"{v:#12.{precision}E}"
        if len(candidate) == 12 and float(candidate) == v:
            return candidate
    raise ValueError(f"{v} cannot round-trip through E12; specify the intended rounded value")


def _float(field):
    value = field.strip().upper().replace("D", "E")
    # Do not guess decimal scaling for 1P fields without explicit exponent.
    _require(re.fullmatch(r"[+-]?(?:\d+\.\d*|\.\d+)E[+-]?\d+", value),
             f"expected explicit decimal and exponent in 1P field: {field!r}")
    return float(value)


def write_input(config, path):
    """Emit exactly the physical records read by EQINVM and STABIN (1.2)."""
    cfg = _validate(config)
    f = {key: val for section in cfg.values() for key, val in section.items()}
    out = [" " * 15 + f["title"], "C", "C    " + "".join(f"{k.upper():>6}" for k in _HEAD),
           " " * 5 + "".join(_integer(f[k], 6) for k in _HEAD), "C",
           "C    " + "".join(f"{k.upper():>{w}}" for k, w in zip(_GRID, [6]*5 + [7]*2)),
           " " * 5 + "".join(_integer(f[k], w) for k, w in zip(_GRID, [6]*5 + [7]*2)), "C",
           "C     BOOZER MODES", "C     m = 0 ... 36", "C", "C     n label at right"]

    def masks(name, first):
        for n, row in enumerate(f[name], first):
            out.append(" " * 5 + "".join(" " + bit for bit in row) + _integer(n, 3))

    masks("boozer", f["nmin"])
    out.append("C")
    for names in _FLAGS:
        out.append("".join(f"{k.upper():>12}" for k in names.split()))
        out.append("".join(_integer(f[k], 12) for k in names.split()))
    for names in _REALS:
        keys = names.split()
        out.extend(("C", "C " + names.upper()))
        row = "".join(_exponential(f[k]) for k in keys[:6])
        out.append(row + ("     " + _integer(f[keys[6]], 2) if len(keys) == 7 else ""))
    for k in ("modelk", "nsta"):
        out.extend(("C", f"{'C ' + k.upper() + ' =':<71}" + _integer(f[k], 6)))
    out.extend(("C", "C     DISPLACEMENT MODES", "C", "C     m = 0 ... 55; n label at right"))
    masks("displacement", f["nsmin"])
    out.extend(("C", "C   " + " ".join(_EIGEN).upper(),
                "".join(_exponential(f[k]) if k in ("al0", "epspam") else _integer(f[k], 7)
                        for k in _EIGEN), "C"))
    Path(path).write_text("\n".join(out) + "\n", encoding="ascii")


def read_input(path, *, format="fort18", equilibrium_path="fort.18"):
    """Import an explicit 1.2 fixed-column control file; reject guessed layouts."""
    lines = Path(path).read_text(encoding="ascii").splitlines()
    values = {}

    def fields(index, widths, start=0):
        _require(0 <= index < len(lines), f"missing control record at line {index+1}")
        row = lines[index]
        for width in widths:
            yield row[start:start + width]
            start += width

    def ints(index, keys, widths, start=0):
        values.update(zip(keys, map(int, fields(index, widths, start))))

    def rows(index, first, last, width):
        _require(first <= last and last - first < len(lines), "invalid mode range")
        result = []
        for n in range(first, last + 1):
            bits = [int(x) for x in fields(index, [2]*width, 5)]
            _require(all(x in (0, 1) for x in bits), f"invalid mode on line {index+1}")
            label = lines[index][5 + 2*width:].strip()
            _require(not label or int(label) == n, f"inconsistent n label on line {index+1}")
            result.append("".join(map(str, bits)))
            index += 1
        return result

    values["title"] = next(fields(0, [8], 15)).strip()
    ints(3, _HEAD, [6]*8, 5)
    ints(6, _GRID, [6]*5 + [7]*2, 5)
    values["boozer"] = rows(12, values["nmin"], values["nmax"], 37)
    i = 12 + len(values["boozer"])
    for j, names in enumerate(_FLAGS):
        ints(i + 2 + 2*j, names.split(), [12]*4)
    for j, names in enumerate(_REALS):
        keys = names.split()
        index = i + 13 + 3*j
        values.update(zip(keys[:6], map(_float, fields(index, [12]*min(len(keys), 6)))))
        if len(keys) == 7:
            ints(index, keys[-1:], [2], 77)
    ints(i + 21, ["modelk"], [6], 71)
    ints(i + 23, ["nsta"], [6], 71)
    values["displacement"] = rows(i + 28, values["nsmin"], values["nsmax"], 56)
    j = i + 30 + len(values["displacement"])
    ints(j, _EIGEN[:2], [7]*2)
    values.update(zip(_EIGEN[2:4], map(_float, fields(j, [12]*2, 14))))
    ints(j, _EIGEN[4:], [7]*2, 38)
    cfg = {g: {k: values[k] for k in s if k in values} for g, s in _SCHEMA.items()}
    cfg["equilibrium"].update(format=format, path=str(equilibrium_path))
    return _validate(cfg)


def import_input(source, destination, *, format="fort18", equilibrium_path="fort.18"):
    """Convert an existing control file to TOML with its equilibrium path attached."""
    write_toml(read_input(source, format=format, equilibrium_path=equilibrium_path), destination)


def display_mask(config, pencil, z):
    """PARVEC diagnostic for a single mode; never change its physical normalization.

    PAMERA STPFWD uses one Euclidean norm for both components, vacuum included.
    PARVEC then thresholds the plasma's raw X (not xi_half) and Y coefficients.
    """
    import numpy as np
    _require(not np.iscomplexobj(z), "expected a real eigenvector")
    q = np.asarray(z, dtype=float)
    norm = np.linalg.norm(q)
    _require(np.isfinite(norm) and norm > 0., "expected a finite nonzero eigenvector")
    x = np.max(np.abs(pencil.xi(q)[1:pencil.ni+1]), axis=0)
    y = np.max(np.abs(pencil.eta(q)[:pencil.ni]), axis=0)
    options = config["output"]
    return (options["lefcpl"] == 1) & (np.maximum(x, y)/norm > options["xplo"])
