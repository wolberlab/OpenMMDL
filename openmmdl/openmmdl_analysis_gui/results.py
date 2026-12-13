"""Read an ``openmmdl analysis`` results folder into JSON-ready structures."""

from __future__ import annotations

import ast
import json
import pickle
import re
import struct
import tempfile
import threading
import zipfile
from collections import OrderedDict
from pathlib import Path

from openmmdl.openmmdl_analysis.openmmdlanalysis import parse_xyz
from openmmdl.openmmdl_analysis_gui.runner import RUN_FILE

SCHEMA_DIRS = [("residue", "BindingModes_residue"), ("ligand", "BindingModes_ligand")]
IMAGE_EXT = {".png", ".svg", ".jpg", ".jpeg", ".gif"}
# Bigger images (the Markov plots are ~18000 px wide) are linked, not shown inline.
INLINE_IMAGE_MAX_PX = 4000

_ANSI_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
_lock = threading.Lock()
_frames_cache = OrderedDict()
_universe_cache = OrderedDict()


def _cached(cache, key, build, size=4):
    with _lock:
        if key in cache:
            cache.move_to_end(key)
            return cache[key]
    value = build()
    with _lock:
        cache[key] = value
        while len(cache) > size:
            cache.popitem(last=False)
    return value


def _rel(root, path):
    return Path(path).relative_to(root).as_posix()


def _png_size(path):
    with open(path, "rb") as handle:
        header = handle.read(24)
    if header[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    return struct.unpack(">II", header[16:24])


def _read_run_file(root):
    path = root / RUN_FILE
    if path.is_file():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None
    return None


def _first_hetatm_resname(pdb):
    if not pdb.is_file():
        return None
    with pdb.open("r", errors="replace") as handle:
        for line in handle:
            if line.startswith(("HETATM", "ATOM  ")):
                return line[17:21].strip()
    return None


def schema_dirs(root):
    found = [{"id": sid, "dir": name} for sid, name in SCHEMA_DIRS if (root / name).is_dir()]
    if not found and (root / "df_all.csv").is_file():
        found.append({"id": "default", "dir": ""})
    return found


def _read_rmsd(root):
    path = root / "RMSD" / "RMSD_over_time.csv"
    if not path.is_file():
        return None
    import pandas as pd

    df = pd.read_csv(path, sep=" ", index_col=0)
    return {
        "frames": [int(f) for f in df.index],
        "series": [
            {"name": str(name), "values": [None if v != v else float(v) for v in df[name]]}
            for name in df.columns
        ],
    }


class _PlainUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"refusing to load {module}.{name}")


def _read_interacting_waters(path):
    try:
        with open(path, "rb") as handle:
            data = _PlainUnpickler(handle).load()
    except (OSError, pickle.UnpicklingError, EOFError):
        return []
    return sorted(int(x) for x in data) if isinstance(data, (list, tuple, set)) else []


def _stable_waters(root):
    result = []
    for folder in sorted(root.glob("stableWaters_clusterEps_*")):
        levels = []
        for level in sorted(folder.glob("clusterSize*"), key=lambda p: int(p.name[11:] or 0)):
            rep = level / "representative_waters.pdb"
            levels.append(
                {
                    "name": level.name,
                    "minFrames": int(level.name[11:] or 0),
                    "clusters": len(list(level.glob("cluster_*.pdb"))),
                    "representative": _rel(root, rep) if rep.is_file() else None,
                    "residues": (
                        _rel(root, level / "interacting_residues.csv")
                        if (level / "interacting_residues.csv").is_file()
                        else None
                    ),
                }
            )
        stable_csv = folder / "stable_waters.csv"
        result.append(
            {
                "dir": folder.name,
                "eps": folder.name.split("_")[-1],
                "levels": levels,
                "csv": _rel(root, stable_csv) if stable_csv.is_file() else None,
            }
        )
    return result


def _log_messages(root):
    path = root / "openmmdl.log"
    if not path.is_file():
        return None
    messages = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = _ANSI_RE.sub("", line).strip()
        level, _, text = line.partition(": ")
        if level in ("WARNING", "ERROR", "CRITICAL"):
            messages.append({"level": level.lower(), "text": text})
    return {"path": "openmmdl.log", "messages": messages}


def list_files(root):
    files = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.name.startswith("."):
            continue
        rel = _rel(root, path)
        entry = {"path": rel, "size": path.stat().st_size, "ext": path.suffix.lower()}
        if entry["ext"] in IMAGE_EXT:
            size = _png_size(path) if entry["ext"] == ".png" else None
            entry["image"] = True
            entry["inline"] = size is None or max(size) <= INLINE_IMAGE_MAX_PX
            if size:
                entry["width"], entry["height"] = size
        files.append(entry)
    return files


FIGURE_EXT = IMAGE_EXT | {".pdf", ".eps", ".ps", ".tif", ".tiff"}


def zip_folder(root, sub="", figures_only=False):
    """ZIP of a results folder (or one of its subfolders) in a temporary file, rewound."""
    root = Path(root).resolve()
    base = (root / sub).resolve()
    if base != root and root not in base.parents:
        raise ValueError("Folder is outside the results folder.")
    if not base.is_dir():
        raise FileNotFoundError(str(base))
    handle = tempfile.TemporaryFile()
    with zipfile.ZipFile(handle, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(base.rglob("*")):
            if path.is_file() and (not figures_only or path.suffix.lower() in FIGURE_EXT):
                archive.write(path, f"{root.name}/{_rel(root, path)}")
    handle.seek(0)
    return handle


def load_summary(root):
    root = Path(root).resolve()
    run = _read_run_file(root)
    values = (run or {}).get("values", {})
    schemas = schema_dirs(root)
    ligand = values.get("ligand_name") or _first_hetatm_resname(root / "lig.pdb")

    structure = None
    clouds = None
    waters = []
    for schema in schemas:
        vis = root / schema["dir"] / "Visualization"
        if (vis / "interacting_waters.pdb").is_file() and structure is None:
            traj = vis / "interacting_waters.dcd"
            structure = {
                "pdb": _rel(root, vis / "interacting_waters.pdb"),
                "traj": _rel(root, traj) if traj.is_file() else None,
            }
            if (vis / "interacting_waters.pkl").is_file():
                waters = _read_interacting_waters(vis / "interacting_waters.pkl")
        if (vis / "clouds.json").is_file() and clouds is None:
            clouds = _rel(root, vis / "clouds.json")
    if structure is None and (root / "complex.pdb").is_file():
        structure = {"pdb": "complex.pdb", "traj": None}
    if structure and structure["traj"]:
        structure["frames"] = trajectory_length(root, structure["pdb"], structure["traj"])

    rmsd_matrix = next(iter(sorted((root / "RMSD").glob("RMSD_between_the_frames.*"))), None)
    return {
        "root": str(root),
        "name": root.name,
        "run": run,
        "ligand": ligand,
        "peptide": values.get("peptide") or None,
        "threshold": int(values.get("binding") or 40),
        "minTransition": int(values.get("min_transition") or 1),
        "schemas": schemas,
        "rmsd": _read_rmsd(root),
        "rmsdMatrix": _rel(root, rmsd_matrix) if rmsd_matrix else None,
        "structure": structure,
        "clouds": clouds,
        "interactingWaters": waters,
        "stableWaters": _stable_waters(root),
        "log": _log_messages(root),
        "files": list_files(root),
    }


# --- binding-mode features (df_all.csv) ---------------------------------------------------

TYPE_ORDER = [
    "hydrophobic",
    "acceptor",
    "donor",
    "waterbridge",
    "pistacking",
    "pication",
    "saltbridge_ni",
    "saltbridge_pi",
    "halogen",
    "metal",
]


def _serials(tokens):
    serials = []
    for token in tokens:
        for part in token.split(","):
            if not part.isdigit():
                return []
            serials.append(int(part))
    return serials


def parse_feature_name(name, kind):
    """Split a df_all feature column into partner, ligand atom serials and group.

    Mirrors the naming in BindingModeProcesser and the ligand-atom grouping in
    BarcodePlotter.
    """
    tokens = name.split("_")
    group = None
    if kind == "hydrophobic":
        atoms = tokens[1:-1]
    elif kind in ("acceptor", "donor", "waterbridge"):
        atoms = tokens[1:-2]
    elif kind == "halogen":
        atoms, group = tokens[1:2], tokens[2] if len(tokens) > 3 else None
    elif kind == "pistacking":
        atoms = tokens[1:-1]
    elif kind == "pication":
        atoms, group = tokens[1:-2], tokens[-2]
    elif kind in ("saltbridge_ni", "saltbridge_pi"):
        atoms, group = tokens[1:-3], tokens[-3]
    elif kind == "metal":
        atoms, group = tokens[1:2], tokens[2] if len(tokens) > 3 else None
    else:
        atoms = []
    return {"partner": tokens[0], "ligandAtoms": _serials(atoms), "group": group}


def _runs(flags):
    """Run-length encode a 0/1 sequence as [start, length, start, length, ...]."""
    runs, start = [], None
    for i, flag in enumerate(flags):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            runs += [start, i - start]
            start = None
    if start is not None:
        runs += [start, len(flags) - start]
    return runs


def _int_or_none(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def _load_frames(df_path):
    import pandas as pd

    from openmmdl.openmmdl_analysis.visualization.barcodes import BarcodeGenerator

    df = pd.read_csv(df_path, low_memory=False)
    df = df.drop(columns=[c for c in df.columns if c.startswith("Unnamed")])
    df["FRAME"] = pd.to_numeric(df["FRAME"], errors="coerce")
    df = df.dropna(subset=["FRAME"])
    df["FRAME"] = df["FRAME"].astype(int)

    kinds = {}
    for kind, columns in BarcodeGenerator(df).interactions.items():
        for column in columns:
            kinds.setdefault(column, kind)
    feature_cols = [c for c in df.columns if c in kinds]
    for column in feature_cols:
        df[column] = pd.to_numeric(df[column], errors="coerce").fillna(0).astype("int8")
    return df, feature_cols, kinds


def _frames_df(root, schema_dir):
    path = Path(root) / schema_dir / "df_all.csv"
    return _cached(_frames_cache, (str(path), path.stat().st_mtime), lambda: _load_frames(path))


def _top_modes(folder):
    path = folder / "top_10_binding_modes.csv"
    if not path.is_file():
        return None
    import pandas as pd

    df = pd.read_csv(path)
    return [
        {
            "mode": row["Binding Mode"],
            "firstFrame": _int_or_none(row["First Frame"]),
            "frames": [int(f) for f in ast.literal_eval(str(row["All Frames"]))],
            "representativeFrame": _int_or_none(row["Representative Frame"]),
            "percent": float(row["Percentage Occurrence"]),
        }
        for _, row in df.iterrows()
    ]


def _schema_figures(root, folder):
    states = folder / "Binding_Modes_Markov_States"
    individual = {}
    for path in sorted((states / "individual_figures").glob("*_merged.png")):
        individual[path.name[: -len("_merged.png")]] = _rel(root, path)
    markov = []
    for path in states.glob("markov_chain_plot_*.*"):
        threshold = path.stem.rsplit("_", 1)[-1]
        if threshold.isdigit():
            markov.append({"threshold": int(threshold), "path": _rel(root, path)})
    numbering = next(iter(sorted(folder.glob("ligand_numbering.*"))), None)
    arranged = states / "all_binding_modes_arranged.png"
    pdbs = {p.stem: _rel(root, p) for p in states.glob("Binding_Mode_*.pdb")}
    return {
        "arranged": _rel(root, arranged) if arranged.is_file() else None,
        "individual": individual,
        "markov": sorted(markov, key=lambda m: m["threshold"]),
        "ligandNumbering": _rel(root, numbering) if numbering else None,
        "modePdbs": pdbs,
    }


def _bridging_waters(df, feature_cols, kinds):
    """[frame, water index] of every frame with a water bridge, per interaction; like
    BarcodeGenerator's water-ID barcode, a frame counts its first bridging water."""
    import pandas as pd

    if "WATER_IDX" not in df.columns:
        return {}
    result = {}
    for column in feature_cols:
        if kinds[column] != "waterbridge":
            continue
        rows = df.loc[df[column] == 1, ["FRAME", "WATER_IDX"]]
        rows = rows.assign(WATER=pd.to_numeric(rows["WATER_IDX"], errors="coerce"))
        rows = rows.dropna(subset=["WATER"]).drop_duplicates("FRAME")
        result[column] = [[int(f), int(w)] for f, w in zip(rows["FRAME"], rows["WATER"])]
    return result


def load_schema(root, schema_dir):
    root = Path(root).resolve()
    folder = root / schema_dir
    df, feature_cols, kinds = _frames_df(root, schema_dir)
    frames = sorted(df["FRAME"].unique().tolist())
    presence = df.groupby("FRAME")[feature_cols].max().reindex(frames, fill_value=0)

    features = []
    for column in feature_cols:
        flags = presence[column].tolist()
        rows = df.loc[df[column] == 1]
        residues = []
        if {"RESNR", "RESTYPE", "RESCHAIN"} <= set(df.columns):
            seen = set()
            for resnr, resname, chain in rows[["RESNR", "RESTYPE", "RESCHAIN"]].itertuples(
                index=False
            ):
                key = (_int_or_none(resnr), str(resname), str(chain))
                if key[0] is None or key in seen:
                    continue
                seen.add(key)
                residues.append({"resnr": key[0], "resname": key[1], "chain": key[2]})
        features.append(
            {
                "id": column,
                "type": kinds[column],
                **parse_feature_name(column, kinds[column]),
                "residues": residues,
                "count": int(sum(flags)),
                "runs": _runs(flags),
            }
        )
    return {
        "frames": frames,
        "features": features,
        "bridgingWaters": _bridging_waters(df, feature_cols, kinds),
        "topModes": _top_modes(folder),
        "figures": _schema_figures(root, folder),
    }


def frame_interactions(root, schema_dir, frame):
    """Interaction geometry of one frame: ligand/protein (and water) points per row."""
    df, feature_cols, _ = _frames_df(Path(root).resolve(), schema_dir)
    rows = df.loc[df["FRAME"] == int(frame)]
    result = []
    for _, row in rows.iterrows():
        active = [c for c in feature_cols if row[c] == 1]
        if not active:
            continue
        lig = parse_xyz(row.get("LIGCOO")) or parse_xyz(row.get("TARGETCOO"))
        prot = parse_xyz(row.get("PROTCOO")) or parse_xyz(row.get("METALCOO"))
        if lig is None or prot is None:
            continue
        result.append(
            {
                "features": active,
                "ligand": lig,
                "partner": prot,
                "water": parse_xyz(row.get("WATERCOO")),
            }
        )
    return result


# --- pharmacophore -------------------------------------------------------------------------

# Interaction kinds PharmacophoreGenerator turns into LigandScout features.
PHARMACOPHORE_TYPES = {
    "hydrophobic": "H",
    "acceptor": "HBA",
    "donor": "HBD",
    "pistacking": "AR",
    "saltbridge_pi": "PI",
    "saltbridge_ni": "NI",
}


def _mean(points):
    return [round(sum(axis) / len(points), 3) for axis in zip(*points)]


def pharmacophore(root, schema_dir, frames=None):
    """Pharmacophore features over the given frames (all when None), as PharmacophoreGenerator
    builds them: each interaction at the mean of its ligand (and protein) points."""
    df, feature_cols, kinds = _frames_df(Path(root).resolve(), schema_dir)
    if frames is not None:
        df = df.loc[df["FRAME"].isin([int(f) for f in frames])]
    features = []
    for column in feature_cols:
        ftype = PHARMACOPHORE_TYPES.get(kinds[column])
        if ftype is None:
            continue
        rows = df.loc[df[column] == 1]
        if rows.empty:
            continue
        lig = [parse_xyz(v) for v in rows["LIGCOO"]]
        prot = [parse_xyz(v) for v in rows["PROTCOO"]]
        if ftype in ("H", "PI", "NI"):
            points = [p for p in lig if p is not None]
            if not points:
                continue
            ligand, partner = _mean(points), None
        else:
            pairs = [(a, b) for a, b in zip(lig, prot) if a is not None and b is not None]
            if not pairs:
                continue
            ligand, partner = _mean([a for a, _ in pairs]), _mean([b for _, b in pairs])
            if ligand == partner:
                continue
        features.append(
            {
                "id": column,
                "type": ftype,
                "ligand": ligand,
                "partner": partner,
                "frames": int(rows["FRAME"].nunique()),
            }
        )
    return {"frames": int(df["FRAME"].nunique()), "features": features}


# --- methods / provenance ------------------------------------------------------------------

# PLIP settings reported in a methods section: (config attribute, description, relation, unit).
PLIP_CUTOFFS = [
    ("HYDROPH_DIST_MAX", "hydrophobic contacts", "≤", "Å"),
    ("HBOND_DIST_MAX", "hydrogen bonds, donor–acceptor distance", "≤", "Å"),
    ("HBOND_DON_ANGLE_MIN", "hydrogen bonds, donor angle", "≥", "°"),
    ("PISTACK_DIST_MAX", "π-stacking, ring centroid distance", "≤", "Å"),
    ("PISTACK_ANG_DEV", "π-stacking, deviation from parallel or perpendicular", "≤", "°"),
    ("PISTACK_OFFSET_MAX", "π-stacking, offset", "≤", "Å"),
    ("PICATION_DIST_MAX", "π-cation interactions", "≤", "Å"),
    ("SALTBRIDGE_DIST_MAX", "salt bridges", "≤", "Å"),
    ("HALOGEN_DIST_MAX", "halogen bonds", "≤", "Å"),
    ("WATER_BRIDGE_MINDIST", "water bridges, water–partner distance", "≥", "Å"),
    ("WATER_BRIDGE_MAXDIST", "water bridges, water–partner distance", "≤", "Å"),
    ("METAL_DIST_MAX", "metal complexes", "≤", "Å"),
]
METHODS_PACKAGES = ["openmmdl", "plip", "prolif", "MDAnalysis", "rdkit"]


def methods_info(root):
    """Package versions and the interaction-detection cutoffs of a results folder, for a methods text."""
    from importlib import metadata

    versions = {}
    for name in METHODS_PACKAGES:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            continue
    run = _read_run_file(Path(root).resolve()) or {}
    engine = (run.get("values") or {}).get("interaction_package") or "plip"
    cutoffs = []
    if engine == "plip":
        from plip.basic import config

        cutoffs = [
            {
                "name": name,
                "description": text,
                "relation": relation,
                "value": getattr(config, name),
                "unit": unit,
            }
            for name, text, relation, unit in PLIP_CUTOFFS
            if hasattr(config, name)
        ]
    return {"versions": versions, "engine": engine, "cutoffs": cutoffs}


# --- 2D ligand depiction ---------------------------------------------------------------------


def _ligand_mol(root, ligand):
    import MDAnalysis as mda
    from rdkit import Chem

    universe = mda.Universe(str(root / "complex.pdb"))
    atoms = universe.select_atoms(f"resname {ligand}")
    if not len(atoms):
        raise ValueError(f"No residue named {ligand} in complex.pdb")
    first = atoms.residues[0].atoms
    serials = [int(i) for i in first.ids]
    try:
        mol = first.convert_to("RDKIT")
    except Exception:
        block = "".join(_pdb_lines(root / "complex.pdb", set(serials)))
        mol = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
        if mol is None:
            raise
        for atom, serial in zip(mol.GetAtoms(), serials):
            atom.SetIntProp("_serial", serial)
        return mol
    for atom in mol.GetAtoms():
        atom.SetIntProp("_serial", serials[atom.GetIntProp("_MDAnalysis_index")])
    return mol


def _pdb_lines(pdb, serials):
    with pdb.open("r", errors="replace") as handle:
        for line in handle:
            if line.startswith(("ATOM  ", "HETATM")) and _int_or_none(line[6:11]) in serials:
                yield line


def ligand_depiction(root, ligand, width=460, height=340):
    """SVG of the ligand plus the drawing position of every heavy atom, keyed by serial."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    root = Path(root).resolve()
    mol = _ligand_mol(root, ligand)
    heavy = Chem.RWMol(mol)
    for atom in sorted(heavy.GetAtoms(), key=lambda a: -a.GetIdx()):
        if atom.GetAtomicNum() == 1:
            heavy.RemoveAtom(atom.GetIdx())
    mol = heavy.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.padding = 0.08
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    atoms = []
    for atom in mol.GetAtoms():
        point = drawer.GetDrawCoords(atom.GetIdx())
        atoms.append(
            {
                "serial": atom.GetIntProp("_serial"),
                "symbol": atom.GetSymbol(),
                "x": round(point.x, 2),
                "y": round(point.y, 2),
            }
        )
    return {
        "svg": drawer.GetDrawingText().replace("svg:", ""),
        "width": width,
        "height": height,
        "atoms": atoms,
    }


# --- ProLIF ligand network --------------------------------------------------------------------

PROLIF_NAMES = {
    "hydrophobic": "Hydrophobic",
    "acceptor": "HBAcceptor",
    "donor": "HBDonor",
    "waterbridge": "WaterBridge",
    "pistacking": "PiStacking",
    "saltbridge_ni": "Anionic",
    "saltbridge_pi": "Cationic",
    "halogen": "XBDonor",
    "metal": "MetalAcceptor",
}

# Must be in <head> so vis sizes its canvas to the frame from the start.
_NETWORK_STYLE = """
<style>
  html, body { margin: 0; height: 100%; overflow: hidden; background: #fff; }
  #mynetwork { width: 100% !important; height: 100vh !important; }
  #networklegend { display: none; }
</style>
"""

# Lets the GUI toggle interactions in place and hear clicks on residues and edges.
_NETWORK_BRIDGE = """
<script>
(function () {
  var net = ifp, E = net.body.data.edges, N = net.body.data.nodes;
  var OFF = { color: "#e2e8f0", opacity: 0.6 };
  function apply(active, emphasis) {
    var eu = [], nu = [], live = {};
    E.forEach(function (e) {
      if (!e.oaFeature) return;
      var on = active.has(e.oaFeature);
      if (on) live[e.to] = true;
      var w = emphasis.has(e.oaFeature) ? e.oaWidth * 1.8 + 2 : e.oaWidth;
      eu.push({ id: e.id, color: on ? { color: e.oaColor } : OFF, width: on ? w : 1,
                font: { color: on ? "#0f172a" : "#cbd5e1" } });
    });
    E.update(eu);
    N.forEach(function (n) {
      if (n.group !== "protein") return;
      var on = !!live[n.id];
      nu.push({ id: n.id, color: on ? n.oaColor : "#f1f5f9",
                font: { color: on ? n.oaFont : "#94a3b8" } });
    });
    N.update(nu);
  }
  E.forEach(function (e) {
    if (e.oaFeature) E.update({ id: e.id, oaColor: e.color, oaWidth: Math.max(e.width, 2) });
  });
  N.forEach(function (n) {
    if (n.group === "protein")
      N.update({ id: n.id, oaColor: n.color, oaFont: (n.font && n.font.color) || "black" });
  });
  // Stabilization can finish before this script runs; ProLIF then has already turned physics off.
  var settled = false;
  function settle() {
    if (settled) return;
    settled = true;
    net.setOptions({ physics: false });
    net.fit({ animation: false });
    parent.postMessage({ type: "oa-network-ready" }, "*");
  }
  net.once("stabilizationIterationsDone", settle);
  setTimeout(function () { if (net.physics && net.physics.physicsEnabled === false) settle(); }, 0);
  setTimeout(settle, 4000);
  window.addEventListener("resize", function () { net.fit({ animation: false }); });
  net.on("click", function (p) {
    var features = [];
    if (p.nodes.length) {
      E.forEach(function (e) { if (e.oaFeature && e.to === p.nodes[0]) features.push(e.oaFeature); });
    } else if (p.edges.length) {
      var e = E.get(p.edges[0]);
      if (e && e.oaFeature) features.push(e.oaFeature);
    }
    if (features.length) parent.postMessage({ type: "oa-network-toggle", features: features }, "*");
  });
  window.addEventListener("message", function (ev) {
    var d = ev.data || {};
    if (d.type === "oa-network-state") apply(new Set(d.active), new Set(d.emphasis || []));
    if (d.type === "oa-network-fit") net.fit({ animation: { duration: 300 } });
    if (d.type === "oa-network-export") {
      var url = null, error = null;
      try {
        var canvas = document.querySelector("#mynetwork canvas");
        url = canvas ? canvas.toDataURL("image/png") : null;
      } catch (e) {
        error = String(e);
      }
      parent.postMessage({ type: "oa-network-image", url: url, error: error }, "*");
    }
  });
})();
</script>
"""


def _prolif_interaction(kind, group):
    if kind == "pication":
        return "PiCation" if (group or "").lower() in ("aromatic", "pi") else "CationPi"
    return PROLIF_NAMES.get(kind)


def _mean_distance(rows):
    distances = []
    for lig, prot in rows[["LIGCOO", "PROTCOO"]].head(200).itertuples(index=False):
        a, b = parse_xyz(lig), parse_xyz(prot)
        if a and b:
            distances.append(sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5)
    return sum(distances) / len(distances) if distances else 0.0


_CDN_SCRIPT_RE = re.compile(
    r'<script[^>]*src="https://unpkg\.com/vis-network[^"]*"[^>]*></script>'
)
_CDN_STYLE_RE = re.compile(r'<link[^>]*href="https://unpkg\.com/vis-network[^"]*"[^>]*/?>')


def lignetwork_html(root, schema_dir, ligand, feature_ids, vis_url):
    """ProLIF LigNetwork of the given df_all features; edges carry their feature id.

    ``vis_url`` replaces ProLIF's CDN copy of vis-network, so the view also works offline.
    """
    import pandas as pd
    from prolif.plotting.network import LigNetwork
    from prolif.residue import ResidueId

    root = Path(root).resolve()
    mol = _ligand_mol(root, ligand)
    index_of = {atom.GetIntProp("_serial"): atom.GetIdx() for atom in mol.GetAtoms()}
    lig_resid = str(ResidueId.from_atom(mol.GetAtomWithIdx(0)))
    df, _, kinds = _frames_df(root, schema_dir)
    n_frames = df["FRAME"].nunique()

    records, edge_ids = [], []
    for fid in feature_ids:
        kind = kinds.get(fid)
        parsed = parse_feature_name(fid, kind) if kind else None
        interaction = _prolif_interaction(kind, parsed["group"]) if parsed else None
        atoms = (
            tuple(index_of[s] for s in parsed["ligandAtoms"] if s in index_of) if parsed else ()
        )
        if not interaction or not atoms:
            continue
        if kind in ("donor", "halogen"):
            # LigNetwork draws donors from the second atom of the tuple (the hydrogen).
            atoms = (atoms[0], atoms[0])
        rows = df.loc[df[fid] == 1]
        for (resnr, resname, chain), group in rows.groupby(
            ["RESNR", "RESTYPE", "RESCHAIN"], dropna=False
        ):
            number = _int_or_none(resnr)
            if number is None:
                continue
            chain = None if chain != chain or chain in ("", "skip") else str(chain)
            protein = str(ResidueId(str(resname), number, chain))
            records.append(
                {
                    "ligand": lig_resid,
                    "protein": protein,
                    "interaction": interaction,
                    "atoms": atoms,
                    "weight": group["FRAME"].nunique() / n_frames,
                    "distance": _mean_distance(group),
                    "components": "ligand_protein",
                }
            )
            edge_ids.append((f"{fid}|{protein}", fid))
    if not records:
        raise ValueError("None of these interactions can be drawn on the ligand.")

    class FeatureNetwork(LigNetwork):
        def _make_interactions(self, mass=2):
            super()._make_interactions(mass)
            for edge, (edge_id, fid) in zip(self.edges, edge_ids):
                edge["id"] = edge_id
                edge["oaFeature"] = fid

    table = pd.DataFrame(records).set_index(["ligand", "protein", "interaction", "atoms"])
    network = FeatureNetwork(table[["weight", "distance", "components"]], mol)
    html = network._get_html(width="100%", height="100%", fontsize=18, show_interaction_data=True)
    html = _CDN_SCRIPT_RE.sub(f'<script type="text/javascript" src="{vis_url}"></script>', html)
    html = _CDN_STYLE_RE.sub("", html)
    html = html.replace("</head>", _NETWORK_STYLE + "</head>")
    return html.replace("</body>", _NETWORK_BRIDGE + "</body>")


# --- trajectory frames ------------------------------------------------------------------------


def _universe(root, pdb_rel, traj_rel):
    import MDAnalysis as mda

    pdb, traj = root / pdb_rel, root / traj_rel
    key = (str(pdb), str(traj), pdb.stat().st_mtime, traj.stat().st_mtime)
    return _cached(_universe_cache, key, lambda: mda.Universe(str(pdb), str(traj)), size=2)


def trajectory_length(root, pdb_rel, traj_rel):
    return len(_universe(Path(root), pdb_rel, traj_rel).trajectory)


def frame_coordinates(root, pdb_rel, traj_rel, index, fit_to=None):
    """Coordinates of one frame as little-endian float32 xyz triples; with fit_to, the whole frame
    is moved so its protein backbone fits onto that frame's (to overlay two frames)."""
    universe = _universe(Path(root).resolve(), pdb_rel, traj_rel)
    with _lock:
        if fit_to is not None:
            backbone = universe.select_atoms("backbone or nucleicbackbone")
            universe.trajectory[int(fit_to)]
            reference = backbone.positions.copy()
        universe.trajectory[int(index)]
        positions = universe.atoms.positions.copy()
        if fit_to is not None:
            mobile = backbone.positions
            centre, target = mobile.mean(axis=0), reference.mean(axis=0)
            rotation = _rotation(mobile - centre, reference - target)
            positions = (positions - centre) @ rotation.T + target
    return positions.astype("<f4").tobytes()


# --- ligand and protein dynamics -------------------------------------------------------------

WATER_RESNAMES = "HOH WAT SOL TIP3 TIP4 TIP5 SPC T3P T4P"
COVALENT_RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57}
COVALENT_RADII.update({"CL": 1.02, "BR": 1.2, "I": 1.39, "B": 0.84, "SE": 1.2})
# Neighbours further than this from every ligand atom cannot cover its solvent-accessible surface.
SASA_NEIGHBOUR_CUTOFF = 8.0
# Intramolecular H-bond criteria of MDAnalysis HydrogenBondAnalysis.
HBOND_DA_MAX = 3.0
HBOND_ANGLE_MIN = 150.0
_dynamics_cache = OrderedDict()


def _element(atom):
    element = (getattr(atom, "element", "") or "").strip().upper()
    if element:
        return element
    letters = "".join(c for c in atom.name if c.isalpha()).upper()
    return letters[:2] if letters[:2] in ("CL", "BR") else letters[:1]


def _ligand_graph(elements, positions):
    """Covalent bonds guessed from distances, and the number of bonds between every atom pair."""
    import numpy as np

    n = len(elements)
    radii = np.array([COVALENT_RADII.get(e, 0.8) for e in elements])
    distance = np.linalg.norm(positions[:, None] - positions[None], axis=2)
    bonded = (distance < radii[:, None] + radii[None] + 0.4) & ~np.eye(n, dtype=bool)
    hops = np.full((n, n), n + 1)
    for source in range(n):
        hops[source, source] = 0
        frontier = [source]
        while frontier:
            step = []
            for atom in frontier:
                for other in np.flatnonzero(bonded[atom]):
                    if hops[source, other] > hops[source, atom] + 1:
                        hops[source, other] = hops[source, atom] + 1
                        step.append(other)
            frontier = step
    return bonded, hops


def _hbond_triples(elements, bonded, hops):
    """(donor, hydrogen, acceptor) inside the ligand, donor and acceptor at least three bonds apart."""
    polar = [i for i, e in enumerate(elements) if e in ("N", "O")]
    return [
        (donor, hydrogen, acceptor)
        for donor in polar
        for hydrogen in bonded[donor].nonzero()[0]
        if elements[hydrogen] == "H"
        for acceptor in polar
        if acceptor != donor and hops[donor, acceptor] >= 3
    ]


def _count_hbonds(triples, positions):
    import numpy as np

    if not triples:
        return 0
    donor, hydrogen, acceptor = (positions[list(t)] for t in zip(*triples))
    to_donor, to_acceptor = donor - hydrogen, acceptor - hydrogen
    cosine = (to_donor * to_acceptor).sum(1) / (
        np.linalg.norm(to_donor, axis=1) * np.linalg.norm(to_acceptor, axis=1)
    )
    angle = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    distance = np.linalg.norm(donor - acceptor, axis=1)
    return int(((distance <= HBOND_DA_MAX) & (angle >= HBOND_ANGLE_MIN)).sum())


def _rotation(mobile, reference):
    """Rotation that fits centred mobile coordinates onto the centred reference."""
    from MDAnalysis.analysis.align import rotation_matrix

    return rotation_matrix(mobile.astype("f8"), reference.astype("f8"))[0]


def _rmsf(positions):
    import numpy as np

    return np.sqrt(((positions - positions.mean(axis=0)) ** 2).sum(axis=2).mean(axis=0))


def _trajectory_pass(pdb, traj, ligand, peptide, frames):
    """Per analysed frame: ligand and Cα coordinates fitted on the protein backbone, raw ligand
    coordinates, and the ligand's surfaces, radius of gyration and intramolecular H-bonds."""
    import MDAnalysis as mda
    import mdtraj as md
    import numpy as np

    # A private universe, so the pass does not hold the lock the 3D view's frame requests need.
    universe = mda.Universe(str(pdb), str(traj))
    selection = f"chainID {peptide}" if peptide else f"resname {ligand}"
    found = universe.select_atoms(selection)
    if not len(found):
        raise ValueError(f"No atoms match '{selection}' in {pdb.name}")
    lig = found if peptide else found.residues[0].atoms
    # Selected from the universe: on a group, select_atoms would also restrict "group lig" to it.
    near_ligand = f"not group lig and not resname {WATER_RESNAMES} and around {SASA_NEIGHBOUR_CUTOFF} group lig"
    fit = universe.select_atoms("(backbone or nucleicbackbone) and not group lig", lig=lig)
    calpha = universe.select_atoms("protein and name CA and not group lig", lig=lig)
    frames = [f for f in frames if 0 <= f < len(universe.trajectory)]
    if not frames:
        raise ValueError("None of the analysed frames is in the trajectory")

    elements = [_element(a) for a in lig]
    lig_fitted, lig_raw, ca_fitted, rgyr, hbonds = [], [], [], [], []
    neighbours = set()
    reference = triples = None
    for frame in frames:
        universe.trajectory[frame]
        centre = fit.positions.mean(axis=0)
        if reference is None:
            reference = fit.positions - centre
            origin = centre
            bonded, hops = _ligand_graph(elements, lig.positions)
            triples = _hbond_triples(elements, bonded, hops)
        rotation = _rotation(fit.positions - centre, reference)
        lig_fitted.append((lig.positions - centre) @ rotation.T)
        ca_fitted.append((calpha.positions - centre) @ rotation.T)
        lig_raw.append(lig.positions.copy())
        rgyr.append(float(lig.radius_of_gyration()))
        hbonds.append(_count_hbonds(triples, lig.positions))
        near = universe.select_atoms(near_ligand, lig=lig)
        neighbours.update(near.indices.tolist())

    subset = np.array(sorted(set(lig.indices.tolist()) | neighbours))
    ligand_in_subset = np.searchsorted(subset, lig.indices)
    xyz = np.empty((len(frames), len(subset), 3), dtype="f4")
    for k, frame in enumerate(frames):
        universe.trajectory[frame]
        xyz[k] = universe.atoms.positions[subset] / 10.0
    complex_traj = md.Trajectory(xyz, md.load_topology(str(pdb)).subset(subset))
    in_complex = md.shrake_rupley(complex_traj, mode="atom")[:, ligand_in_subset].sum(axis=1) * 100
    alone_atoms = md.shrake_rupley(complex_traj.atom_slice(ligand_in_subset), mode="atom") * 100
    alone = alone_atoms.sum(axis=1)
    polar_h = [
        i
        for i, e in enumerate(elements)
        if e == "H" and any(elements[j] in ("N", "O") for j in bonded[i].nonzero()[0])
    ]
    polar = [i for i, e in enumerate(elements) if e in ("N", "O")] + polar_h
    return {
        "frames": frames,
        "lig": lig,
        "elements": elements,
        "calpha": calpha,
        "lig_fitted": np.array(lig_fitted),
        "origin": origin,
        "lig_raw": np.array(lig_raw),
        "ca_fitted": np.array(ca_fitted),
        "properties": {
            "sasa": in_complex,
            "buried": 100 * (1 - in_complex / np.maximum(alone, 1e-6)),
            "psa": alone_atoms[:, polar].sum(axis=1),
            "rgyr": np.array(rgyr),
            "hbonds": np.array(hbonds, dtype=float),
        },
    }


def _dynamics_data(root, pdb_rel, traj_rel, ligand, peptide, frames):
    pdb, traj = root / pdb_rel, root / traj_rel
    frames = [int(f) for f in frames]
    key = (
        str(pdb),
        str(traj),
        pdb.stat().st_mtime,
        traj.stat().st_mtime,
        ligand,
        peptide,
        tuple(frames),
    )
    return _cached(
        _dynamics_cache, key, lambda: _trajectory_pass(pdb, traj, ligand, peptide, frames), size=2
    )


def dynamics(root, pdb_rel, traj_rel, ligand, peptide, frames, rmsf_frames=None):
    """Ligand properties of every analysed frame, and ligand and Cα RMSF over rmsf_frames (a
    frame range or a binding mode's frames; all analysed frames when None)."""
    import numpy as np

    root = Path(root).resolve()
    data = _dynamics_data(root, pdb_rel, traj_rel, ligand, peptide, frames)
    position = {frame: i for i, frame in enumerate(data["frames"])}
    wanted = data["frames"] if rmsf_frames is None else rmsf_frames
    window = [position[int(f)] for f in wanted if int(f) in position]
    if not window:
        raise ValueError("None of the chosen frames is in the trajectory")
    lig_fitted = data["lig_fitted"][window]
    raw = data["lig_raw"][window]
    centred = raw - raw.mean(axis=1, keepdims=True)
    # Fit on the ligand itself: onto its first frame, then once more onto the mean structure.
    self_fitted = np.array([p @ _rotation(p, centred[0]).T for p in centred])
    mean = self_fitted.mean(axis=0)
    self_fitted = np.array([p @ _rotation(p, mean).T for p in centred])
    on_protein, on_ligand = _rmsf(lig_fitted), _rmsf(self_fitted)
    ca_rmsf = _rmsf(data["ca_fitted"][window]) if len(data["calpha"]) else []
    return {
        "frames": data["frames"],
        "properties": {name: np.round(v, 2).tolist() for name, v in data["properties"].items()},
        "path": _ligand_path(data),
        "torsions": _torsions(root, ligand, peptide, data),
        "ligand": [
            {
                "index": int(atom.index),
                "serial": int(atom.id),
                "name": atom.name,
                "element": element,
                "protein": round(float(on_protein[i]), 3),
                "ligand": round(float(on_ligand[i]), 3),
            }
            for i, (atom, element) in enumerate(zip(data["lig"], data["elements"]))
            if element != "H"
        ],
        "residues": [
            {
                "chain": atom.chainID if hasattr(atom, "chainID") else "",
                "resnr": int(atom.resid),
                "resname": atom.resname,
                "rmsf": round(float(value), 3),
            }
            for atom, value in zip(data["calpha"], ca_rmsf)
        ],
    }


def _ligand_path(data):
    """Centre of the ligand's heavy atoms in every analysed frame, fitted on the protein backbone
    and placed in the coordinates of the first analysed frame (for the pocket-exit distance)."""
    import numpy as np

    heavy = [i for i, e in enumerate(data["elements"]) if e != "H"]
    centres = data["lig_fitted"][:, heavy].mean(axis=1) + data["origin"]
    return np.round(centres, 2).tolist()


def _dihedrals(p0, p1, p2, p3):
    """Dihedral angles in degrees (-180 to 180) for arrays of four points."""
    import numpy as np

    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    x = (v * w).sum(-1)
    y = (np.cross(b1, v) * w).sum(-1)
    return np.degrees(np.arctan2(y, x))


def _torsions(root, ligand, peptide, data):
    """Every rotatable bond of a small-molecule ligand, as four heavy-atom serials and its dihedral in
    every analysed frame."""
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import Lipinski

    if peptide or not (Path(root) / "complex.pdb").is_file():
        return []
    try:
        mol = _ligand_mol(Path(root), ligand)
    except Exception:
        return []
    heavy = Chem.RWMol(mol)
    for atom in sorted(heavy.GetAtoms(), key=lambda a: -a.GetIdx()):
        if atom.GetAtomicNum() == 1:
            heavy.RemoveAtom(atom.GetIdx())
    mol = heavy.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    index = {int(atom.id): i for i, atom in enumerate(data["lig"])}
    torsions = []
    for b, c in mol.GetSubstructMatches(Lipinski.RotatableBondSmarts):
        a = min(n.GetIdx() for n in mol.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx() != c)
        d = min(n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != b)
        serials = [mol.GetAtomWithIdx(i).GetIntProp("_serial") for i in (a, b, c, d)]
        if not all(s in index for s in serials):
            continue
        points = [data["lig_raw"][:, index[s]] for s in serials]
        torsions.append({"atoms": serials, "angles": np.round(_dihedrals(*points), 1).tolist()})
    return torsions


# PLIP cutoff of the distance each interaction kind is detected by.
DISTANCE_CUTOFFS = {
    "hydrophobic": "HYDROPH_DIST_MAX",
    "acceptor": "HBOND_DIST_MAX",
    "donor": "HBOND_DIST_MAX",
    "pistacking": "PISTACK_DIST_MAX",
    "pication": "PICATION_DIST_MAX",
    "saltbridge_ni": "SALTBRIDGE_DIST_MAX",
    "saltbridge_pi": "SALTBRIDGE_DIST_MAX",
    "halogen": "HALOGEN_DIST_MAX",
}
# The protein point of an interaction is the atom at PROTCOO, or the centre of the residue atoms
# around it (rings, charged groups); further than this from PROTCOO an atom is not part of it.
GROUP_RADIUS = 1.7


def _points_at(atoms, xyz):
    """Indices of the atom at xyz, or of the atoms whose centre it is."""
    import numpy as np

    if xyz is None or not len(atoms):
        return []
    distance = np.linalg.norm(atoms.positions - np.array(xyz), axis=1)
    if distance.min() < 0.25:
        return [int(atoms[int(distance.argmin())].index)]
    group = atoms[distance < GROUP_RADIUS]
    if len(group) and np.linalg.norm(group.positions.mean(axis=0) - np.array(xyz)) < 0.5:
        return [int(i) for i in group.indices]
    return []


def interaction_distances(root, schema_dir, pdb_rel, traj_rel, feature_ids, frames):
    """For each interaction, the distance between its ligand and protein points in every analysed
    frame (present or not), with the detection cutoff where PLIP found it."""
    import MDAnalysis as mda
    import numpy as np

    root = Path(root).resolve()
    df, _, kinds = _frames_df(root, schema_dir)
    universe = mda.Universe(str(root / pdb_rel), str(root / traj_rel))
    by_serial = {int(serial): i for i, serial in enumerate(universe.atoms.ids)}
    n = len(universe.trajectory)
    groups = {}
    for feature in feature_ids:
        kind = kinds.get(feature)
        if kind not in DISTANCE_CUTOFFS:
            continue
        rows = df.loc[df[feature] == 1]
        rows = rows[rows["FRAME"] < n]
        if rows.empty:
            continue
        row = rows.iloc[0]
        universe.trajectory[int(row["FRAME"])]
        chain = str(row.get("RESCHAIN", ""))
        residue = universe.select_atoms(
            f"resid {int(row['RESNR'])} and resname {row['RESTYPE']}"
            + (f" and chainID {chain}" if chain and chain != "nan" else "")
        )
        serials = parse_feature_name(feature, kind)["ligandAtoms"]
        ligand = [by_serial[s] for s in serials if s in by_serial]
        if not ligand:
            ligand = _points_at(universe.atoms, parse_xyz(row["LIGCOO"]))
        if kind == "hydrophobic":
            # PLIP measures hydrophobic contacts between the closest pair of carbons; carbons bonded
            # to N or O (CA, the carbonyl C) are not hydrophobic.
            protein = [int(i) for i in residue.select_atoms("element C and not name C CA").indices]
        else:
            protein = _points_at(residue, parse_xyz(row["PROTCOO"]))
        if protein and ligand:
            groups[feature] = (ligand, protein, kind == "hydrophobic")
    frames = [int(f) for f in frames if 0 <= int(f) < n]
    distances = {feature: [] for feature in groups}
    for frame in frames:
        universe.trajectory[frame]
        positions = universe.atoms.positions
        for feature, (ligand, protein, closest) in groups.items():
            if closest:
                pairs = positions[ligand][:, None] - positions[protein][None]
                gap = float(np.linalg.norm(pairs, axis=2).min())
            else:
                gap = float(np.linalg.norm(positions[ligand].mean(0) - positions[protein].mean(0)))
            distances[feature].append(round(gap, 2))
    cutoffs = {}
    if ((_read_run_file(root) or {}).get("values") or {}).get(
        "interaction_package", "plip"
    ) == "plip":
        from plip.basic import config

        cutoffs = {f: getattr(config, DISTANCE_CUTOFFS[kinds[f]], None) for f in groups}
    return {
        "frames": frames,
        "distances": {
            feature: {"values": values, "cutoff": cutoffs.get(feature)}
            for feature, values in distances.items()
        },
    }


def atom_measures(root, pdb_rel, traj_rel, sets, frames):
    """For each set of atom indices, its geometry in every given frame: the distance of two atoms
    (Å), the angle of three at the middle one, or the dihedral of four (degrees)."""
    import numpy as np

    universe = _universe(Path(root).resolve(), pdb_rel, traj_rel)
    sets = [[int(i) for i in atoms] for atoms in sets if 2 <= len(atoms) <= 4]
    frames = [int(f) for f in frames if 0 <= int(f) < len(universe.trajectory)]
    values = [[] for _ in sets]
    with _lock:
        for frame in frames:
            universe.trajectory[frame]
            positions = universe.atoms.positions.astype("f8")
            for k, atoms in enumerate(sets):
                p = positions[atoms]
                if len(atoms) == 2:
                    value = np.linalg.norm(p[0] - p[1])
                elif len(atoms) == 3:
                    u, v = p[0] - p[1], p[2] - p[1]
                    cosine = u @ v / (np.linalg.norm(u) * np.linalg.norm(v))
                    value = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
                else:
                    value = _dihedrals(*(p[i][None] for i in range(4)))[0]
                values[k].append(round(float(value), 2))
    return {"frames": frames, "values": values}


def pose_rmsd(root, pdb_rel, traj_rel, ligand, peptide, frame_a, frame_b):
    """Ligand heavy-atom RMSD between two frames: with frame b fitted on frame a's protein backbone
    (how far the pose moved in the pocket), and with the two ligands fitted onto each other (how
    different their shapes are)."""
    import numpy as np

    universe = _universe(Path(root).resolve(), pdb_rel, traj_rel)
    selection = f"chainID {peptide}" if peptide else f"resname {ligand}"
    with _lock:
        found = universe.select_atoms(selection)
        if not len(found):
            raise ValueError(f"No atoms match '{selection}'")
        lig = found if peptide else found.residues[0].atoms
        heavy = lig[np.array([_element(a) != "H" for a in lig])]
        backbone = universe.select_atoms(
            "(backbone or nucleicbackbone) and not group lig", lig=lig
        )
        universe.trajectory[int(frame_a)]
        backbone_a, ligand_a = backbone.positions.astype("f8"), heavy.positions.astype("f8")
        universe.trajectory[int(frame_b)]
        backbone_b, ligand_b = backbone.positions.astype("f8"), heavy.positions.astype("f8")

    def rmsd(a, b):
        return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))

    centre_a, centre_b = backbone_a.mean(axis=0), backbone_b.mean(axis=0)
    rotation = _rotation(backbone_b - centre_b, backbone_a - centre_a)
    in_pocket = rmsd(ligand_a, (ligand_b - centre_b) @ rotation.T + centre_a)
    a, b = ligand_a - ligand_a.mean(axis=0), ligand_b - ligand_b.mean(axis=0)
    shape = rmsd(a, b @ _rotation(b, a).T)
    return {"pocket": round(in_pocket, 2), "shape": round(shape, 2)}


# Protein residues this close to the ligand in any sampled frame move with every frame in 3D.
STREAM_POCKET = 10.0
STREAM_SAMPLES = 50
_stream_cache = OrderedDict()


def stream_atoms(root, pdb_rel, traj_rel, ligand, peptide):
    """Atoms whose coordinates the 3D view updates frame by frame: backbones (for the cartoon),
    every non-polymer atom (ligand, cofactors, waters) and the residues near the ligand. Side
    chains far from the ligand are drawn nowhere, so they keep the coordinates of the topology."""
    import numpy as np

    root = Path(root).resolve()
    pdb, traj = root / pdb_rel, root / traj_rel
    key = (str(pdb), str(traj), pdb.stat().st_mtime, traj.stat().st_mtime, ligand, peptide)

    def build():
        import MDAnalysis as mda

        universe = mda.Universe(str(pdb), str(traj))
        ligand_sel = f"chainID {peptide}" if peptide else f"resname {ligand}"
        keep = set(
            universe.select_atoms(
                f"backbone or nucleicbackbone or name CA or not (protein or nucleic) or ({ligand_sel})"
            ).indices.tolist()
        )
        n = len(universe.trajectory)
        for frame in range(0, n, max(1, n // STREAM_SAMPLES)):
            universe.trajectory[frame]
            near = universe.select_atoms(
                f"byres (protein and around {STREAM_POCKET} ({ligand_sel}))"
            )
            keep.update(near.indices.tolist())
        return np.array(sorted(keep), dtype=np.int64)

    return _cached(_stream_cache, key, build, size=2)


def frame_batch(root, pdb_rel, traj_rel, start, count, ligand, peptide):
    """Coordinates of the streamed atoms for count consecutive frames from start, as little-endian
    float32 xyz triples, frame after frame."""
    import numpy as np

    subset = stream_atoms(root, pdb_rel, traj_rel, ligand, peptide)
    universe = _universe(Path(root).resolve(), pdb_rel, traj_rel)
    end = min(int(start) + int(count), len(universe.trajectory))
    chunks = []
    with _lock:
        for frame in range(int(start), end):
            universe.trajectory[frame]
            chunks.append(universe.atoms.positions[subset].astype("<f4"))
    return np.concatenate(chunks).tobytes() if chunks else b""
