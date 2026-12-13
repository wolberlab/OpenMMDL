import json
import pickle
import threading
import time
import zipfile
from pathlib import Path

import pytest

from openmmdl.openmmdl_analysis.cli import build_parser
from openmmdl.openmmdl_analysis_gui import filesystem, options, results
from openmmdl.openmmdl_analysis_gui.runner import AnalysisRun
from openmmdl.openmmdl_analysis_gui.server import app

DATA_IN = Path(__file__).resolve().parents[1] / "data" / "in"

FEATURES = [
    "166ARGA_4220,4221_Carboxylate_NI_saltbridge",
    "165ASPA_4203_Acceptor_hbond",
    "60GLUA_4206_4207_4216_4217_4218_4205_hydrophobic",
]


def _pdb_line(record, serial, name, resname, chain, resid, element, xyz=(0.0, 0.0, 0.0)):
    return (
        f"{record:<6}{serial:>5} {name:<4} {resname:<3} {chain}{resid:>4}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {element:>2}\n"
    )


@pytest.fixture
def results_folder(tmp_path):
    """A minimal results folder: df_all.csv for one schema, RMSD, a run file and the log."""
    schema = tmp_path / "BindingModes_residue"
    schema.mkdir()
    rows = []
    presence = {
        1: [FEATURES[0], FEATURES[1]],
        2: [FEATURES[0]],
        3: [FEATURES[0], FEATURES[2]],
        4: [],
    }
    for frame, present in presence.items():
        if not present:
            rows.append({"FRAME": frame, "INTERACTION": "skip"})
        for feature in present:
            resnr, restype = (166, "ARG") if "ARG" in feature else (165, "ASP")
            if "GLU" in feature:
                resnr, restype = 60, "GLU"
            row = {
                "FRAME": frame,
                "INTERACTION": feature.rsplit("_", 1)[1],
                "RESNR": resnr,
                "RESTYPE": restype,
                "RESCHAIN": "A",
                "LIGCOO": "(1.0, 2.0, 3.0)",
                "PROTCOO": "(np.float64(4.0), np.float64(6.0), np.float64(3.0))",
            }
            row.update({f: int(f == feature) for f in FEATURES})
            rows.append(row)
    columns = ["FRAME", "INTERACTION", "RESNR", "RESTYPE", "RESCHAIN", "LIGCOO", "PROTCOO"]

    def csv_line(cells):
        return ",".join(f'"{c}"' if "," in c else c for c in cells) + "\n"

    with open(schema / "df_all.csv", "w") as handle:
        handle.write(csv_line([""] + columns + FEATURES))
        for i, row in enumerate(rows):
            handle.write(csv_line([str(i)] + [str(row.get(c, 0)) for c in columns + FEATURES]))

    (tmp_path / "RMSD").mkdir()
    (tmp_path / "RMSD" / "RMSD_over_time.csv").write_text(
        'frame backbone protein "resname UNK"\n0 0.0 0.0 0.0\n1 1.25 1.5 2.0\n'
    )
    (tmp_path / "missing_frames_filled.csv").write_text("FRAME\n1\n")
    (tmp_path / "openmmdl.log").write_text("INFO: fine\nWARNING: \x1b[1mcareful\x1b[0m\n")
    (tmp_path / "analysis_gui_run.json").write_text(
        json.dumps(
            {"command": "openmmdl analysis", "values": {"ligand_name": "UNK", "binding": 30}}
        )
    )
    return tmp_path


def test_option_schema_follows_the_cli_parser():
    schema = options.option_schema()
    fields = {f["dest"]: f for f in schema["fields"]}
    assert fields["topology"]["flag"] == "-t"
    assert fields["topology"]["required"] is True
    assert fields["binding"]["default"] == 40
    assert "accepts" not in fields["frame_rmsd"]["help"]
    assert {g["id"] for g in schema["groups"]} >= {"inputs", "ligand", "analysis"}


def test_build_argv_leaves_out_defaults_and_round_trips():
    values = {
        "topology": "top.pdb",
        "trajectory": "traj.dcd",
        "ligand_name": "UNK",
        "binding": 40,
        "water_eps": 1,
        "representative_frame": True,
        "frame_rmsd": False,
        "verbose": True,
        "min_transition": 5,
    }
    argv = options.build_argv(values)
    assert argv[:6] == ["-t", "top.pdb", "-d", "traj.dcd", "-n", "UNK"]
    assert "-b" not in argv and "--watereps" not in argv and "-r" not in argv
    parsed = build_parser().parse_args(argv)
    assert parsed.representative_frame is True
    assert parsed.verbose is True
    assert int(parsed.min_transition) == 5


def test_validate_reports_missing_inputs_and_conflicts(tmp_path):
    errors, _ = options.validate({}, "")
    assert {"topology", "trajectory", "ligand_name", "output_dir"} <= set(errors)

    top = tmp_path / "top.pdb"
    top.write_text("END\n")
    errors, _ = options.validate(
        {
            "topology": str(top),
            "trajectory": str(tmp_path / "missing.dcd"),
            "peptide": "B",
            "interaction_package": "prolif",
            "special_ligand": "HEM",
            "binding": 140,
        },
        str(tmp_path / "out"),
    )
    assert "topology" not in errors and "ligand_name" not in errors
    assert errors["trajectory"] == "File not found."
    assert "special_ligand" in errors and "binding" in errors


def test_validate_warns_about_long_output_paths(tmp_path, monkeypatch):
    monkeypatch.setattr(options, "_long_paths_enabled", lambda: False)
    _, warnings = options.validate({}, str(tmp_path / ("x" * 120)))
    assert any("260 characters" in w for w in warnings)


def test_inspect_topology_suggests_the_ligand(tmp_path):
    lines = [
        _pdb_line("ATOM", 1, "CA", "ALA", "A", 1, "C"),
        _pdb_line("ATOM", 2, "CA", "GLY", "A", 2, "C"),
    ]
    lines += [_pdb_line("HETATM", 3 + i, f"C{i}", "LIG", "A", 10, "C") for i in range(6)]
    lines.append(_pdb_line("HETATM", 9, "H1", "LIG", "A", 10, "H"))
    lines.append(_pdb_line("HETATM", 10, "O", "HOH", "W", 20, "O"))
    lines.append(_pdb_line("HETATM", 11, "NA", "NA", "I", 30, "NA"))
    pdb = tmp_path / "system.pdb"
    pdb.write_text("".join(lines) + "END\n")
    (tmp_path / "lig.sdf").write_text("")

    info = filesystem.inspect_topology(pdb)
    assert info["suggestedLigand"] == "LIG"
    assert info["ligands"][0]["heavyAtoms"] == 6
    assert info["waters"] == 1 and info["ions"] == 1
    assert info["chains"] == [{"id": "A", "residues": 2, "nucleic": False}]
    assert info["sdfNearby"] == [str(tmp_path / "lig.sdf")]


def test_detect_simulation_finds_final_output(tmp_path):
    base = tmp_path / "Final_Output" / "All_Atoms"
    base.mkdir(parents=True)
    for name in ("centered_top.pdb", "centered_traj.dcd", "UNK.sdf"):
        (base / name).write_text("")
    found = filesystem.detect_simulation(tmp_path)
    assert len(found) == 1
    assert found[0]["topology"].endswith("centered_top.pdb")
    assert found[0]["ligands"] == [str(base / "UNK.sdf")]


def test_default_output_dir_skips_used_folders(tmp_path, monkeypatch):
    monkeypatch.setattr(filesystem.Path, "home", lambda: tmp_path)
    first = filesystem.default_output_dir("C:\\data\\system.pdb")
    assert first == tmp_path / "openmmdl_analysis" / "system"
    (first / "inputs").mkdir(parents=True)
    assert filesystem.default_output_dir("system.pdb").name == "system_2"


def test_api_upload_writes_into_the_inputs_folder(client, tmp_path):
    reply = client.post(
        "/api/upload",
        query_string={"name": "..\\evil/../top.pdb", "outputDir": str(tmp_path)},
        data=b"ATOM\n",
    )
    body = reply.get_json()
    assert reply.status_code == 200
    assert Path(body["path"]) == tmp_path / "inputs" / "top.pdb"
    assert (tmp_path / "inputs" / "top.pdb").read_bytes() == b"ATOM\n"


def test_list_dir_hides_dotfiles_and_lists_folders_first(results_folder):
    (results_folder / ".hidden").write_text("")
    listing = filesystem.list_dir(str(results_folder))
    names = [e["name"] for e in listing["entries"]]
    assert ".hidden" not in names
    assert names.index("RMSD") < names.index("openmmdl.log")
    assert listing["isResults"] is True


@pytest.mark.parametrize(
    "name, kind, expected",
    [
        (FEATURES[0], "saltbridge_ni", ("166ARGA", [4220, 4221], "Carboxylate")),
        (FEATURES[1], "acceptor", ("165ASPA", [4203], None)),
        (FEATURES[2], "hydrophobic", ("60GLUA", [4206, 4207, 4216, 4217, 4218, 4205], None)),
        ("ligand_5_Acceptor_hbond", "acceptor", ("ligand", [5], None)),
        ("ligand_3GLY_Acceptor_hbond", "acceptor", ("ligand", [], None)),
        ("UNK_4210_ZN_4_metal", "metal", ("UNK", [4210], "ZN")),
    ],
)
def test_parse_feature_name(name, kind, expected):
    parsed = results.parse_feature_name(name, kind)
    assert (parsed["partner"], parsed["ligandAtoms"], parsed["group"]) == expected


def test_runs_encode_presence():
    assert results._runs([1, 1, 0, 1, 0, 0, 1]) == [0, 2, 3, 1, 6, 1]
    assert results._runs([0, 0]) == []


def test_load_schema_decodes_df_all(results_folder):
    data = results.load_schema(results_folder, "BindingModes_residue")
    assert data["frames"] == [1, 2, 3, 4]
    features = {f["id"]: f for f in data["features"]}
    salt = features[FEATURES[0]]
    assert salt["type"] == "saltbridge_ni"
    assert salt["count"] == 3 and salt["runs"] == [0, 3]
    assert salt["residues"] == [{"resnr": 166, "resname": "ARG", "chain": "A"}]
    assert features[FEATURES[1]]["runs"] == [0, 1]
    assert data["topModes"] is None


def test_frame_interactions_return_geometry(results_folder):
    rows = results.frame_interactions(results_folder, "BindingModes_residue", 1)
    assert len(rows) == 2
    assert rows[0]["ligand"] == [1.0, 2.0, 3.0] and rows[0]["partner"] == [4.0, 6.0, 3.0]
    assert results.frame_interactions(results_folder, "BindingModes_residue", 4) == []


def test_pharmacophore_places_features_like_the_generator(results_folder):
    data = results.pharmacophore(results_folder, "BindingModes_residue")
    assert data["frames"] == 4
    features = {f["id"]: f for f in data["features"]}
    assert features[FEATURES[0]] == {
        "id": FEATURES[0],
        "type": "NI",
        "ligand": [1.0, 2.0, 3.0],
        "partner": None,
        "frames": 3,
    }
    assert features[FEATURES[1]]["type"] == "HBA"
    assert features[FEATURES[1]]["partner"] == [4.0, 6.0, 3.0]
    assert features[FEATURES[2]]["type"] == "H"

    subset = results.pharmacophore(results_folder, "BindingModes_residue", frames=[2])
    assert subset["frames"] == 1
    assert [f["id"] for f in subset["features"]] == [FEATURES[0]]


def test_bridging_waters_take_the_first_water_of_each_frame():
    import pandas as pd

    bridge = "62ARGA_4201_waterbridge"
    df = pd.DataFrame(
        {
            "FRAME": [1, 1, 2, 3, 4],
            "WATER_IDX": ["4414", "4500", "4414.0", "skip", "4472"],
            bridge: [1, 1, 1, 1, 0],
            FEATURES[1]: [0, 0, 0, 0, 1],
        }
    )
    kinds = {bridge: "waterbridge", FEATURES[1]: "acceptor"}
    waters = results._bridging_waters(df, [bridge, FEATURES[1]], kinds)
    assert waters == {bridge: [[1, 4414], [2, 4414]]}
    assert results._bridging_waters(df.drop(columns="WATER_IDX"), [bridge], kinds) == {}


def test_api_pharmacophore(client, results_folder):
    response = client.post(
        "/api/results/pharmacophore",
        json={"root": str(results_folder), "dir": "BindingModes_residue", "frames": [1, 3]},
    )
    assert response.status_code == 200
    assert {f["type"] for f in response.get_json()["features"]} == {"NI", "HBA", "H"}


def test_methods_info_reports_versions_and_plip_cutoffs(client, results_folder):
    info = client.get(
        "/api/results/methods", query_string={"root": str(results_folder)}
    ).get_json()
    assert info["engine"] == "plip"
    assert "MDAnalysis" in info["versions"]
    cutoffs = {c["name"]: c for c in info["cutoffs"]}
    assert cutoffs["HBOND_DIST_MAX"]["unit"] == "Å" and cutoffs["HBOND_DIST_MAX"]["value"] > 0
    assert cutoffs["WATER_BRIDGE_MINDIST"]["relation"] == "≥"


def test_load_summary(results_folder):
    summary = results.load_summary(results_folder)
    assert summary["ligand"] == "UNK" and summary["threshold"] == 30
    assert summary["schemas"] == [{"id": "residue", "dir": "BindingModes_residue"}]
    assert [s["name"] for s in summary["rmsd"]["series"]] == ["backbone", "protein", "resname UNK"]
    assert summary["rmsd"]["series"][2]["values"] == [0.0, 2.0]
    assert summary["log"]["messages"] == [{"level": "warning", "text": "careful"}]


def test_interacting_waters_pickle_must_be_plain(tmp_path):
    plain = tmp_path / "plain.pkl"
    plain.write_bytes(pickle.dumps([5, 3]))
    assert results._read_interacting_waters(plain) == [3, 5]
    unsafe = tmp_path / "unsafe.pkl"
    unsafe.write_bytes(pickle.dumps([Path("x")]))
    assert results._read_interacting_waters(unsafe) == []


def test_ligand_depiction_maps_atoms_to_serials():
    depiction = results.ligand_depiction(DATA_IN, "UNK")
    serials = [a["serial"] for a in depiction["atoms"]]
    assert depiction["svg"].lstrip().startswith("<?xml") or "<svg" in depiction["svg"]
    assert serials and min(serials) >= 4187
    assert all(a["symbol"] != "H" for a in depiction["atoms"])


def test_frame_coordinates_are_float32_xyz():
    data = results.frame_coordinates(
        DATA_IN, "interacting_waters.pdb", "interacting_waters.dcd", 0
    )
    n_atoms = sum(
        1
        for line in open(DATA_IN / "interacting_waters.pdb")
        if line.startswith(("ATOM", "HETATM"))
    )
    assert len(data) == n_atoms * 3 * 4


def test_lignetwork_tags_edges_with_features(results_folder):
    pytest.importorskip("prolif")
    (results_folder / "complex.pdb").write_bytes((DATA_IN / "complex.pdb").read_bytes())
    serials = sorted(a["serial"] for a in results.ligand_depiction(DATA_IN, "UNK")["atoms"])
    df = results_folder / "BindingModes_residue" / "df_all.csv"
    df.write_text(df.read_text().replace("4220,4221", f"{serials[0]},{serials[1]}"))
    feature = FEATURES[0].replace("4220,4221", f"{serials[0]},{serials[1]}")
    html = results.lignetwork_html(
        results_folder, "BindingModes_residue", "UNK", [feature], "/static/vis-network.min.js"
    )
    assert '"oaFeature": "' + feature + '"' in html
    assert "unpkg.com" not in html and "/static/vis-network.min.js" in html


def test_zip_folder_packs_figures_or_everything(results_folder):
    (results_folder / "RMSD" / "RMSD_over_time.png").write_bytes(b"\x89PNG")
    with zipfile.ZipFile(results.zip_folder(results_folder, figures_only=True)) as archive:
        assert archive.namelist() == [f"{results_folder.name}/RMSD/RMSD_over_time.png"]
    with zipfile.ZipFile(results.zip_folder(results_folder, "RMSD")) as archive:
        assert sorted(archive.namelist()) == [
            f"{results_folder.name}/RMSD/RMSD_over_time.csv",
            f"{results_folder.name}/RMSD/RMSD_over_time.png",
        ]
    with pytest.raises(ValueError):
        results.zip_folder(results_folder, "..")


def test_api_zip_downloads_and_refuses_outside_paths(client, results_folder):
    ok = client.get("/api/results/zip", query_string={"root": str(results_folder), "kind": "all"})
    assert ok.status_code == 200 and ok.mimetype == "application/zip"
    escape = client.get(
        "/api/results/zip", query_string={"root": str(results_folder), "path": ".."}
    )
    assert escape.status_code == 403


def test_runner_splits_progress_bars_from_log_lines():
    run = AnalysisRun.__new__(AnalysisRun)
    run.lines, run.times, run.dropped, run.progress = [], [], 0, ""
    run.started = time.time()
    run._lock = threading.Lock()
    rest = run._consume(
        "INFO: \x1b[1mFiles are preprocessed\x1b[0m\n"
        "\rAnalyzing frames:   3%|3   | 3/99 [00:26<10:19,  6.45s/it]C:\\x.py:1: UserWarning: noisy\n"
        "\rAnalyzing frames:   4%|4   | 4/99 [00:30<10:00,  6.00s/it]\r"
        "\rAnalyzing frames:   5%"
    )
    assert run.lines == ["INFO: Files are preprocessed", "C:\\x.py:1: UserWarning: noisy"]
    assert run.progress.startswith("Analyzing frames:   4%")
    assert rest == "Analyzing frames:   5%"
    assert len(run.times) == len(run.lines)


@pytest.fixture
def client():
    app.config["TESTING"] = True
    return app.test_client()


def test_api_options_and_command(client):
    assert client.get("/api/options").get_json()["fields"]
    reply = client.post("/api/command", json={"values": {"ligand_name": "UNK"}, "outputDir": ""})
    body = reply.get_json()
    assert body["command"].startswith("openmmdl analysis") and "-n UNK" in body["command"]
    assert "topology" in body["errors"]


def test_api_rejects_folders_without_results(client, tmp_path):
    reply = client.get("/api/results/summary", query_string={"root": str(tmp_path)})
    assert reply.status_code == 400


def test_api_file_stays_inside_the_results_folder(client, results_folder):
    ok = client.get(
        "/api/results/file", query_string={"root": str(results_folder), "path": "openmmdl.log"}
    )
    assert ok.status_code == 200
    escape = client.get(
        "/api/results/file",
        query_string={"root": str(results_folder / "RMSD"), "path": "../openmmdl.log"},
    )
    assert escape.status_code == 403


def test_api_run_refuses_invalid_requests(client):
    reply = client.post("/api/runs", json={"values": {}, "outputDir": ""})
    assert reply.status_code == 400
    assert "topology" in reply.get_json()["errors"]


def test_intramolecular_hbonds_need_geometry_and_three_bonds():
    import numpy as np

    # O1-H ... C-C-O2: donor and acceptor three bonds apart.
    elements = ["O", "H", "C", "C", "O"]
    chain = np.array([[0, 0, 0], [0.97, 0, 0], [-1.4, 0, 0], [-2.8, 0, 0], [-4.2, 0, 0]], float)
    bonded, hops = results._ligand_graph(elements, chain)
    assert results._hbond_triples(elements, bonded, hops) == [(0, 1, 4)]
    short = np.array([[0, 0, 0], [0.97, 0, 0], [-1.4, 0, 0], [-2.8, 0, 0]], float)
    bonded, hops = results._ligand_graph(["O", "H", "C", "O"], short)
    assert results._hbond_triples(["O", "H", "C", "O"], bonded, hops) == []

    triples = [(0, 1, 2)]
    linear = np.array([[0, 0, 0], [1, 0, 0], [2.8, 0, 0]], float)
    assert results._count_hbonds(triples, linear) == 1
    too_far = np.array([[0, 0, 0], [1, 0, 0], [3.3, 0, 0]], float)
    assert results._count_hbonds(triples, too_far) == 0
    bent = np.array([[0, 0, 0], [1, 0, 0], [1, 1.9, 0]], float)
    assert results._count_hbonds(triples, bent) == 0


def test_dynamics_of_the_test_trajectory():
    pytest.importorskip("mdtraj")
    frames = list(range(0, 51, 5))
    args = (DATA_IN, "interacting_waters.pdb", "interacting_waters.dcd", "UNK", None, frames)
    data = results.dynamics(*args)
    assert data["frames"] == frames
    properties = data["properties"]
    assert set(properties) == {"sasa", "buried", "psa", "rgyr", "hbonds"}
    assert all(len(values) == len(frames) for values in properties.values())
    assert all(0 < b < 100 for b in properties["buried"])
    assert all(p > 0 for p in properties["psa"])
    assert all(r > 1 for r in properties["rgyr"])
    atoms = data["ligand"]
    assert atoms and all(a["element"] != "H" for a in atoms)
    # Fitting on the ligand removes its rigid-body motion, so the summed squared RMSF cannot grow.
    assert sum(a["ligand"] ** 2 for a in atoms) <= sum(a["protein"] ** 2 for a in atoms) + 1e-6
    assert data["residues"] and all(r["rmsf"] >= 0 for r in data["residues"])
    window = results.dynamics(*args, rmsf_frames=[0, 5, 10, 15])
    assert window["properties"] == properties
    assert [a["protein"] for a in window["ligand"]] != [a["protein"] for a in atoms]


def test_api_dynamics(client):
    pytest.importorskip("mdtraj")
    body = {
        "root": str(DATA_IN),
        "pdb": "interacting_waters.pdb",
        "traj": "interacting_waters.dcd",
        "ligand": "UNK",
        "frames": [0, 10, 20],
        "rmsfFrames": [10, 20],
    }
    response = client.post("/api/results/dynamics", json=body)
    assert response.status_code == 200
    assert len(response.get_json()["properties"]["sasa"]) == 3
    assert client.post("/api/results/dynamics", json={**body, "ligand": "XXX"}).status_code == 400
    assert (
        client.post("/api/results/dynamics", json={**body, "rmsfFrames": [7]}).status_code == 400
    )
    assert (
        client.post("/api/results/dynamics", json={**body, "pdb": "../../setup.py"}).status_code
        == 403
    )


def test_dihedrals_of_known_geometry():
    import numpy as np

    p0, p1, p2 = np.array([[1.0, 0, 0]]), np.array([[0.0, 0, 0]]), np.array([[0.0, 1, 0]])
    for angle in (60, 180, -60):
        rad = np.radians(angle)
        p3 = np.array([[np.cos(rad), 1, -np.sin(rad)]])
        assert abs(results._dihedrals(p0, p1, p2, p3)[0] - angle) < 1e-6 or abs(angle) == 180


def test_dynamics_reports_path_and_torsions():
    pytest.importorskip("mdtraj")
    frames = list(range(0, 51, 10))
    data = results.dynamics(
        DATA_IN, "interacting_waters.pdb", "interacting_waters.dcd", "UNK", None, frames
    )
    assert len(data["path"]) == len(frames) and len(data["path"][0]) == 3
    assert isinstance(data["torsions"], list)
    for torsion in data["torsions"]:
        assert len(torsion["atoms"]) == 4 and len(torsion["angles"]) == len(frames)


def test_interaction_distances_follow_the_trajectory(tmp_path):
    import MDAnalysis as mda
    import numpy as np
    import pandas as pd

    pdb, traj = str(DATA_IN / "interacting_waters.pdb"), str(DATA_IN / "interacting_waters.dcd")
    universe = mda.Universe(pdb, traj)
    ligand = universe.select_atoms("resname UNK and not name H*")[0]
    oxygen = universe.select_atoms(f"protein and name O* and around 6 index {ligand.index}")[0]
    residue = oxygen.residue
    carbons = residue.atoms.select_atoms("element C and not name C CA")
    hydrophobic = f"{residue.resid}{residue.resname}A_{ligand.id}_hydrophobic"
    hbond = f"{residue.resid}{residue.resname}A_{ligand.id}_Acceptor_hbond"
    row = {
        "FRAME": 0,
        "RESNR": residue.resid,
        "RESTYPE": residue.resname,
        "RESCHAIN": "nan",
        "LIGCOO": str(tuple(ligand.position)),
        "PROTCOO": str(tuple(oxygen.position)),
        hydrophobic: 1,
        hbond: 1,
    }
    (tmp_path / "BindingModes_residue").mkdir()
    pd.DataFrame([row]).to_csv(tmp_path / "BindingModes_residue" / "df_all.csv", index=False)

    frames = [0, 25, 50]
    data = results.interaction_distances(
        tmp_path, "BindingModes_residue", pdb, traj, [hydrophobic, hbond], frames
    )
    for k, frame in enumerate(frames):
        universe.trajectory[frame]
        closest = np.linalg.norm(carbons.positions - ligand.position, axis=1).min()
        direct = np.linalg.norm(oxygen.position - ligand.position)
        assert abs(data["distances"][hydrophobic]["values"][k] - closest) < 0.01
        assert abs(data["distances"][hbond]["values"][k] - direct) < 0.01
    assert data["distances"][hbond]["cutoff"] > 3


def test_atom_measures_and_streamed_frames():
    import numpy as np

    pdb, traj = "interacting_waters.pdb", "interacting_waters.dcd"
    sets = [[0, 1], [0, 1, 2], [0, 1, 2, 3]]
    data = results.atom_measures(DATA_IN, pdb, traj, sets, [0, 3, 999])
    assert data["frames"] == [0, 3] and len(data["values"]) == 3
    assert all(0 <= a <= 180 for a in data["values"][1])
    assert all(-180 <= a <= 180 for a in data["values"][2])
    atoms = results.stream_atoms(DATA_IN, pdb, traj, "UNK", None)
    n_atoms = sum(1 for line in open(DATA_IN / pdb) if line.startswith(("ATOM", "HETATM")))
    assert 0 < len(atoms) < n_atoms and list(atoms) == sorted(atoms)
    batch = np.frombuffer(results.frame_batch(DATA_IN, pdb, traj, 48, 16, "UNK", None), "<f4")
    assert batch.size == 3 * 3 * len(atoms)  # frames 48-50 of the 51
    full = np.frombuffer(results.frame_coordinates(DATA_IN, pdb, traj, 49), "<f4").reshape(-1, 3)
    assert np.allclose(batch.reshape(3, -1, 3)[1], full[atoms])


def test_api_trajectory_routes(client):
    ref = {"root": str(DATA_IN), "pdb": "interacting_waters.pdb", "traj": "interacting_waters.dcd"}
    measured = client.post(
        "/api/results/measure", json={**ref, "sets": [[0, 1]], "frames": [0, 1]}
    )
    assert measured.status_code == 200 and len(measured.get_json()["values"][0]) == 2
    pose = client.post(
        "/api/results/pose-rmsd", json={**ref, "ligand": "UNK", "frameA": 0, "frameB": 0}
    ).get_json()
    assert pose == {"pocket": 0.0, "shape": 0.0}
    atoms = client.get("/api/results/stream-atoms", query_string={**ref, "ligand": "UNK"})
    assert atoms.status_code == 200
    batch = client.get(
        "/api/results/coords-batch", query_string={**ref, "ligand": "UNK", "start": 0, "count": 2}
    )
    assert len(batch.data) == 2 * 3 * 4 * len(atoms.get_json())


def test_frame_fitted_onto_another_frame():
    import MDAnalysis as mda
    import numpy as np

    pdb, traj = "interacting_waters.pdb", "interacting_waters.dcd"
    fitted = np.frombuffer(results.frame_coordinates(DATA_IN, pdb, traj, 40, fit_to=0), "<f4")
    raw = np.frombuffer(results.frame_coordinates(DATA_IN, pdb, traj, 40), "<f4")
    reference = np.frombuffer(results.frame_coordinates(DATA_IN, pdb, traj, 0), "<f4")
    universe = mda.Universe(str(DATA_IN / pdb))
    backbone = universe.select_atoms("backbone").indices

    def rmsd(a, b):
        a, b = a.reshape(-1, 3)[backbone], b.reshape(-1, 3)[backbone]
        return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))

    assert rmsd(fitted, reference) <= rmsd(raw, reference) + 1e-4
    # A rigid move keeps every distance within the frame.
    assert (
        abs(np.linalg.norm(fitted[:3] - fitted[3:6]) - np.linalg.norm(raw[:3] - raw[3:6])) < 1e-3
    )


def test_measures_of_known_geometry():
    import MDAnalysis as mda
    import numpy as np

    pdb, traj = "interacting_waters.pdb", "interacting_waters.dcd"
    universe = mda.Universe(str(DATA_IN / pdb), str(DATA_IN / traj))
    universe.trajectory[7]
    p = universe.atoms.positions[[10, 11, 12]].astype("f8")
    data = results.atom_measures(DATA_IN, pdb, traj, [[10, 11], [10, 11, 12]], [7])
    assert abs(data["values"][0][0] - np.linalg.norm(p[0] - p[1])) < 0.01
    u, v = p[0] - p[1], p[2] - p[1]
    angle = np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
    assert abs(data["values"][1][0] - angle) < 0.01


def test_pose_rmsd_between_frames():
    pose = results.pose_rmsd(
        DATA_IN, "interacting_waters.pdb", "interacting_waters.dcd", "UNK", None, 0, 40
    )
    # Fitting the ligands onto each other can only lower the RMSD.
    assert 0 < pose["shape"] <= pose["pocket"] + 1e-6
