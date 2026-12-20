import argparse
import concurrent.futures
import hashlib
import json
import math
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
CONTAINER = "fxr_gnina_work"
IMAGE = "gnina/gnina:v1.3.3"
RECEPTOR_SOURCE = ROOT / "experiment" / "gnina_work" / "receptor.pdbqt"
CENTER = (11.313, -14.166, 12.479)
BOX = (20.0, 20.0, 20.0)
WORKERS = 14
EXHAUSTIVENESS = 8
NUM_MODES = 5
MAIN_PREP_SEED = 10000
REINVENT_PREP_SEED = 41000
MAIN_DOCK_SEED = 9000
REINVENT_DOCK_SEED = 5100
MAX_EMBED_ATTEMPTS = 100


def mol_key(mol):
    return Chem.MolToInchiKey(mol) if mol is not None else ""


def cip_map(mol):
    copy = Chem.Mol(mol)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in copy.GetAtoms() if a.HasProp("_CIPCode")}


def stereo_bonds(mol):
    return {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds()
            if b.GetStereo() != Chem.BondStereo.STEREONONE}


def unresolved_stereo(smiles):
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return {"status": "invalid_smiles"}
    inchi = Chem.MolToInchi(mol)
    unresolved_layers = [
        layer for layer in inchi.split("/")
        if layer.startswith(("t", "b")) and "?" in layer
    ]
    potential_centers = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, includeCIP=True
    )
    unassigned_centers = [int(index) for index, code in potential_centers if code == "?"]
    potential_stereo = Chem.FindPotentialStereo(mol, cleanIt=True, flagPossible=True)
    unassigned_potential = [
        {"type": str(info.type), "centered_on": int(info.centeredOn),
         "specified": str(info.specified)}
        for info in potential_stereo
        if str(info.specified).endswith("Unspecified")
    ]
    if unresolved_layers or unassigned_centers or unassigned_potential:
        return {
            "status": "source_stereo_undefined",
            "source_inchikey": mol_key(mol),
            "unresolved_inchi_layers": unresolved_layers,
            "unassigned_potential_cip_atom_indices": unassigned_centers,
            "unassigned_potential_stereo": unassigned_potential,
            "reason": "A single 3D conformer must select a configuration not fixed by the source; exact full InChIKey preservation cannot be asserted.",
        }
    return {"status": "fully_specified", "source_inchikey": mol_key(mol)}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def prepare_stereo_safe(smiles, sdf_path, first_seed):
    source = Chem.MolFromSmiles(str(smiles))
    if source is None:
        return {"status": "invalid_smiles", "error": "RDKit parse failed"}
    source_stereo = unresolved_stereo(smiles)
    if source_stereo["status"] != "fully_specified":
        return source_stereo
    expected_key = mol_key(source)
    expected_cip = cip_map(source)
    expected_bonds = stereo_bonds(source)
    last_error = "ETKDG embedding failed"
    attempts = 0
    embed_modes = [(True, attempt) for attempt in range(MAX_EMBED_ATTEMPTS)]
    embed_modes.extend((False, attempt) for attempt in range(MAX_EMBED_ATTEMPTS))

    for enforce_chirality, attempt in embed_modes:
        attempts += 1
        molecule = Chem.AddHs(Chem.Mol(source))
        params = AllChem.ETKDGv3()
        params.randomSeed = int(first_seed + attempt * 100003 + (0 if enforce_chirality else 50000000))
        params.numThreads = 1
        params.enforceChirality = enforce_chirality
        params.maxIterations = 100
        if AllChem.EmbedMolecule(molecule, params) < 0:
            last_error = "ETKDGv3 embedding failed"
            continue

        coordinate_copy = Chem.Mol(molecule)
        Chem.AssignStereochemistryFrom3D(coordinate_copy, confId=0, replaceExistingTags=True)
        coordinate_cip = cip_map(coordinate_copy)
        coordinate_key = mol_key(coordinate_copy)
        coordinate_cip_ok = all(coordinate_cip.get(i) == value for i, value in expected_cip.items())
        if coordinate_key != expected_key or not coordinate_cip_ok:
            last_error = f"3D coordinates do not match source stereo: key={coordinate_key == expected_key}; CIP={coordinate_cip_ok}"
            continue

        if AllChem.MMFFHasAllMoleculeParams(molecule):
            AllChem.MMFFOptimizeMolecule(molecule, mmffVariant="MMFF94", maxIters=500)
        coordinate_copy = Chem.Mol(molecule)
        Chem.AssignStereochemistryFrom3D(coordinate_copy, confId=0, replaceExistingTags=True)
        coordinate_cip = cip_map(coordinate_copy)
        coordinate_key = mol_key(coordinate_copy)
        if coordinate_key != expected_key or any(
            coordinate_cip.get(i) != value for i, value in expected_cip.items()
        ):
            last_error = "MMFF coordinates changed source stereo"
            continue

        sdf_path.parent.mkdir(parents=True, exist_ok=True)
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(molecule)
        writer.close()
        prepared = next((m for m in Chem.SDMolSupplier(str(sdf_path), removeHs=False) if m), None)
        if prepared is None:
            sdf_path.unlink(missing_ok=True)
            last_error = "written SDF unreadable"
            continue
        prepared_key = mol_key(prepared)
        prepared_cip = cip_map(prepared)
        coordinate_copy = Chem.Mol(prepared)
        Chem.AssignStereochemistryFrom3D(coordinate_copy, confId=0, replaceExistingTags=True)
        coordinate_cip = cip_map(coordinate_copy)
        coordinate_key = mol_key(coordinate_copy)
        key_ok = prepared_key == expected_key
        cip_ok = all(prepared_cip.get(i) == value for i, value in expected_cip.items())
        coordinate_cip_ok = all(coordinate_cip.get(i) == value for i, value in expected_cip.items())
        coordinate_key_ok = coordinate_key == expected_key
        if key_ok and cip_ok and coordinate_cip_ok and coordinate_key_ok:
            return {
                "status": "verified", "source_inchikey": expected_key,
                "prepared_inchikey": prepared_key, "coordinate_inchikey": coordinate_key,
                "source_cip": expected_cip, "prepared_cip": prepared_cip,
                "coordinate_cip": coordinate_cip, "source_stereo_bonds": expected_bonds,
                "prepared_stereo_bonds": stereo_bonds(prepared),
                "coordinate_stereo_bonds": stereo_bonds(coordinate_copy),
                "embed_seed": int(first_seed + attempt * 100003 + (0 if enforce_chirality else 50000000)),
                "enforce_chirality": enforce_chirality, "attempts": attempts,
                "sdf": str(sdf_path.relative_to(OUT)),
            }
        last_error = (f"SDF check failed: key={key_ok}; CIP={cip_ok}; "
                      f"coordinate_key={coordinate_key_ok}; coordinate_CIP={coordinate_cip_ok}")
        sdf_path.unlink(missing_ok=True)

    return {"status": "stereo_preparation_failed", "source_inchikey": expected_key,
            "source_cip": expected_cip, "source_stereo_bonds": expected_bonds,
            "attempts": attempts, "error": last_error}


def restore_pose_with_source_stereo(smiles, raw_pose_path, verified_path):
    source = Chem.MolFromSmiles(str(smiles))
    raw_poses = [m for m in Chem.SDMolSupplier(str(raw_pose_path), removeHs=False) if m]
    if source is None or not raw_poses:
        return {"status": "pose_unreadable", "raw_pose_count": len(raw_poses)}

    expected_key = mol_key(source)
    expected_cip = cip_map(source)
    expected_bonds = stereo_bonds(source)
    source_graph = Chem.Mol(source)
    Chem.RemoveStereochemistry(source_graph)
    restored_poses = []
    mode_results = []
    for mode_index, raw_pose in enumerate(raw_poses, start=1):
        if not raw_pose.GetNumConformers():
            mode_results.append({"mode": mode_index, "status": "pose_has_no_coordinates",
                                 "raw_pose_inchikey": mol_key(raw_pose)})
            continue
        pose_graph = Chem.RemoveHs(Chem.Mol(raw_pose))
        Chem.RemoveStereochemistry(pose_graph)
        if source_graph.GetNumAtoms() != pose_graph.GetNumAtoms():
            mode_results.append({"mode": mode_index, "status": "pose_atom_count_mismatch",
                                 "raw_pose_inchikey": mol_key(raw_pose),
                                 "source_atoms": source_graph.GetNumAtoms(),
                                 "pose_atoms": pose_graph.GetNumAtoms()})
            continue

        mappings = source_graph.GetSubstructMatches(pose_graph, uniquify=False, maxMatches=10000)
        coordinates = pose_graph.GetConformer().GetPositions()
        restored = None
        observed_cip = {}
        for mapping in mappings:
            if len(mapping) != source_graph.GetNumAtoms():
                continue
            conformer = Chem.Conformer(source.GetNumAtoms())
            for pose_index, source_index in enumerate(mapping):
                conformer.SetAtomPosition(source_index, coordinates[pose_index].tolist())
            candidate = Chem.Mol(source)
            candidate.AddConformer(conformer, assignId=True)
            coordinate_copy = Chem.Mol(candidate)
            Chem.AssignStereochemistryFrom3D(coordinate_copy, confId=0, replaceExistingTags=True)
            candidate_cip = cip_map(coordinate_copy)
            candidate_bonds = stereo_bonds(coordinate_copy)
            if (any(candidate_cip.get(i) != value for i, value in expected_cip.items())
                or candidate_bonds != expected_bonds):
                continue
            restored, observed_cip = candidate, candidate_cip
            observed_bonds = candidate_bonds
            break

        if restored is None:
            mode_results.append({"mode": mode_index, "status": "pose_coordinate_stereo_mismatch",
                                 "raw_pose_inchikey": mol_key(raw_pose),
                                 "mappings_tested": len(mappings)})
            continue

        for name in raw_pose.GetPropNames(includePrivate=False, includeComputed=False):
            restored.SetProp(name, raw_pose.GetProp(name))
        restored.SetProp("source_smiles_inchikey", expected_key)
        restored.SetProp("raw_gnina_pose_inchikey", mol_key(raw_pose))
        restored.SetProp("pose_mode_index", str(mode_index))
        restored_poses.append(restored)
        mode_results.append({"mode": mode_index, "status": "coordinates_match_source_stereo",
                             "raw_pose_inchikey": mol_key(raw_pose),
                             "coordinate_cip": observed_cip,
                             "coordinate_stereo_bonds": observed_bonds,
                             "stereo_atom_mappings_tested": len(mappings)})

    if len(restored_poses) != len(raw_poses):
        return {"status": "pose_coordinate_stereo_mismatch", "source_inchikey": expected_key,
                "raw_pose_count": len(raw_poses), "verified_pose_count": len(restored_poses),
                "source_cip": expected_cip, "mode_results": mode_results}

    verified_path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(verified_path))
    for restored in restored_poses:
        writer.write(restored)
    writer.close()
    readbacks = [m for m in Chem.SDMolSupplier(str(verified_path), removeHs=False) if m]
    readback_results = []
    for mode_index, readback in enumerate(readbacks, start=1):
        readback_key = mol_key(readback)
        readback_cip = cip_map(readback)
        readback_bonds = stereo_bonds(readback)
        coordinate_copy = Chem.Mol(readback)
        Chem.AssignStereochemistryFrom3D(coordinate_copy, confId=0, replaceExistingTags=True)
        coordinate_cip = cip_map(coordinate_copy)
        coordinate_bonds = stereo_bonds(coordinate_copy)
        final_ok = (readback_key == expected_key
                    and all(readback_cip.get(i) == value for i, value in expected_cip.items())
                    and readback_bonds == expected_bonds
                    and all(coordinate_cip.get(i) == value for i, value in expected_cip.items())
                    and coordinate_bonds == expected_bonds)
        readback_results.append({"mode": mode_index, "verified_inchikey": readback_key,
                                 "cip": readback_cip, "stereo_bonds": readback_bonds,
                                 "coordinate_cip": coordinate_cip,
                                 "coordinate_stereo_bonds": coordinate_bonds,
                                 "status": "verified" if final_ok else "serialization_mismatch"})
    if len(readbacks) != len(raw_poses) or any(row["status"] != "verified" for row in readback_results):
        verified_path.unlink(missing_ok=True)
        return {"status": "verified_pose_serialization_failed", "source_inchikey": expected_key,
                "raw_pose_count": len(raw_poses), "verified_pose_count": len(readbacks),
                "source_cip": expected_cip, "readback_results": readback_results}
    return {
        "status": "verified", "source_inchikey": expected_key,
        "raw_pose_inchikeys": [mol_key(m) for m in raw_poses],
        "verified_pose_inchikeys": [mol_key(m) for m in readbacks],
        "source_cip": expected_cip, "source_stereo_bonds": expected_bonds,
        "raw_pose_key_matches": [mol_key(m) == expected_key for m in raw_poses],
        "mode_results": mode_results, "readback_results": readback_results,
        "raw_pose_count": len(raw_poses), "verified_pose_count": len(readbacks),
        "verified_pose_sdf": str(verified_path.relative_to(OUT)),
    }


def read_candidates():
    main = pd.read_csv(ROOT / "experiment" / "final_candidates_for_docking.csv")
    old_reinvent = pd.read_csv(ROOT / "experiment" / "reinvent_top_analogs.csv")
    rein_pass = pd.read_csv(ROOT / "experiment" / "reinvent_admet_pass.csv")
    rein = rein_pass.sort_values("pred_pec50", ascending=False).head(30).copy().reset_index(drop=True)
    id_map = old_reinvent.set_index("InChIKey")["candidate_ID"].to_dict()
    rein["candidate_ID"] = rein.InChIKey.map(id_map)
    if len(main) != 200 or main.ID.astype(str).nunique() != 200:
        raise RuntimeError("Expected exactly 200 unique main candidates")
    if len(rein) != 30 or rein.InChIKey.astype(str).nunique() != 30 or rein.candidate_ID.isna().any():
        raise RuntimeError("Expected 30 unique REINVENT top-pEC50 ADMET passers with old-rank IDs")
    return main.reset_index(drop=True), rein


def self_test():
    main, rein = read_candidates()
    main_ids = {"142376", "630508", "CHEMBL1222739", "CHEMBL1828922"}
    rein_ids = {"REINVENT_001", "REINVENT_002", "REINVENT_004", "REINVENT_005",
                "REINVENT_009", "REINVENT_019", "REINVENT_021", "REINVENT_029"}
    cases = []
    for i, row in main.iterrows():
        if str(row.ID) in main_ids:
            cases.append((f"main:{row.ID}", row.canonical_smiles, MAIN_PREP_SEED + i * MAX_EMBED_ATTEMPTS))
    for i, row in rein.iterrows():
        if str(row.candidate_ID) in rein_ids:
            cases.append((f"reinvent:{row.candidate_ID}", row.canonical_smiles,
                          REINVENT_PREP_SEED + i * MAX_EMBED_ATTEMPTS))
    embedding_fallback = main.loc[main.ID.astype(str) == "CHEMBL2229479"].iloc[0]
    main_control = next(
        (row for _, row in main.iterrows() if unresolved_stereo(row.canonical_smiles)["status"] == "fully_specified"),
        None,
    )
    rein_control = next(
        (row for _, row in rein.iterrows() if unresolved_stereo(row.canonical_smiles)["status"] == "fully_specified"),
        None,
    )
    if main_control is None or rein_control is None:
        raise RuntimeError("Could not find fully specified control ligands for the self-test")
    cases.extend([
        ("main_etkdg_fallback:CHEMBL2229479", embedding_fallback.canonical_smiles,
         MAIN_PREP_SEED + 900_000_007),
        (f"main_control:{main_control.ID}", main_control.canonical_smiles, MAIN_PREP_SEED + 700_000_001),
        (f"reinvent_control:{rein_control.candidate_ID}", rein_control.canonical_smiles, REINVENT_PREP_SEED + 700_000_003),
    ])
    if len(cases) != 15:
        raise RuntimeError(f"Expected 12 known-stereo cases plus fallback and 2 controls, got {len(cases)}")
    temp = OUT / ".self_test"
    outcomes = []
    for label, smiles, seed in cases:
        result = prepare_stereo_safe(smiles, temp / f"{label.replace(':', '_')}.sdf", seed)
        outcomes.append({"case": label, **result})
    shutil.rmtree(temp, ignore_errors=True)
    unexpected = [row for row in outcomes
                  if row["status"] not in {"verified", "source_stereo_undefined"}]
    print(json.dumps({"tested": len(outcomes),
                      "verified": sum(row["status"] == "verified" for row in outcomes),
                      "source_stereo_undefined": sum(row["status"] == "source_stereo_undefined" for row in outcomes),
                      "unexpected_failures": unexpected, "outcomes": outcomes}, indent=2))
    return 1 if unexpected else 0


def write_stereo_preflight():
    main, rein = read_candidates()
    records = []
    for group, frame, id_column in (("main", main, "ID"), ("reinvent", rein, "candidate_ID")):
        for _, row in frame.iterrows():
            check = unresolved_stereo(row.canonical_smiles)
            records.append({
                "set": group,
                "candidate_ID": str(row[id_column]),
                "InChIKey": str(row.get("InChIKey", "")),
                "source_smiles": str(row.canonical_smiles),
                "strict_exact_key_eligible": check["status"] == "fully_specified",
                "source_stereo_status": check["status"],
                "unresolved_inchi_layers": json.dumps(check.get("unresolved_inchi_layers", [])),
                "unassigned_potential_cip_atom_indices": json.dumps(
                    check.get("unassigned_potential_cip_atom_indices", [])
                ),
                "unassigned_potential_stereo": json.dumps(
                    check.get("unassigned_potential_stereo", [])
                ),
                "reason": check.get("reason", ""),
            })
    output = OUT / "preflight_stereo_audit_strict_v2.csv"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite preflight report: {output}")
    frame = pd.DataFrame(records)
    frame.to_csv(output, index=False, encoding="utf-8-sig")
    counts = frame.groupby(["set", "strict_exact_key_eligible"]).size().to_dict()
    print(json.dumps({"report": str(output), "total": len(frame),
                      "eligible": int(frame.strict_exact_key_eligible.sum()),
                      "blocked": int((~frame.strict_exact_key_eligible).sum()),
                      "counts_by_set_and_eligibility": {str(key): int(value) for key, value in counts.items()}},
                     indent=2))
    return 0


def prepare_set(frame, set_name, id_column, run_dir, seed_base):
    ligand_dir = run_dir / "ligands" / set_name
    ligand_dir.mkdir(parents=True, exist_ok=True)
    prepared = []
    checks = []
    for index, row in frame.reset_index(drop=True).iterrows():
        label = f"{set_name}_{index:03d}"
        sdf_path = ligand_dir / f"{label}.sdf"
        check = prepare_stereo_safe(
            row.canonical_smiles, sdf_path,
            seed_base + index * MAX_EMBED_ATTEMPTS,
        )
        record = {
            "set": set_name,
            "input_index": index,
            "candidate_ID": str(row[id_column]),
            "InChIKey": str(row.get("InChIKey", "")),
            "canonical_smiles": str(row.canonical_smiles),
            **check,
        }
        checks.append(record)
        if check["status"] == "verified":
            prepared.append({"index": index, "label": label, "row": row,
                             "ligand": sdf_path, "qc": record})
    return prepared, checks


def run_logged(command, base, timeout=3600):
    base.parent.mkdir(parents=True, exist_ok=True)
    base.with_suffix(".command.json").write_text(json.dumps(command, indent=2), encoding="utf-8")
    base.with_suffix(".command.txt").write_text(subprocess.list2cmdline(command) + "\n", encoding="utf-8")
    started = time.time()
    result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8",
                            errors="replace", timeout=timeout)
    base.with_suffix(".stdout.txt").write_text(result.stdout, encoding="utf-8")
    base.with_suffix(".stderr.txt").write_text(result.stderr, encoding="utf-8")
    return result, time.time() - started


def check_docker(run_dir, log_dir):
    inspect = subprocess.run(["docker", "inspect", CONTAINER], capture_output=True,
                             text=True, encoding="utf-8", errors="replace")
    if inspect.returncode:
        raise RuntimeError(f"Docker inspect failed: {inspect.stderr.strip()}")
    info = json.loads(inspect.stdout)[0]
    mount = next((m for m in info.get("Mounts", []) if m.get("Destination") == "/work"), None)
    if mount is None or Path(mount["Source"]).resolve() != ROOT.resolve():
        raise RuntimeError("Existing GNINA container does not map this project root to /work")
    if not info.get("State", {}).get("Running", False):
        started, _ = run_logged(["docker", "start", CONTAINER], log_dir / "docker_start")
        if started.returncode:
            raise RuntimeError(f"Docker start failed: {started.stderr.strip()}")
    version, _ = run_logged(["docker", "exec", CONTAINER, "gnina", "--version"], log_dir / "gnina_version")
    if version.returncode or "1.3.3" not in version.stdout + version.stderr:
        raise RuntimeError("GNINA v1.3.3 was not verified inside the existing container")
    receptor_path = str(Path("/work") / run_dir.relative_to(ROOT) / "receptor.pdbqt").replace("\\", "/")
    visible, _ = run_logged(["docker", "exec", CONTAINER, "test", "-s", receptor_path], log_dir / "receptor_mount_check")
    if visible.returncode:
        raise RuntimeError("Copied receptor is not visible inside the container")
    return {"container": CONTAINER, "image": IMAGE, "version": (version.stdout + version.stderr).strip(),
            "mount_source": mount["Source"], "mount_destination": mount["Destination"]}


def dock_one(item, set_name, receptor_container, run_dir, log_dir):
    index = item["index"]
    raw_pose = run_dir / "poses_raw" / set_name / f"{item['label']}.sdf"
    verified_pose = run_dir / "poses_verified" / set_name / f"{item['label']}.sdf"
    raw_pose.parent.mkdir(parents=True, exist_ok=True)
    verified_pose.parent.mkdir(parents=True, exist_ok=True)
    ligand_container = str(Path("/work") / item["ligand"].relative_to(ROOT)).replace("\\", "/")
    pose_container = str(Path("/work") / raw_pose.relative_to(ROOT)).replace("\\", "/")
    seed_base = MAIN_DOCK_SEED if set_name == "main" else REINVENT_DOCK_SEED
    candidate_id = str(item["row"].get("ID", item["row"].get("candidate_ID", "")))
    command = ["docker", "exec", CONTAINER, "gnina", "-r", receptor_container,
               "-l", ligand_container, "-o", pose_container,
               "--center_x", str(CENTER[0]), "--center_y", str(CENTER[1]), "--center_z", str(CENTER[2]),
               "--size_x", str(BOX[0]), "--size_y", str(BOX[1]), "--size_z", str(BOX[2]),
               "--cpu", "1", "--seed", str(seed_base + index),
               "--exhaustiveness", "8", "--num_modes", str(NUM_MODES),
               "--cnn_scoring", "rescore", "--no_gpu"]
    try:
        execution, elapsed = run_logged(command, log_dir / set_name / item["label"])
    except Exception as error:
        return {"index": index, "status": "execution_error", "error": repr(error),
                "candidate_ID": candidate_id, "InChIKey": str(item["row"].get("InChIKey", "")),
                "command": command}
    if execution.returncode:
        return {"index": index, "status": "gnina_failed", "error": execution.stderr[-4000:],
                "candidate_ID": candidate_id, "InChIKey": str(item["row"].get("InChIKey", "")),
                "command": command, "elapsed_seconds": elapsed}
    raw_mol = next((m for m in Chem.SDMolSupplier(str(raw_pose), removeHs=False) if m), None)
    if raw_mol is None:
        return {"index": index, "status": "pose_missing_or_unreadable", "candidate_ID": candidate_id,
                "InChIKey": str(item["row"].get("InChIKey", "")), "command": command,
                "elapsed_seconds": elapsed}
    pose_qc = restore_pose_with_source_stereo(item["row"].canonical_smiles, raw_pose, verified_pose)
    properties = {key: raw_mol.GetProp(key) for key in raw_mol.GetPropNames()}
    def numeric(*keys):
        for key in keys:
            try:
                return float(properties[key])
            except (KeyError, TypeError, ValueError):
                continue
        return math.nan
    return {"index": index, "status": "ok" if pose_qc["status"] == "verified" else pose_qc["status"],
            "candidate_ID": candidate_id, "InChIKey": str(item["row"].get("InChIKey", "")),
            "canonical_smiles": str(item["row"].canonical_smiles),
            "vina_affinity_kcal_mol": numeric("minimizedAffinity", "affinity"),
            "cnnscore": numeric("CNNscore"), "cnnaffinity_kcal_mol": numeric("CNNaffinity"),
            "dock_seed": seed_base + index, "exhaustiveness": EXHAUSTIVENESS,
            "num_modes": NUM_MODES, "elapsed_seconds": elapsed,
            "raw_pose_sdf": str(raw_pose.relative_to(OUT)),
            "verified_pose_sdf": pose_qc.get("verified_pose_sdf", ""),
            "pose_stereo": pose_qc, "command": command, "gnina_properties": properties}


def percentile(values, value, higher=True):
    values = np.asarray(values, dtype=float)
    return float(np.mean(values <= value) if higher else np.mean(values >= value))


def rank_results(results, frame, set_name):
    by_index = {int(row["index"]): row for row in results}
    valid = [row for row in results if row.get("status") == "ok"]
    if not valid:
        return pd.DataFrame()
    activity_column = "pred_pec50" if "pred_pec50" in frame.columns else "predicted_pEC50"
    if activity_column not in frame.columns:
        raise KeyError(f"No activity prediction column in {set_name} frame")
    activity_values = [float(frame.iloc[int(result["index"])][activity_column]) for result in valid]
    dili_values = [float(frame.iloc[int(result["index"])]["DILI"]) for result in valid]
    affinity_values = [float(row["vina_affinity_kcal_mol"]) for row in valid]
    assembled = []
    for index, row in frame.iterrows():
        result = by_index.get(index, {"status": "not_docked"})
        output = row.to_dict()
        output["redocking_status"] = result.get("status", "not_docked")
        output["redocking_vina_affinity_kcal_mol"] = result.get("vina_affinity_kcal_mol", math.nan)
        output["redocking_cnnscore"] = result.get("cnnscore", math.nan)
        output["redocking_cnnaffinity_kcal_mol"] = result.get("cnnaffinity_kcal_mol", math.nan)
        output["redocking_composite_score"] = math.nan
        output["redocking_pose_stereo_status"] = result.get("pose_stereo", {}).get("status", "not_verified")
        output["redocking_verified_pose_sdf"] = result.get("verified_pose_sdf", "")
        if result.get("status") == "ok":
            activity = float(row[activity_column])
            output["redocking_composite_score"] = (
                0.40 * percentile(activity_values, activity, True)
                + 0.20 * percentile(dili_values, float(row.DILI), False)
                + 0.40 * percentile(affinity_values, float(result["vina_affinity_kcal_mol"]), False)
            )
        assembled.append(output)
    id_column = "candidate_ID" if set_name == "reinvent" else "ID"
    ranked = pd.DataFrame(assembled).sort_values(
        ["redocking_composite_score", id_column], ascending=[False, True],
        na_position="last", kind="stable"
    ).reset_index(drop=True)
    ranks = []
    current = 0
    for value in ranked.redocking_composite_score:
        if pd.notna(value):
            current += 1
            ranks.append(current)
        else:
            ranks.append(pd.NA)
    ranked["redocking_rank"] = ranks
    return ranked


def markdown_top(frame, id_column):
    display = frame
    if "pred_pec50" not in display.columns and "predicted_pEC50" in display.columns:
        display = display.rename(columns={"predicted_pEC50": "pred_pec50"})
    columns = [id_column, "redocking_rank", "pred_pec50", "DILI",
               "redocking_vina_affinity_kcal_mol", "redocking_composite_score"]
    subset = display.loc[display.redocking_status == "ok", columns].head(10)
    lines = ["| " + " | ".join(columns) + " |", "| " + " | ".join(["---"] * len(columns)) + " |"]
    for _, row in subset.iterrows():
        cells = [f"{v:.4f}" if isinstance(v, (float, np.floating)) else str(v) for v in row]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) if len(subset) else "No stereo-verified docked rows."


def write_summary(run_dir, report, main_rank, rein_rank, prep_df, excluded_df):
    counts_main = [3_708_102, 3_412_256, 3_408_925, 3_208_524, 2_517_346,
                   1_041_623, 166_202, 10_458, 289, 200]
    counts_reinvent = [1_200, 1_193, 842, 382, 200, 68, 30]
    info = json.loads((ROOT / "experiment" / "activity_model_info.json").read_text(encoding="utf-8"))
    metrics = pd.read_csv(ROOT / "experiment" / "activity_model_comparison_full.csv")
    regression = ["| Model | MAE | RMSE | R2 |", "| --- | ---: | ---: | ---: |"]
    for _, row in metrics.iterrows():
        regression.append(f"| {row.model} | {row.MAE:.4f} | {row.RMSE:.4f} | {row.R2:.4f} |")
    prep_pass = int((prep_df.status == "verified").sum())
    stereo_errors = report["stereo_failures"]
    def excluded_list(group):
        rows = excluded_df[excluded_df["set"] == group]
        rendered = []
        for _, row in rows.iterrows():
            why = []
            layers = json.loads(row["unresolved_inchi_layers"] or "[]")
            centers = json.loads(row["unassigned_potential_cip_atom_indices"] or "[]")
            potential = json.loads(row["unassigned_potential_stereo"] or "[]")
            if layers:
                why.append("InChI unresolved stereo layer")
            if centers:
                why.append("unassigned potential CIP atom(s) " + ",".join(map(str, centers)))
            if potential:
                why.append("unspecified potential stereo: " + ",".join(
                    f"{item['type']}@{item['centered_on']}" for item in potential
                ))
            rendered.append(f"{row['candidate_ID']} ({'; '.join(why)})")
        return "; ".join(rendered) if rendered else "None"

    content = [
        "# Verified NR1H4 Virtual-Screening Summary", "",
        f"Run `{report['run_id']}`: GNINA v1.3.3, CPU, exhaustiveness 8, 5 poses, CNN rescore; no pose cache was read.", "",
        "## Funnel Counts", "",
        "Main branch: " + " → ".join(f"{n:,}" for n in counts_main) + ".",
        "QSAR-to-ADMET selection: predicted-pEC50 top 10,000 + acyclic quota 500 - 42 overlaps = 10,458. The 200 docking set is the top priority-score subset of 289 ADMET passers (34 cyclic, 166 acyclic).",
        "",
        "REINVENT separate parent-analog branch: " + " → ".join(f"{n:,}" for n in counts_reinvent) + ".",
        "Counts represent generated, valid, unique, novel/quality-filtered, activity-ranked, ADMET-passing, and docked structures, respectively.", "",
        "## QSAR Evaluation", "",
        f"Scaffold split: train {info['train_n']:,}; test {info['test_n']:,}; held-out scaffolds {info['test_scaffolds']:,}; scaffold overlap {info['test_scaffold_overlap']}. JN3 is only the co-crystal redocking control (historical RMSD 1.58 Å); it is in the QSAR training set and is not an independent QSAR validation compound.",
        "Regression metrics are used for model comparison. F1 is omitted because classification thresholds/heads differ across model rows.", "", *regression, "",
        "## ADMET-AI", "",
        "The 104 output columns are 52 predicted physicochemical/ADMET properties plus 52 DrugBank-approved-drug percentile columns. Seven raw prediction columns were used sequentially: DILI <0.50; hERG <0.50; AMES <0.50; ClinTox <0.50; HIA_Hou ≥0.70; Bioavailability_Ma ≥0.35; CYP3A4_Veith <0.70. These are project screening cutoffs, not clinical safety limits.", "",
        "## Stereo Exclusion QC", "",
        f"Of the selected main 200, {report['counts']['main_excluded_stereo']} were excluded and {report['counts']['main_eligible']} were eligible. Of the REINVENT 30, {report['counts']['reinvent_excluded_stereo']} were excluded and {report['counts']['reinvent_eligible']} were eligible. Exclusion covers unresolved InChI layers and RDKit unspecified potential stereo elements; exact full InChIKey preservation cannot be guaranteed for a single stereospecified 3D conformer.",
        "",
        f"Main excluded IDs and QC reasons: {excluded_list('main')}",
        "",
        f"REINVENT excluded IDs and QC reasons: {excluded_list('reinvent')}",
        "",
        "## New GNINA ex8 Results", "",
        f"Stereo-safe prepared ligands: {prep_pass}/{report['counts']['main_eligible'] + report['counts']['reinvent_eligible']}. GNINA completed main {report['counts']['main_docked_and_pose_verified']}/{report['counts']['main_eligible']} and REINVENT {report['counts']['reinvent_docked_and_pose_verified']}/{report['counts']['reinvent_eligible']}. Pose identity/stereo failures: {len(stereo_errors)}. Every emitted mode in each successful SDF was coordinate-checked and the verified SDF was checked again for the source full InChIKey. Only fully verified candidates receive a new rank; see `pose_stereo_validation.csv` and per-ligand logs.",
        "Composite score is within-set: 0.40 × predicted-pEC50 percentile + 0.20 × inverse DILI percentile + 0.40 × inverse GNINA minimized-affinity percentile. It is a heuristic rank, not a probability, free energy, or agonist efficacy.", "",
        "### New Main-Branch Top 10", "", markdown_top(main_rank, "ID"), "",
        "### New REINVENT-Branch Top 10", "", markdown_top(rein_rank, "candidate_ID"), "",
        "Compare old/new ranks in `ranking_comparison_main.csv` and `ranking_comparison_reinvent.csv`. Raw poses and source-stereo-verified coordinate-mapped poses are kept separately in `poses_raw/` and `poses_verified/`.", "",
    ]
    (run_dir / "verified_report_summary.md").write_text("\n".join(content), encoding="utf-8")


def finalize_existing_run(run_id):
    run_dir = OUT / "runs" / run_id
    log_dir = OUT / "logs" / run_id
    if not run_dir.is_dir() or not log_dir.is_dir():
        raise FileNotFoundError(f"Run files are incomplete for run ID {run_id}")
    manifest_path = run_dir / "run_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing run manifest for {run_id}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("gnina", {}).get("exhaustiveness") != 8:
        raise RuntimeError("Run manifest does not prove exhaustiveness=8")
    if (OUT / "verified_report_summary.md").exists():
        raise FileExistsError(f"Refusing to overwrite {OUT / 'verified_report_summary.md'}")

    frames = {
        "main": pd.read_csv(run_dir / "inputs" / "main_candidates_stereo_verified.csv"),
        "reinvent": pd.read_csv(run_dir / "inputs" / "reinvent_candidates_stereo_verified.csv"),
    }
    original = {
        "main": pd.read_csv(run_dir / "inputs" / "main_candidates_original_200.csv"),
        "reinvent": pd.read_csv(run_dir / "inputs" / "reinvent_candidates_original_30.csv"),
    }
    prep = pd.read_csv(run_dir / "ligand_stereo_preparation_qc.csv")
    excluded = pd.read_csv(run_dir / "excluded_stereo_candidates.csv")
    all_results = {"main": [], "reinvent": []}
    final_pose_root = run_dir / "poses_verified_finalized"

    for group, frame in frames.items():
        for index, row in frame.reset_index(drop=True).iterrows():
            label = f"{group}_{index:03d}"
            ligand = run_dir / "ligands" / group / f"{label}.sdf"
            raw_pose = run_dir / "poses_raw" / group / f"{label}.sdf"
            log_base = log_dir / group / label
            command_file = log_base.with_suffix(".command.json")
            stdout_file = log_base.with_suffix(".stdout.txt")
            stderr_file = log_base.with_suffix(".stderr.txt")
            required_files = [ligand, raw_pose, command_file, stdout_file, stderr_file]
            missing = [str(path.relative_to(OUT)) for path in required_files if not path.is_file()]
            if missing:
                all_results[group].append({"index": index, "status": "missing_fresh_run_artifact",
                                           "candidate_ID": str(row.get("ID", row.get("candidate_ID", ""))),
                                           "InChIKey": str(row.get("InChIKey", "")), "missing": missing})
                continue
            command = json.loads(command_file.read_text(encoding="utf-8"))
            try:
                exhaustiveness_index = command.index("--exhaustiveness")
                actual_exhaustiveness = command[exhaustiveness_index + 1]
            except (ValueError, IndexError):
                actual_exhaustiveness = None
            if actual_exhaustiveness != "8":
                raise RuntimeError(f"Recorded GNINA command is not exhaustiveness=8: {command_file}")

            raw_poses = [m for m in Chem.SDMolSupplier(str(raw_pose), removeHs=False) if m]
            if not raw_poses:
                all_results[group].append({"index": index, "status": "pose_missing_or_unreadable",
                                           "candidate_ID": str(row.get("ID", row.get("candidate_ID", ""))),
                                           "InChIKey": str(row.get("InChIKey", "")), "command": command})
                continue
            verified_pose = final_pose_root / group / f"{label}.sdf"
            pose_qc = restore_pose_with_source_stereo(row.canonical_smiles, raw_pose, verified_pose)
            properties = {key: raw_poses[0].GetProp(key) for key in raw_poses[0].GetPropNames()}
            def numeric(*keys):
                for key in keys:
                    try:
                        return float(properties[key])
                    except (KeyError, TypeError, ValueError):
                        continue
                return math.nan
            all_results[group].append({
                "index": index,
                "status": "ok" if pose_qc["status"] == "verified" else pose_qc["status"],
                "candidate_ID": str(row.get("ID", row.get("candidate_ID", ""))),
                "InChIKey": str(row.get("InChIKey", "")),
                "canonical_smiles": str(row.canonical_smiles),
                "vina_affinity_kcal_mol": numeric("minimizedAffinity", "affinity"),
                "cnnscore": numeric("CNNscore"),
                "cnnaffinity_kcal_mol": numeric("CNNaffinity"),
                "dock_seed": command[command.index("--seed") + 1],
                "exhaustiveness": 8,
                "num_modes": len(raw_poses),
                "raw_pose_count": len(raw_poses),
                "elapsed_seconds": math.nan,
                "raw_pose_sdf": str(raw_pose.relative_to(OUT)),
                "verified_pose_sdf": pose_qc.get("verified_pose_sdf", ""),
                "pose_stereo": pose_qc,
                "command": command,
                "gnina_properties": properties,
                "log_files": {
                    "command": str(command_file.relative_to(OUT)),
                    "stdout": str(stdout_file.relative_to(OUT)),
                    "stderr": str(stderr_file.relative_to(OUT)),
                },
            })

    for group in all_results:
        (run_dir / f"docking_execution_{group}.json").write_text(
            json.dumps(all_results[group], indent=2), encoding="utf-8"
        )
    ranked_main = rank_results(all_results["main"], frames["main"], "main")
    ranked_rein = rank_results(all_results["reinvent"], frames["reinvent"], "reinvent")
    ranked_main.to_csv(run_dir / "ranking_main_ex8.csv", index=False, encoding="utf-8-sig")
    ranked_rein.to_csv(run_dir / "ranking_reinvent_ex8.csv", index=False, encoding="utf-8-sig")

    old_main = pd.read_csv(ROOT / "experiment" / "docking_results_200.csv")
    old_rein = pd.read_csv(ROOT / "experiment" / "reinvent_top_analogs.csv")
    main_comparison = old_main[["ID", "final_rank", "final_score", "vina_affinity_kcal_mol"]].merge(
        ranked_main[["ID", "redocking_rank", "redocking_composite_score", "redocking_vina_affinity_kcal_mol", "redocking_status"]],
        on="ID", how="outer", validate="one_to_one"
    ).rename(columns={"final_rank": "old_rank", "final_score": "old_composite_score",
                      "vina_affinity_kcal_mol": "old_vina_affinity_kcal_mol"})
    main_comparison.to_csv(run_dir / "ranking_comparison_main.csv", index=False, encoding="utf-8-sig")
    rein_comparison = old_rein[["InChIKey", "candidate_ID", "final_rank", "final_score", "vina_affinity_kcal_mol"]].merge(
        ranked_rein[["InChIKey", "candidate_ID", "redocking_rank", "redocking_composite_score", "redocking_vina_affinity_kcal_mol", "redocking_status"]],
        on="InChIKey", how="outer", suffixes=("_old", "_new"), validate="one_to_one"
    ).rename(columns={"final_rank": "old_rank", "final_score": "old_composite_score",
                      "vina_affinity_kcal_mol": "old_vina_affinity_kcal_mol"})
    rein_comparison.to_csv(run_dir / "ranking_comparison_reinvent.csv", index=False, encoding="utf-8-sig")

    validation = []
    for group, records in all_results.items():
        for row in records:
            stereo = row.get("pose_stereo", {})
            validation.append({"set": group, "candidate_ID": row.get("candidate_ID"),
                               "InChIKey": row.get("InChIKey"), "gnina_status": row.get("status"),
                               "source_inchikey": stereo.get("source_inchikey", ""),
                               "raw_pose_count": stereo.get("raw_pose_count", row.get("raw_pose_count", 0)),
                               "verified_pose_count": stereo.get("verified_pose_count", 0),
                               "raw_pose_inchikeys": json.dumps(stereo.get("raw_pose_inchikeys", [])),
                               "verified_pose_inchikeys": json.dumps(stereo.get("verified_pose_inchikeys", [])),
                               "pose_stereo_status": stereo.get("status", "not_checked"),
                               "per_mode_coordinate_checks": json.dumps(stereo.get("mode_results", [])),
                               "per_mode_sdf_readback_checks": json.dumps(stereo.get("readback_results", [])),
                               "verified_pose_sdf": stereo.get("verified_pose_sdf", "")})
    validation_df = pd.DataFrame(validation)
    validation_df.to_csv(run_dir / "pose_stereo_validation.csv", index=False, encoding="utf-8-sig")
    failures = validation_df.loc[validation_df.pose_stereo_status != "verified",
                                 ["set", "candidate_ID", "InChIKey", "pose_stereo_status"]].to_dict("records")
    report = {
        "run_id": run_id,
        "status": "finalized_from_fresh_ex8_outputs_without_redocking",
        "runtime": manifest.get("runtime", {}),
        "settings": manifest["gnina"],
        "counts": {
            "main_input_original": len(original["main"]),
            "main_excluded_stereo": len(excluded[excluded["set"] == "main"]),
            "main_eligible": len(frames["main"]),
            "main_prepared": int((prep[prep["set"] == "main"].status == "verified").sum()),
            "main_docked_and_pose_verified": sum(row.get("status") == "ok" for row in all_results["main"]),
            "reinvent_input_original": len(original["reinvent"]),
            "reinvent_excluded_stereo": len(excluded[excluded["set"] == "reinvent"]),
            "reinvent_eligible": len(frames["reinvent"]),
            "reinvent_prepared": int((prep[prep["set"] == "reinvent"].status == "verified").sum()),
            "reinvent_docked_and_pose_verified": sum(row.get("status") == "ok" for row in all_results["reinvent"]),
        },
        "stereo_failures": failures,
        "run_dir": str(run_dir.relative_to(ROOT)),
        "logs_dir": str(log_dir.relative_to(ROOT)),
    }
    (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    write_summary(run_dir, report, ranked_main, ranked_rein, prep, excluded)
    shutil.copy2(run_dir / "verified_report_summary.md", OUT / "verified_report_summary.md")
    print(json.dumps(report, indent=2), flush=True)
    return 0 if not failures else 2


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true", help="Test the 12 known stereo problem cases only")
    parser.add_argument("--prepare-only", action="store_true", help="Prepare all 230 ligands; do not dock")
    parser.add_argument("--preflight-only", action="store_true", help="Audit source stereo completeness; do not generate ligands or dock")
    parser.add_argument("--finalize-run", help="Finalize an already completed fresh GNINA run without issuing new GNINA commands")
    args = parser.parse_args()
    if args.self_test:
        return self_test()
    if args.preflight_only:
        return write_stereo_preflight()
    if args.finalize_run:
        return finalize_existing_run(args.finalize_run)
    summary_path = OUT / "verified_report_summary.md"
    if summary_path.exists():
        raise FileExistsError(f"Refusing to overwrite {summary_path}")

    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    run_dir, log_dir = OUT / "runs" / run_id, OUT / "logs" / run_id
    if run_dir.exists() or log_dir.exists():
        raise FileExistsError(f"Refusing to reuse run ID {run_id}")
    run_dir.mkdir(parents=True)
    log_dir.mkdir(parents=True)
    (run_dir / "inputs").mkdir()
    main_all, rein_all = read_candidates()
    main_src = ROOT / "experiment" / "final_candidates_for_docking.csv"
    rein_src = ROOT / "experiment" / "reinvent_admet_pass.csv"
    preflight_rows = []
    for group, frame, id_column in (("main", main_all, "ID"), ("reinvent", rein_all, "candidate_ID")):
        for _, row in frame.iterrows():
            check = unresolved_stereo(row.canonical_smiles)
            preflight_rows.append({"set": group, "candidate_ID": str(row[id_column]),
                                   "InChIKey": str(row.get("InChIKey", "")),
                                   "source_stereo_status": check["status"],
                                   "strict_exact_key_eligible": check["status"] == "fully_specified",
                                   "unresolved_inchi_layers": json.dumps(check.get("unresolved_inchi_layers", [])),
                                   "unassigned_potential_cip_atom_indices": json.dumps(check.get("unassigned_potential_cip_atom_indices", [])),
                                   "unassigned_potential_stereo": json.dumps(check.get("unassigned_potential_stereo", [])),
                                   "reason": check.get("reason", "")})
    preflight_df = pd.DataFrame(preflight_rows)
    preflight_path = run_dir / "source_stereo_preflight.csv"
    preflight_df.to_csv(preflight_path, index=False, encoding="utf-8-sig")
    main_ok_ids = set(preflight_df.loc[(preflight_df["set"] == "main") & preflight_df.strict_exact_key_eligible, "candidate_ID"])
    rein_ok_ids = set(preflight_df.loc[(preflight_df["set"] == "reinvent") & preflight_df.strict_exact_key_eligible, "candidate_ID"])
    excluded_df = preflight_df.loc[~preflight_df.strict_exact_key_eligible].copy()
    excluded_df.to_csv(run_dir / "excluded_stereo_candidates.csv", index=False, encoding="utf-8-sig")
    main_df = main_all.loc[main_all.ID.astype(str).isin(main_ok_ids)].reset_index(drop=True)
    rein_df = rein_all.loc[rein_all.candidate_ID.astype(str).isin(rein_ok_ids)].reset_index(drop=True)
    main_all.to_csv(run_dir / "inputs" / "main_candidates_original_200.csv", index=False)
    rein_all.to_csv(run_dir / "inputs" / "reinvent_candidates_original_30.csv", index=False)
    main_df.to_csv(run_dir / "inputs" / "main_candidates_stereo_verified.csv", index=False)
    rein_df.to_csv(run_dir / "inputs" / "reinvent_candidates_stereo_verified.csv", index=False)
    if not RECEPTOR_SOURCE.is_file():
        raise FileNotFoundError(f"Existing receptor not found: {RECEPTOR_SOURCE}")
    receptor_copy = run_dir / "receptor.pdbqt"
    shutil.copy2(RECEPTOR_SOURCE, receptor_copy)

    main_items, main_qc = prepare_set(main_df, "main", "ID", run_dir, MAIN_PREP_SEED)
    rein_items, rein_qc = prepare_set(rein_df, "reinvent", "candidate_ID", run_dir, REINVENT_PREP_SEED)
    prep_df = pd.DataFrame(main_qc + rein_qc)
    prep_df.to_csv(run_dir / "ligand_stereo_preparation_qc.csv", index=False, encoding="utf-8-sig")
    prep_failed = prep_df[prep_df.status != "verified"]
    if len(main_items) != len(main_df) or len(rein_items) != len(rein_df) or not prep_failed.empty:
        raise RuntimeError(f"Stereo preparation gate failed: main {len(main_items)}/{len(main_df)}; REINVENT {len(rein_items)}/{len(rein_df)}")

    manifest = {
        "run_id": run_id, "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_files": {
            "main_candidates": {"path": str(main_src), "sha256": sha256(main_src)},
            "reinvent_candidates": {"path": str(rein_src), "sha256": sha256(rein_src)},
            "original_receptor": {"path": str(RECEPTOR_SOURCE), "sha256": sha256(RECEPTOR_SOURCE)},
            "copied_receptor": {"path": str(receptor_copy.relative_to(ROOT)), "sha256": sha256(receptor_copy)},
        },
        "rdkit_version": rdBase.rdkitVersion,
        "counts": {"main_selected_original": len(main_all), "main_strict_eligible": len(main_df),
               "main_excluded_unresolved_stereo": len(main_all) - len(main_df),
               "reinvent_selected_original": len(rein_all), "reinvent_strict_eligible": len(rein_df),
               "reinvent_excluded_unresolved_stereo": len(rein_all) - len(rein_df),
                   "stereo_verified_prepared": len(prep_df) - len(prep_failed)},
        "gnina": {"container": CONTAINER, "image": IMAGE, "exhaustiveness": EXHAUSTIVENESS,
                  "num_modes": NUM_MODES, "workers": WORKERS, "cpu_per_job": 1,
                  "center": CENTER, "box": BOX, "gpu": False, "cache_reuse": False,
                  "main_dock_seed_base": MAIN_DOCK_SEED, "reinvent_dock_seed_base": REINVENT_DOCK_SEED},
    }
    (run_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    if args.prepare_only:
        print(json.dumps({"run_id": run_id, "prepared_main": len(main_items),
                  "prepared_reinvent": len(rein_items), "excluded_stereo": len(excluded_df),
                  "run_dir": str(run_dir)}, indent=2))
        return 0

    inspect = subprocess.run(["docker", "inspect", CONTAINER], capture_output=True,
                             text=True, encoding="utf-8", errors="replace")
    if inspect.returncode:
        raise RuntimeError(f"Docker inspect failed: {inspect.stderr.strip()}")
    info = json.loads(inspect.stdout)[0]
    mount = next((m for m in info.get("Mounts", []) if m.get("Destination") == "/work"), None)
    if mount is None or Path(mount["Source"]).resolve() != ROOT.resolve():
        raise RuntimeError("GNINA container /work bind does not point to this project root")
    if not info.get("State", {}).get("Running", False):
        started, _ = run_logged(["docker", "start", CONTAINER], log_dir / "docker_start")
        if started.returncode:
            raise RuntimeError(f"Docker start failed: {started.stderr.strip()}")
    version, _ = run_logged(["docker", "exec", CONTAINER, "gnina", "--version"], log_dir / "gnina_version")
    if version.returncode or "1.3.3" not in version.stdout + version.stderr:
        raise RuntimeError("GNINA v1.3.3 runtime verification failed")
    receptor_container = str(Path("/work") / receptor_copy.relative_to(ROOT)).replace("\\", "/")
    visible, _ = run_logged(["docker", "exec", CONTAINER, "test", "-s", receptor_container], log_dir / "receptor_mount_check")
    if visible.returncode:
        raise RuntimeError("Copied receptor is not visible to GNINA container")
    manifest["runtime"] = {"container": CONTAINER, "image": IMAGE,
                           "version": (version.stdout + version.stderr).strip(),
                           "mount_source": mount["Source"], "mount_destination": mount["Destination"]}
    (run_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    jobs = [(item, "main") for item in main_items] + [(item, "reinvent") for item in rein_items]
    outcomes = {"main": [], "reinvent": []}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
        futures = {executor.submit(dock_one, item, group, receptor_container, run_dir, log_dir): (item, group)
                   for item, group in jobs}
        completed = 0
        for future in concurrent.futures.as_completed(futures):
            _, group = futures[future]
            outcomes[group].append(future.result())
            completed += 1
            if completed % 10 == 0 or completed == len(jobs):
                print(f"{completed}/{len(jobs)} returned; main ok={sum(x.get('status') == 'ok' for x in outcomes['main'])}; REINVENT ok={sum(x.get('status') == 'ok' for x in outcomes['reinvent'])}", flush=True)
    for group in outcomes:
        outcomes[group].sort(key=lambda row: row["index"])
        (run_dir / f"docking_execution_{group}.json").write_text(json.dumps(outcomes[group], indent=2), encoding="utf-8")

    ranked_main = rank_results(outcomes["main"], main_df, "main")
    ranked_rein = rank_results(outcomes["reinvent"], rein_df, "reinvent")
    ranked_main.to_csv(run_dir / "ranking_main_ex8.csv", index=False, encoding="utf-8-sig")
    ranked_rein.to_csv(run_dir / "ranking_reinvent_ex8.csv", index=False, encoding="utf-8-sig")
    old_main = pd.read_csv(ROOT / "experiment" / "docking_results_200.csv")
    old_rein = pd.read_csv(ROOT / "experiment" / "reinvent_top_analogs.csv")
    main_comparison = old_main[["ID", "final_rank", "final_score", "vina_affinity_kcal_mol"]].merge(
        ranked_main[["ID", "redocking_rank", "redocking_composite_score", "redocking_vina_affinity_kcal_mol", "redocking_status"]],
        on="ID", how="outer", validate="one_to_one"
    ).rename(columns={"final_rank": "old_rank", "final_score": "old_composite_score",
                      "vina_affinity_kcal_mol": "old_vina_affinity_kcal_mol"})
    main_comparison.to_csv(run_dir / "ranking_comparison_main.csv", index=False, encoding="utf-8-sig")
    rein_comparison = old_rein[["InChIKey", "candidate_ID", "final_rank", "final_score", "vina_affinity_kcal_mol"]].merge(
        ranked_rein[["InChIKey", "candidate_ID", "redocking_rank", "redocking_composite_score", "redocking_vina_affinity_kcal_mol", "redocking_status"]],
        on="InChIKey", how="outer", suffixes=("_old", "_new"), validate="one_to_one"
    ).rename(columns={"final_rank": "old_rank", "final_score": "old_composite_score",
                      "vina_affinity_kcal_mol": "old_vina_affinity_kcal_mol"})
    rein_comparison.to_csv(run_dir / "ranking_comparison_reinvent.csv", index=False, encoding="utf-8-sig")

    validation = []
    for group, records in outcomes.items():
        for row in records:
            stereo = row.get("pose_stereo", {})
            validation.append({"set": group, "candidate_ID": row.get("candidate_ID"),
                               "InChIKey": row.get("InChIKey"), "gnina_status": row.get("status"),
                               "source_inchikey": stereo.get("source_inchikey", ""),
                               "raw_pose_count": stereo.get("raw_pose_count", 0),
                               "verified_pose_count": stereo.get("verified_pose_count", 0),
                               "raw_pose_inchikeys": json.dumps(stereo.get("raw_pose_inchikeys", [])),
                               "verified_pose_inchikeys": json.dumps(stereo.get("verified_pose_inchikeys", [])),
                               "pose_stereo_status": stereo.get("status", "not_checked"),
                               "source_cip": json.dumps(stereo.get("source_cip", {}), sort_keys=True),
                               "per_mode_coordinate_checks": json.dumps(stereo.get("mode_results", [])),
                               "per_mode_sdf_readback_checks": json.dumps(stereo.get("readback_results", [])),
                               "verified_pose_sdf": stereo.get("verified_pose_sdf", "")})
    validation_df = pd.DataFrame(validation)
    validation_df.to_csv(run_dir / "pose_stereo_validation.csv", index=False, encoding="utf-8-sig")
    failures = validation_df.loc[validation_df.pose_stereo_status != "verified",
                                 ["set", "candidate_ID", "InChIKey", "pose_stereo_status"]].to_dict("records")
    report = {"run_id": run_id, "runtime": manifest["runtime"], "settings": manifest["gnina"],
              "counts": {"main_input_original": len(main_all), "main_excluded_stereo": len(main_all) - len(main_df),
                         "main_eligible": len(main_df), "main_prepared": len(main_items),
                         "main_docked_and_pose_verified": sum(x.get("status") == "ok" for x in outcomes["main"]),
                         "reinvent_input_original": len(rein_all), "reinvent_excluded_stereo": len(rein_all) - len(rein_df),
                         "reinvent_eligible": len(rein_df), "reinvent_prepared": len(rein_items),
                         "reinvent_docked_and_pose_verified": sum(x.get("status") == "ok" for x in outcomes["reinvent"])},
              "stereo_failures": failures, "run_dir": str(run_dir.relative_to(ROOT)),
              "logs_dir": str(log_dir.relative_to(ROOT))}
    (run_dir / "run_summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    write_summary(run_dir, report, ranked_main, ranked_rein, prep_df, excluded_df)
    shutil.copy2(run_dir / "verified_report_summary.md", OUT / "verified_report_summary.md")
    print(json.dumps(report, indent=2), flush=True)
    return 0 if not failures and report["counts"]["main_docked_and_pose_verified"] == len(main_df) and report["counts"]["reinvent_docked_and_pose_verified"] == len(rein_df) else 2


if __name__ == "__main__":
    sys.exit(main())