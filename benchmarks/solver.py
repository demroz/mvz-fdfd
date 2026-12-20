"""Compare solver configurations using a caller-supplied single-box project."""

import argparse
import copy
import json
from pathlib import Path
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", required=True, type=Path)
    parser.add_argument("--project", required=True, type=Path,
                        help="Small mvz-project JSON containing one box")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    root = args.output
    root.mkdir(parents=True, exist_ok=True)
    base = json.loads(args.project.read_text())
    if len(base.get("shapes", [])) != 1 or base["shapes"][0].get("kind") != "box":
        parser.error("--project must contain exactly one box")

    rows = []
    for case in ("dielectric", "metal"):
        project = copy.deepcopy(base)
        project["resources"].update(threads=1, mpi_ranks=1)
        project["solver"].update(save_fields=False, max_iterations=1500, tolerance=1e-6)
        if case == "metal":
            project["physics"]["wavelength"] = 0.193
            project["shapes"][0].update(n=0.9, k=1.5)
            for axis in project["axes"]:
                for key in ("length", "pml_thickness", "max_step"):
                    axis[key] *= 0.2
                axis["snap_points"] = [x * 0.2 for x in axis["snap_points"]]
            for key in ("size", "center"):
                project["shapes"][0][key] = [x * 0.2 for x in project["shapes"][0][key]]

        for form, storage, pc, method in (
            ("curl-curl", "assembled", "ilu", "gmres"),
            ("curl-curl", "matrix-free", "jacobi", "gmres"),
            ("continuity", "matrix-free", "jacobi", "gmres"),
            ("continuity", "matrix-free", "jacobi", "bcgs"),
            ("continuity", "matrix-free", "jacobi", "tfqmr"),
            ("continuity", "matrix-free", "ilu", "gmres"),
        ):
            name = f"{case}-{form}-{storage}-{pc}-{method}"
            project["solver"].update(formulation=form, operator=storage,
                                     preconditioner=pc, method=method)
            config = root / f"{name}.json"
            output = root / f"{name}-result.json"
            config.write_text(json.dumps(project))
            output.unlink(missing_ok=True)
            start = time.monotonic()
            try:
                with (root / f"{name}.log").open("w") as log:
                    run = subprocess.run(
                        [str(args.worker.resolve()), "--solve", str(config), str(output)],
                        stdout=log, stderr=log, timeout=45,
                    )
                if run.returncode not in (0, 3):
                    raise RuntimeError(f"worker exited {run.returncode}; see log")
                result = json.loads(output.read_text())
                row = {
                    key: result.get(key)
                    for key in ("iterations", "relative_residual", "modified_relative_residual",
                                "setup_seconds", "solve_seconds", "status")
                }
                row.update(name=name, wall_seconds=time.monotonic() - start)
                rows.append(row)
                print(row, flush=True)
            except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
                rows.append({"name": name, "status": "error", "error": str(error)})
                print(name, str(error), flush=True)

    (root / "summary.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
