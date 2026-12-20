"""Compare accepted complete fields across MPI decompositions on a small fixture."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

def make_project():
    """Construct a small synthetic test case; no external geometry files needed."""
    return {
        "format": "mvz-project",
        "version": 1,
        "length_unit": "um",
        "name": "MPI regression",
        "axes": [
            {"length": length, "max_step": step, "snap_points": [],
             "boundary": boundary, "pml_thickness": 0.5}
            for length, step, boundary in [
                (0.3, 0.1, "periodic"), (0.3, 0.1, "periodic"),
                (1.0, 0.05, "pml")
            ]
        ],
        "snap_geometry": True,
        "shapes": [{
            "name": "Synthetic dielectric", "kind": "box",
            "center": [0.0, 0.0, 0.0], "size": [0.12, 0.1, 0.2],
            "n": 1.5, "k": 0.05
        }],
        "physics": {
            "wavelength": 1.0, "background_n": 1.0, "background_k": 0.0,
            "kx_over_k0": 0.1, "ky_over_k0": 0.07, "na": 0.9,
            "polarization": "x"
        },
        "solver": {
            "method": "gmres", "operator": "matrix-free",
            "formulation": "continuity", "preconditioner": "jacobi",
            "tolerance": 1e-6, "max_iterations": 6000, "gmres_restart": 40,
            "save_fields": True
        },
        "resources": {"threads": 1, "mpi_ranks": 1, "memory_gib": 8},
        "mode_preview": {
            "nx": 24, "ny": 24, "modes": 4, "z": 0.0,
            "target_real": 1.0, "target_imag": 0.0
        }
    }


def main():
    worker, mpiexec = sys.argv[1:]
    project = make_project()
    with tempfile.TemporaryDirectory(prefix='mvz-mpi-fields-') as folder:
        root = Path(folder)
        reference = None
        for ranks in (1, 2, 3):
            project['resources']['mpi_ranks'] = ranks
            config, output = root / 'project.json', root / f'result-{ranks}.json'
            config.write_text(json.dumps(project))
            run = subprocess.run([mpiexec, '-n', str(ranks), worker, '--solve', str(config), str(output)],
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=45)
            if run.returncode:
                raise RuntimeError(run.stdout)
            actual = json.loads(output.read_text())
            assert actual['status'] == 'converged' and actual['relative_residual'] <= 1e-6
            assert len(actual['fields']) == 6
            if reference is None:
                reference = actual
            error = scale = 0.0
            for a, b in zip(actual['fields'], reference['fields']):
                assert a['coordinates_um'] == b['coordinates_um']
                assert a['shape'] == b['shape']
                for x, y in zip(a['total'], b['total']):
                    error += (x[0]-y[0])**2 + (x[1]-y[1])**2
                    scale += y[0]**2+y[1]**2
            relative = math.sqrt(error/scale)
            assert relative < 1e-5, (ranks, relative)
            print(f'{ranks} ranks: Maxwell residual {actual["relative_residual"]:.6g}; E/H difference {relative:.6g}')


if __name__ == "__main__":
    main()
