# pyBacKinesis

pyBacKinesis is an agent-based Python model of bacterial chemotaxis and kinesis in physical and chemical environments. It combines an *E. coli*-style receptor-signaling model, motor and swimming behavior, ligand consumption and secretion, environment dynamics, and optional population evolution.

The repository also provides TOML-configured batch and live-visualization entry points, Numba-accelerated kernels, parameter overrides, post-processing, an example SLURM job, and an automated test suite.


## Model

The simulation advances the following components at every time step:

- `cell_minds.py`: receptor methylation and adaptation, CheY/CheYp activity, and sampled signaling state.
- `cell_bodies.py`: swimming, motor switching, rotational diffusion, ligand consumption/secretion, cell size, and pole age.
- `worlds.py`: spatial/chemical fields, bulk flow, boundary reflections, obstacles, and reaction-diffusion dynamics.
- `lineages.py`: population evolution or no-evolution behavior.
- `simulate.py`: the main simulation loop, Numba chunked execution for analytical worlds, periodic recording, continuation support, deterministic seeding, and progress output.

The resulting objects are collected in a `simulate.results` instance and saved with `pickle`.

## Requirements

Requires Python 3.11+ (for standard-library `tomllib`).

Core batch-simulation dependencies:

- NumPy
- SciPy
- Numba (optional; accelerates per-step cell updates and 3D reaction-diffusion, with automatic NumPy/SciPy fallback)

Post-processing and live visualization dependencies:

- Matplotlib
- PyQt5
- PyQt5-sip
- pyqtgraph

Install all declared requirements with:

```bash
python -m pip install -r requirements.txt
```

Use Python from a virtual environment when possible.

## Quick start

Run a batch simulation using the settings in `config.toml`:

```bash
python run_simulation.py
```

The default `[simulation]` configuration in `config.toml` creates 10 cells and runs for 500 simulation-time units at a 0.01 step, sampling every 1 time unit using `ThreadmillExponential`, `NoEvolution`, and the default `EcoliMind`/`EcoliBody` classes. The result is written to:

```text
OutputData.p
```

Run the live PyQtGraph visualization using `[animation]` in `config.toml`:

```bash
python run_animation.py
```

The default `[animation]` configuration creates 1,000 cells and uses `ThreadmillExponential` with `SimpleEvolution`, advancing `frame_period` steps (default `10`) per frame. Closing the application stops the simulation.

## Configuration and parameter overrides

All run settings and optional model overrides live in `config.toml`:

- `[simulation]`: `cells`, `time`, `dt`, `sample_dt`, `world`, `lineage`, `output`, and optional `seed`.
- `[animation]`: `cells`, `dt`, `frame_period`, `world`, `lineage`, and optional `seed`.
- `[CellMind]`, `[CellBody]`, `[World]`, `[Lineage]`: optional overrides applied to the active model classes.

You can also pass a custom `.toml` file and/or one or more `.json` override files on the command line:

```bash
python run_simulation.py custom.toml
python run_simulation.py CellMind.json CellBody.json
python run_animation.py CellMind.json
```

When no `.toml` argument is provided, `config.toml` is loaded first and any `.json` files are merged on top.

`CellMind.json` overrides `EcoliMind` attributes:

```json
{
  "CellMind": {
    "CheY": 5,
    "MethylationNoiseSigma": 0.1
  }
}
```

`CellBody.json` overrides `EcoliBody` attributes:

```json
{
  "CellBody": {
    "MotorEnergy": 40,
    "CellMaximunSize": 2.5
  }
}
```

Configuration loading and merging are handled by `parse_override_parameters.py`. Unknown attributes are rejected by the target class.

## Available environments

Set `world` in `config.toml` (under `[simulation]` or `[animation]`) to one of:

| World class | Environment |
| --- | --- |
| `BoxExponential` | Closed box with exponential ligand gradients |
| `BoxHillEquation` | Closed box with sigmoidal ligand gradients |
| `BoxLinear` | Closed box with linear ligand gradients |
| `ThreadmillLinear` | Closed box with linear gradients and bulk flow |
| `ThreadmillExponential` | Closed box with exponential gradients and bulk flow |
| `StepLigand` | Spatially uniform ligand with programmed concentration changes |
| `Maze_and_Diffusion` | Reaction-diffusion ligand fields with obstacle geometry |
| `OpenCapillary` | Reaction-diffusion environment with a ligand source |
| `Maze_and_Exponential` | Exponential gradients with obstacle geometry |

World subclasses define dimensions, scaling, ligand fields, boundary behavior, cell seeding, and compact recording (1D/0D worlds store non-redundant profiles and expose `LigandConcentration` as a broadcast view; reaction-diffusion worlds record `float32` snapshots).

## Population behavior

Set `lineage` in `config.toml` to one of the classes in `lineages.py`:

- `NoEvolution`: keeps the original population unchanged.
- `SimpleEvolution`: replaces cells that die or reach the configured maximum size (`CellMaximunSize`). It transfers position, orientation, and receptor methylation, updates pole age and cell size, and mutates `CheY` and receptor methylation/demethylation rates. It accepts `[Lineage]` overrides such as `SdCheY` and `SdReceptorMethylationRate`.

## Recorded data

Batch runs store a `simulate.results` object containing:

- the final `CellMind`, `CellBody`, `World`, and `Lineage` objects;
- total step count and simulation time step;
- the final clock value.

The child record objects contain periodic arrays for time, receptor signaling, methylation, motor state, position, ligand concentrations, cell size, pole age, and lineage state where applicable.

Use `simulate.continue_simulation()` from Python to continue a previous result. `analysis.concatenate_results()` joins compatible recordings from multiple runs.

## Post-processing

Run post-processing on the saved output (`Results_0.p` if present, otherwise `OutputData.p`):

```bash
python plot.py
```

`plot.py` prints `analysis.calculate_mean_drift_velocity(Results)` and calls `analysis.plot_results(Results)`.

`analysis.plot_results()` creates PNG files for:

- ligand concentrations (`plot_LigandConcentration.png`);
- adapted and current methylation (`plot_MethylationAdapted.png`, `plot_MethylationState.png`);
- cluster relative and total activity (`plot_ClusterRelativeActivity.png`, `plot_ClusterTotalActivity.png`);
- motor free energy (`plot_MotorG.png`);
- cell trajectories and final positions (`plot_CellTrajectory.png`, `plot_FinalCellPosition.png`);
- world ligand fields (`plot_WorldLigandConcentration.png`);
- world obstacles (`plot_WorldObstacles.png`);
- CheY distributions (`plot_Distribution_CheY.png`);
- receptor methylation-rate distributions (`plot_Distribution_ReceptorMethylationRate.png`);
- CheY versus receptor methylation-rate scatter plots (`plot_Scatter_CheY_ReceptorMethylationRate.png`).

`analysis.concatenate_results()` combines compatible multi-run record arrays, and `analysis.calculate_mean_drift_velocity()` computes mean drift velocity over the recorded time span.

## Testing

Run the unit and integration test suite:

```bash
python -m unittest discover -s tests -v
```

## HPC / cluster usage

`hpc_job.sb` is an example SLURM batch script requesting one task, 4 CPUs, 2 GB per CPU, and a four-hour limit. From the directory containing the repository, submit it with:

```bash
sbatch hpc_job.sb
```

The script runs:

```bash
python run_simulation.py CellMind.json CellBody.json
```

Adjust `--time`, `--cpus-per-task`, `--mem-per-cpu`, the Python executable, and configuration file names for your cluster.

## Live visualization

`run_animation.py` creates an eight-panel PyQtGraph window showing:

- the first and second ligand fields (`Gradient 1`, `Gradient 2`);
- cell positions and obstacles (`Cells`);
- CheY versus methylation rate;
- receptor methylation-rate 1 versus 2;
- X position versus receptor methylation;
- CheY versus CheYp;
- pole age versus cell size.

`frame_period` is set in `config.toml` (`[animation]`); each timer tick advances `frame_period` simulation steps and updates the plots with mouse pan/zoom locked.

## Repository layout

| File | Purpose |
| --- | --- |
| `config.toml` | Default simulation, animation, and parameter override configuration |
| `run_simulation.py` | Loads TOML/JSON config, runs a batch simulation, and writes the output pickle |
| `run_animation.py` | Loads TOML/JSON config and opens the live PyQtGraph simulation |
| `simulate.py` | Simulation loop, Numba chunked runner, continuation, seeding, progress bar, and result container |
| `cell_minds.py` | Cell signaling and receptor methylation model |
| `cell_bodies.py` | Cell motor, swimming, morphology, and recording model |
| `worlds.py` | Physical, chemical, flow, boundary, and obstacle environments |
| `lineages.py` | Evolution and no-evolution population rules |
| `animate.py` | Live PyQtGraph window and plot updates |
| `analysis.py` | Batch plotting, result concatenation, and drift analysis |
| `plot.py` | Loads `Results_0.p` or `OutputData.p` and runs drift/plot analysis |
| `parse_override_parameters.py` | TOML/JSON configuration parser and attribute container |
| `CellMind.json` | Example CheY and methylation-noise overrides |
| `CellBody.json` | Example motor-energy and cell-size overrides |
| `requirements.txt` | Python dependencies |
| `hpc_job.sb` | Example SLURM batch submission script |
| `run.sh` | Portable wrapper script that runs `run_simulation.py` and `plot.py` |
| `tests/test_pybackinesis.py` | Automated unit and integration tests |
| `LICENSE` | GNU General Public License v3 |
| `__init__.py` | Marks the repository directory as a Python package |


## License

GNU General Public License v3.0. See [LICENSE](LICENSE).
