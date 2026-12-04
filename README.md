# pyBacKinesis

pyBacKinesis is an agent-based Python model of bacterial chemotaxis and kinesis in physical and chemical environments. It combines an *E. coli*-style receptor-signaling model, motor and swimming behavior, ligand consumption and secretion, environment dynamics, and optional population evolution.

The repository also provides batch and live-visualization entry points, parameter overrides, post-processing, and an example SLURM job.


## Model

The simulation advances the following components at every time step:

- `cell_minds.py`: receptor methylation and adaptation, CheY/CheYp activity, and sampled signaling state.
- `cell_bodies.py`: swimming, motor switching, rotational diffusion, ligand consumption/secretion, cell size, and pole age.
- `worlds.py`: spatial/chemical fields, bulk flow, boundary reflections, obstacles, and reaction-diffusion dynamics.
- `lineages.py`: population evolution or no-evolution behavior.
- `simulate.py`: the main simulation loop, periodic recording, continuation support, and progress output.

The resulting objects are collected in a `simulate.results` instance and saved with `pickle`.

## Requirements

Core batch-simulation dependencies:

- NumPy
- SciPy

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

Run a batch simulation:

```bash
python run_simulation.py
```

The default batch setup creates 10 cells and runs for 500 simulation-time units at a 0.01 step, with a sample every 1 time unit. It currently uses `ThreadmillExponential`, `NoEvolution`, and the default `EcoliMind`/`EcoliBody` classes. The result is written to:

```text
OutputData.p
```

Run the live PyQtGraph visualization:

```bash
python run_animation.py
```

The live setup creates 1,000 cells and uses `BoxHillEquation` with no evolution. Closing the application stops the simulation.

## Parameter overrides

`run_simulation.py` and `run_animation.py` accept one or more JSON configuration files:

```bash
python run_simulation.py CellMind.json CellBody.json
python run_animation.py CellMind.json
```

Each file is merged into one parameter namespace. Supported top-level sections are `CellMind`, `CellBody`, `World`, and `Lineage`.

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

Overrides are applied by `parse_override_parameters.py`. Unknown attributes are rejected by the target class. The parser also initializes missing top-level sections to `None`.

## Available environments

The active world class is selected by uncommenting one constructor in `run_simulation.py` or `run_animation.py`.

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

World subclasses define dimensions, scaling, ligand fields, boundary behavior, cell seeding, and recording.

## Population behavior

The lineage classes are in `lineages.py`:

- `NoEvolution`: keeps the original population unchanged.
- `SimpleEvolution`: replaces cells that die or reach the configured maximum size. It transfers position and selected traits and mutates `CheY` and receptor methylation rates.

To use `SimpleEvolution`, replace the `NoEvolution` constructor in an entry script with `lineages.SimpleEvolution(...)`. It accepts lineage overrides such as `SdCheY` and `SdReceptorMethylationRate`.

## Recorded data

Batch runs store a `simulate.results` object containing:

- the final `CellMind`, `CellBody`, `World`, and `Lineage` objects;
- total step count and simulation time step;
- the final clock value.

The child record objects contain periodic arrays for time, receptor signaling, methylation, motor state, position, ligand concentrations, cell size, pole age, and lineage state where applicable.

Use `simulate.continue_simulation()` from Python to continue a previous result. `analysis.concatenate_results()` can join compatible recordings from multiple runs.

## Post-processing

To analyze the batch output, update `plot.py` to load the saved file name, or rename/copy `OutputData.p` to `Results_0.p`, then run:

```bash
python plot.py
```

`plot.py` currently loads `Results_0.p`, prints `analysis.calculate_mean_drift_velocity(Results)`, and calls `analysis.plot_results(Results)`.

`analysis.plot_results()` creates PNG files for:

- ligand concentrations;
- adapted and current methylation;
- cluster relative and total activity;
- motor free energy;
- cell trajectories and final positions;
- world ligand fields;
- world obstacles;
- CheY distributions;
- receptor methylation-rate distributions;
- CheY versus receptor methylation-rate scatter plots.

`analysis.concatenate_results()` combines compatible multi-run record arrays, and `analysis.calculate_mean_drift_velocity()` is reserved for drift-velocity analysis.

## HPC / cluster usage

`hpc_job.sb` is an example SLURM batch script with one task, one CPU, 16 GB per CPU, and a four-hour limit. From the directory containing the repository, submit it with:

```bash
sbatch hpc_job.sb
```

The script runs:

```bash
python run_simulation.py CellMind.json CellBody.json
```

Adjust `--time`, `--mem-per-cpu`, the Python executable, and configuration file names for your cluster.

## Live visualization

`run_animation.py` creates a six-panel PyQtGraph window showing:

- the first and second ligand fields;
- cell positions and obstacles;
- CheY versus methylation rate;
- receptor methylation-rate distributions;
- position versus receptor methylation;
- CheY versus CheYp;
- pole age versus cell size.

The frame period is configurable in `run_animation.py`; the default advances the model every timer tick and redraws every 10 frames.

## Repository layout

| File | Purpose |
| --- | --- |
| `run_simulation.py` | Configures and runs a batch simulation and writes `OutputData.p` |
| `run_animation.py` | Configures and opens the live PyQtGraph simulation |
| `simulate.py` | Simulation loop, continuation, progress display, and result container |
| `cell_minds.py` | Cell signaling and receptor methylation model |
| `cell_bodies.py` | Cell motor, swimming, morphology, and recording model |
| `worlds.py` | Physical, chemical, flow, boundary, and obstacle environments |
| `lineages.py` | Evolution and no-evolution population rules |
| `animate.py` | Live PyQtGraph window and plot updates |
| `analysis.py` | Batch plotting, result concatenation, and drift analysis |
| `plot.py` | Example script that loads and plots a saved result |
| `parse_override_parameters.py` | JSON parameter-file parser and attribute container |
| `CellMind.json` | Example CheY and methylation-noise overrides |
| `CellBody.json` | Example motor-energy and cell-size overrides |
| `requirements.txt` | Python dependencies |
| `hpc_job.sb` | Example SLURM batch submission script |
| `run.sh` | Legacy local macOS/absolute-path command example |
| `LICENSE` | GNU General Public License v3 |
| `__init__.py` | Marks the repository directory as a Python package |

`run.sh` contains machine-specific absolute paths and references `run.py`, which is not part of this repository. It is a legacy example rather than a portable entry point.


## License

GNU General Public License v3.0. See [LICENSE](LICENSE).