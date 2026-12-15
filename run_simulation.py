#!/usr/bin/env python

"""
Setup and run a simulation of agent-based bacterial chemotaxis in physically and chemically defined environments.
'cell_minds' defines the structure and dynamics of the chemotaxis signaling pathway.
'cell_bodies' defines the physical parameters and behavioral response of bacterial cell agents.
'worlds' defines the phyical and chemical structure of the simulated environment.
'lineages' defines the rule for evolving the cell population based on each agent performance.
'simulate' runs the simulation loop to advance time steps and record the state of the simulation.
The output of the simulation, which contains records of many parameters, is saved in a data structure for further analysis.
"""

"""External libraries"""
import sys
import time
import pickle

"""Internal libraries"""
import cell_minds
import cell_bodies
import worlds
import lineages
import simulate
import parse_override_parameters

WORLD_CLASSES = {
    "OpenCapillary": worlds.OpenCapillary,
    "StepLigand": worlds.StepLigand,
    "BoxExponential": worlds.BoxExponential,
    "ThreadmillLinear": worlds.ThreadmillLinear,
    "ThreadmillExponential": worlds.ThreadmillExponential,
    "BoxLinear": worlds.BoxLinear,
    "BoxHillEquation": worlds.BoxHillEquation,
    "Maze_and_Diffusion": worlds.Maze_and_Diffusion,
    "Maze_and_Exponential": worlds.Maze_and_Exponential,
}

LINEAGE_CLASSES = {
    "NoEvolution": lineages.NoEvolution,
    "SimpleEvolution": lineages.SimpleEvolution,
}


def main(config_files=None):
    if config_files is None:
        config_files = sys.argv[1:]

    config = parse_override_parameters.load_config(config_files)
    sim_cfg = config.simulation

    if sim_cfg.seed is not None:
        simulate.set_seed(sim_cfg.seed)

    """Parameters for simulation"""
    CELL_NUMBER = int(sim_cfg.cells)
    TOTAL_SIMULATION_TIME = float(sim_cfg.time)
    SIMULATION_TIME_STEP = float(sim_cfg.dt)
    COLLECTION_TIME_STEP = float(sim_cfg.sample_dt)
    PICKLE_FILE_NAME = sim_cfg.output

    """Parameters for data recording"""
    SampleInterval = int(COLLECTION_TIME_STEP / SIMULATION_TIME_STEP)
    SampleNumber = int(TOTAL_SIMULATION_TIME / COLLECTION_TIME_STEP)
    StepNumber = int(TOTAL_SIMULATION_TIME / SIMULATION_TIME_STEP)

    """Initialize classes to build the simulation"""
    CellMind = cell_minds.EcoliMind(CELL_NUMBER, SampleNumber, SampleInterval, config.CellMind)
    CellBody = cell_bodies.EcoliBody(CELL_NUMBER, SampleNumber, SampleInterval, config.CellBody)
    Lineage = LINEAGE_CLASSES[sim_cfg.lineage](CELL_NUMBER, SampleNumber, SampleInterval, config.Lineage)
    World = WORLD_CLASSES[sim_cfg.world](SampleNumber, SampleInterval, config.World)

    """Run the simulation and save records"""
    t0 = time.time()
    Results_0 = simulate.start_simulation(CellMind, CellBody, World, Lineage, StepNumber, SIMULATION_TIME_STEP)
    t1 = str(int(time.time() - t0))
    print(t1 + " seconds")
    with open(PICKLE_FILE_NAME, "wb") as f:
        pickle.dump(Results_0, f, protocol=pickle.HIGHEST_PROTOCOL)


if __name__ == "__main__":
    main()
