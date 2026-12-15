#!/usr/bin/env python

"""
Setup and run a simulation of agent-based bacterial chemotaxis in physically and chemically defined environments.
'cell_minds' defines the structure and dynamics of the chemotaxis signaling pathway.
'cell_bodies' defines the physical parameters and behavioral response of bacterial cell agents.
'worlds' defines the phyical and chemical structure of the simulated environment.
'lineages' defines the rule for evolving the cell population based on each agent performance.
'animate' runs the simulation loop to advance time steps and display the state of the simulation in live plots.
The output of the simulation is displayed but not recorded and saved.
"""

"""External libraries"""
import sys

"""Internal libraries"""
import cell_minds
import cell_bodies
import worlds
import lineages
import animate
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
    anim_cfg = config.animation

    if anim_cfg.seed is not None:
        simulate.set_seed(anim_cfg.seed)

    """Parameters for simulation"""
    CELL_NUMBER = int(anim_cfg.cells)
    SIMULATION_TIME_STEP = float(anim_cfg.dt)

    """Parameters for data recording"""
    SampleInterval = 0
    SampleNumber = 1

    """Initialize classes to build the simulation"""
    CellMind = cell_minds.EcoliMind(CELL_NUMBER, SampleNumber, SampleInterval, config.CellMind)
    CellBody = cell_bodies.EcoliBody(CELL_NUMBER, SampleNumber, SampleInterval, config.CellBody)
    Lineage = LINEAGE_CLASSES[anim_cfg.lineage](CELL_NUMBER, SampleNumber, SampleInterval, config.Lineage)
    World = WORLD_CLASSES[anim_cfg.world](SampleNumber, SampleInterval, config.World)

    """Run live animation of the simulation"""
    FRAME_PERIOD = int(anim_cfg.frame_period)
    animate.start_animation(
        CellMind, CellBody, World, Lineage, SIMULATION_TIME_STEP, FRAME_PERIOD
    )


if __name__ == "__main__":
    main()
