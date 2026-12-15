"""
This library defines the functions necessary to initialize, start, run, or continue the simulation.
'run_sim_loop' runs the main simulation loop and returns all the objects defining the simulation with the records.
"""


class results:
    """Stores objects defining the simulation"""
    def __init__(self, CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep, Clock):
        self.CellMind = CellMind
        self.CellBody = CellBody
        self.World = World
        self.Lineage = Lineage
        self.StepNumber = StepNumber
        self.SimulationTimeStep = SimulationTimeStep
        self.Clock = Clock


def start_simulation(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep):
    """Initialize cell positions and the state of the signaling pathway"""
    World.initialize_cell_positions(CellBody)
    CellBody.randomize_orientation()
    CellMind.update(CellBody, World, SimulationTimeStep)
    return run_sim_loop(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep)


def continue_simulation(PreviousResults, StepNumber):
    """Takes the state of a finished simulation loop to continue"""
    SimulationTimeStep = PreviousResults.SimulationTimeStep
    CellMind = PreviousResults.CellMind
    CellBody = PreviousResults.CellBody
    World = PreviousResults.World
    Lineage = PreviousResults.Lineage
    CellMind.Records.reset(int(StepNumber / CellMind.Records.SampleInterval))
    CellBody.Records.reset(int(StepNumber / CellBody.Records.SampleInterval))
    World.Records.reset(int(StepNumber / World.Records.SampleInterval))
    Lineage.Records.reset(int(StepNumber / Lineage.Records.SampleInterval))
    return run_sim_loop(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep)


def run_sim_loop(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep):
    printProgressBar(0, StepNumber)
    progress_interval = max(1, StepNumber // 100)
    Clock = 0.0

    mind_interval = CellMind.Records.SampleInterval
    body_interval = CellBody.Records.SampleInterval
    world_interval = World.Records.SampleInterval
    lineage_interval = Lineage.Records.SampleInterval
    uniform_sampling = (
        mind_interval > 0
        and mind_interval == body_interval == world_interval == lineage_interval
    )

    mind_update = CellMind.update
    body_update = CellBody.update
    world_update = World.update
    lineage_update = Lineage.update
    mind_record = CellMind.record
    body_record = CellBody.record
    world_record = World.record
    lineage_record = Lineage.record

    """Main simulation loop"""
    for Step in range(StepNumber):
        next_step = Step + 1
        if next_step % progress_interval == 0:
            printProgressBar(next_step, StepNumber)

        """Commit state to record if needed"""
        if uniform_sampling:
            if next_step % mind_interval == 0:
                Clock = Step * SimulationTimeStep
                mind_record(Clock)
                body_record(Clock)
                world_record(Clock)
                lineage_record(Clock)
        else:
            if mind_interval > 0 and next_step % mind_interval == 0:
                Clock = Step * SimulationTimeStep
                mind_record(Clock)
            if body_interval > 0 and next_step % body_interval == 0:
                Clock = Step * SimulationTimeStep
                body_record(Clock)
            if world_interval > 0 and next_step % world_interval == 0:
                Clock = Step * SimulationTimeStep
                world_record(Clock)
            if lineage_interval > 0 and next_step % lineage_interval == 0:
                Clock = Step * SimulationTimeStep
                lineage_record(Clock)

        """Update all the classes by 1 step"""
        mind_update(CellBody, World, SimulationTimeStep)
        body_update(CellMind, SimulationTimeStep)
        world_update(CellBody, SimulationTimeStep)
        lineage_update(CellBody, CellMind, World)

    if StepNumber % progress_interval != 0:
        printProgressBar(StepNumber, StepNumber)

    """Return the final state of the simulation and all the records"""
    return results(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep, Clock)


def printProgressBar(iteration, total, prefix='Progress:', suffix='Complete', decimals=0, length=50, fill='█', printEnd="\r"):
    """Print the progress of the simulation loop"""
    percent = ("{0:." + str(decimals) + "f}").format(100 * (iteration / float(total)))
    filledLength = int(length * iteration // total)
    bar = fill * filledLength + '-' * (length - filledLength)
    print('\r%s |%s| %s%% %s' % (prefix, bar, percent, suffix), end=printEnd)
    # Print New Line on Complete
    if iteration == total:
        print()
