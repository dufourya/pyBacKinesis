"""
This library defines the functions necessary to initialize, start, run, or continue the simulation.
'run_sim_loop' runs the main simulation loop and returns all the objects defining the simulation with the records.
"""

import cell_minds
import cell_bodies
import worlds
import lineages

try:
    from numba import njit
    _HAS_NUMBA = True
except ImportError:
    _HAS_NUMBA = False


def set_seed(seed):
    """Seed all simulation module RNGs (NumPy and Numba) deterministically."""
    cell_minds.set_seed(seed)
    cell_bodies.set_seed(seed)
    worlds.set_seed(seed)
    lineages.set_seed(seed)


if _HAS_NUMBA:
    @njit(cache=True)
    def _analytical_chunk_kernel(
        n_steps,
        world_kind,
        # World params
        pos, dims, collision, flow_dx,
        w_p1, w_p2, w_p3, w_p4, w_p5,
        # Mind state & params
        lig_conc, meth, meth_adapted, reset_meth, cluster_fe, cluster_act,
        cluster_total_act, che_yp, che_y, meth_rate, demeth_rate,
        inv_k_inact, inv_k_act, adapt_coeff, meth_eq, fe_offset, fe_slope,
        demeth_act_minus_one, has_noise, noise_scale, meth_min, meth_max,
        # Body state & params
        lig_consumed, lig_consumed_int, cell_pole_age, cell_size,
        motor_g, motor_state, motor_has_switched, interrupted_run,
        speed, rand_diff, quat_rot, quat_ori, orientation_xyz,
        lig_cons_rate, lig_km, lig_sec_rate, conv_lig_size,
        rot_diff, rot_fr, rot_rf, dt,
        motor_e_quarter, motor_e_diff_half, motor_chey_k, motor_switch_rate,
        speed_max, speed_min,
    ):
        for _ in range(n_steps):
            if world_kind == 0:
                worlds._exp_ligand_kernel(pos, w_p1, w_p2, w_p3, lig_conc)
            elif world_kind == 1:
                worlds._hill_ligand_kernel(pos, w_p1, w_p2, w_p3, w_p4, w_p5, lig_conc)
            elif world_kind == 2:
                worlds._linear_ligand_kernel(pos, w_p1, w_p2, lig_conc)

            cell_minds._mind_step_kernel(
                lig_conc, meth, meth_adapted, reset_meth, cluster_fe, cluster_act,
                cluster_total_act, che_yp, che_y, meth_rate, demeth_rate,
                inv_k_inact, inv_k_act, adapt_coeff, meth_eq, fe_offset, fe_slope,
                demeth_act_minus_one, dt, has_noise, noise_scale, meth_min, meth_max,
            )

            cell_bodies._body_step_kernel(
                lig_conc, che_yp, lig_consumed, lig_consumed_int, cell_pole_age, cell_size,
                motor_g, motor_state, motor_has_switched, interrupted_run, speed, pos,
                rand_diff, quat_rot, quat_ori, orientation_xyz, collision,
                lig_cons_rate, lig_km, lig_sec_rate, conv_lig_size,
                rot_diff, rot_fr, rot_rf, dt,
                motor_e_quarter, motor_e_diff_half, motor_chey_k, motor_switch_rate,
                speed_max, speed_min,
            )

            worlds._check_world_boundaries_kernel(pos, dims, collision, flow_dx)


def _get_analytical_world_spec(World, SimulationTimeStep):
    if isinstance(World, worlds.BoxExponential):
        empty = World._scaled_dir
        return 0, 0.0, World.LigandBackgroundConcentration, World._scaled_dir, World._scaled_offset, empty, empty
    if isinstance(World, worlds.ThreadmillExponential):
        return 0, float(World.FlowRate * SimulationTimeStep), World.LigandBackgroundConcentration, World._inv_length_scale, World._zero_offset, World._inv_length_scale, World._zero_offset
    if isinstance(World, worlds.BoxHillEquation):
        return 1, 0.0, World.LigandMaxConcentration, World.LigandHalfGradient, World.LigandGradientSlope, World.GradientDirection, World.GradientOffset
    if isinstance(World, worlds.BoxLinear):
        empty = World.GradientSlope
        return 2, 0.0, World.LigandBackgroundConcentration, World.GradientSlope, empty, empty, empty
    if isinstance(World, worlds.ThreadmillLinear):
        empty = World.GradientSlope
        return 2, float(World.FlowRate * SimulationTimeStep), World.LigandBackgroundConcentration, World.GradientSlope, empty, empty, empty
    return None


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

    mind_record = CellMind.record
    body_record = CellBody.record
    world_record = World.record
    lineage_record = Lineage.record

    # Fast Numba chunked path for NoEvolution + analytical obstacle-free worlds
    world_spec = _get_analytical_world_spec(World, SimulationTimeStep) if (_HAS_NUMBA and uniform_sampling and isinstance(Lineage, lineages.NoEvolution)) else None
    if world_spec is not None and isinstance(CellMind, cell_minds.CellMind) and isinstance(CellBody, cell_bodies.CellBody):
        world_kind, flow_dx, w_p1, w_p2, w_p3, w_p4, w_p5 = world_spec
        lig_conc = World._get_conc_buf(CellBody.CellNumber)
        CellMind.LigandConcentration = lig_conc
        has_noise = CellMind.MethylationNoiseSigma is not None
        noise_scale = float(SimulationTimeStep * CellMind.MethylationNoiseSigma) if has_noise else 0.0
        dt = float(SimulationTimeStep)
        step = 0
        while step < StepNumber:
            next_step = step + 1
            if next_step % progress_interval == 0:
                printProgressBar(next_step, StepNumber)
            if next_step % mind_interval == 0:
                Clock = step * SimulationTimeStep
                mind_record(Clock)
                body_record(Clock)
                world_record(Clock)
                lineage_record(Clock)

            next_rec_stop = (next_step // mind_interval + 1) * mind_interval - 1
            next_prog_stop = (next_step // progress_interval + 1) * progress_interval - 1
            batch_end = min(StepNumber, next_rec_stop, next_prog_stop)
            n_steps = batch_end - step

            _analytical_chunk_kernel(
                n_steps,
                world_kind,
                CellBody.Position, World._dims_float, CellBody.Collision, flow_dx,
                w_p1, w_p2, w_p3, w_p4, w_p5,
                lig_conc, CellMind.Methylation, CellMind.MethylationAdapted,
                CellMind.ResetReceptorMethylation, CellMind.ClusterFreeEnergy,
                CellMind.ClusterRelativeActivity, CellMind.ClusterTotalRelativeActivity,
                CellMind.CheYp, CellMind.CheY, CellMind.ReceptorMethylationRate,
                CellMind.ReceptorDemethylationRate,
                CellMind._inv_k_inact_2d, CellMind._inv_k_act_2d,
                CellMind._adapt_coeff_1d, CellMind._meth_eq_1d,
                CellMind._fe_offset_1d, CellMind._fe_slope_1d,
                CellMind._demeth_act_minus_one, has_noise, noise_scale,
                float(CellMind.ReceptorMethylationMin), float(CellMind.ReceptorMethylationMax),
                CellBody.LigandConsumed, CellBody.LigandConsumedIntegrated,
                CellBody.CellPoleAge, CellBody.CellSize,
                CellBody.MotorG, CellBody.MotorState, CellBody.MotorHasSwitched,
                CellBody.InterruptedRun, CellBody.Speed, CellBody.RandomDiffusion,
                CellBody.QuaternionRotation, CellBody.QuaternionOrientation,
                CellBody.OrientationXYZ,
                CellBody._lig_cons_rate_f64, CellBody._lig_km_f64,
                CellBody._lig_sec_rate_f64, CellBody._conv_lig_size_f64,
                CellBody._rot_diff_f64, CellBody._rot_fr_f64, CellBody._rot_rf_f64,
                dt,
                CellBody._motor_e_quarter, CellBody._motor_e_diff_half,
                float(CellBody.MotorCheYBindingConstant), float(CellBody.MotorSwitchingRate),
                float(CellBody.SpeedMaximum), float(CellBody.SpeedMinimum),
            )
            step = batch_end

        if StepNumber % progress_interval != 0:
            printProgressBar(StepNumber, StepNumber)
        return results(CellMind, CellBody, World, Lineage, StepNumber, SimulationTimeStep, Clock)

    mind_update = CellMind.update
    body_update = CellBody.update
    world_update = World.update
    lineage_update = Lineage.update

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
