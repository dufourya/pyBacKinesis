"""
Library of classes defining behavioral attributes for cell agent for simulations.
The main CellBody class must contain the following methods:
'update' defines how the cell bodies behave at each time step.
'record' defines which paramters are recorded.
Subclasses of CellBody must be define to specify the parameters of different types of cell agents.
"""

"""External libaries"""
import math
import numpy as np

try:
    from numba import njit
    _HAS_NUMBA = True
except ImportError:
    _HAS_NUMBA = False

rng = np.random.default_rng()


def set_seed(seed):
    """Reset the module RNG with a deterministic seed."""
    global rng
    rng = np.random.default_rng(seed)


if _HAS_NUMBA:
    @njit(cache=True)
    def _body_step_kernel(
        lig_conc,
        che_yp,
        lig_consumed,
        lig_consumed_int,
        cell_pole_age,
        cell_size,
        motor_g,
        motor_state,
        motor_has_switched,
        interrupted_run,
        speed,
        pos,
        rand_diff,
        quat_rot,
        quat_ori,
        orientation_xyz,
        collision,
        lig_cons_rate,
        lig_km,
        lig_sec_rate,
        conv_lig_size,
        rot_diff,
        rot_fr,
        rot_rf,
        dt,
        motor_e_quarter,
        motor_e_diff_half,
        motor_chey_k,
        motor_switch_rate,
        speed_max,
        speed_min,
    ):
        n_cells = pos.shape[0]
        n_lig = lig_cons_rate.shape[0]
        half_dt = 0.5 * dt
        neg_dt_rate = -dt * motor_switch_rate
        base_rd0 = half_dt * rot_diff[0]
        base_rd1 = half_dt * rot_diff[1]
        base_rd2 = half_dt * rot_diff[2]
        fr0 = half_dt * rot_fr[0]
        fr1 = half_dt * rot_fr[1]
        fr2 = half_dt * rot_fr[2]
        rf0 = half_dt * rot_rf[0]
        rf1 = half_dt * rot_rf[1]
        rf2 = half_dt * rot_rf[2]

        for i in range(n_cells):
            # Morphology & consumption
            size_delta = 0.0
            for l in range(n_lig):
                consumed = dt * (lig_cons_rate[l] / (1.0 + lig_km[l] / lig_conc[i, l]) - lig_sec_rate[l])
                lig_consumed[i, l] = consumed
                lig_consumed_int[i, l] += consumed
                size_delta += consumed * conv_lig_size[l]
            cell_pole_age[i, 0] += dt
            cell_pole_age[i, 1] += dt
            cell_size[i] += size_delta

            # Motor switching
            mg = motor_e_quarter - motor_e_diff_half[i] / (1.0 + motor_chey_k / che_yp[i])
            motor_g[i] = mg
            m_state = motor_state[i]
            signed_g = mg if m_state else -mg
            p_stay = math.exp(neg_dt_rate * math.exp(signed_g))
            switched = np.random.random() >= p_stay
            motor_has_switched[i] = switched
            if switched:
                m_state = not m_state
                motor_state[i] = m_state
                interrupted_run[i] = True

            # Swimming & position
            if switched:
                spd = speed_min
            elif m_state:
                spd = -speed_max
            else:
                spd = speed_max
            speed[i] = spd
            step_dist = spd * dt
            pos[i, 0] += orientation_xyz[i, 0] * step_dist
            pos[i, 1] += orientation_xyz[i, 1] * step_dist
            pos[i, 2] += orientation_xyz[i, 2] * step_dist

            # Body orientation
            rd0 = base_rd0
            rd1 = base_rd1
            rd2 = base_rd2
            if switched:
                if m_state:
                    rd0 += fr0
                    rd1 += fr1
                    rd2 += fr2
                else:
                    rd0 += rf0
                    rd1 += rf1
                    rd2 += rf2
            if collision[i]:
                rd0 += rf0
                rd1 += rf1
                rd2 += rf2
            rand_diff[i, 0] = rd0
            rand_diff[i, 1] = rd1
            rand_diff[i, 2] = rd2

            r0 = math.sqrt(1.0 - (rd0 + rd1 + rd2))
            r1 = (np.random.random() - 0.5) * math.sqrt(12.0 * rd0)
            r2 = (np.random.random() - 0.5) * math.sqrt(12.0 * rd1)
            r3 = (np.random.random() - 0.5) * math.sqrt(12.0 * rd2)
            inv_norm = 1.0 / math.sqrt(r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
            r0 *= inv_norm
            r1 *= inv_norm
            r2 *= inv_norm
            r3 *= inv_norm
            quat_rot[i, 0] = r0
            quat_rot[i, 1] = r1
            quat_rot[i, 2] = r2
            quat_rot[i, 3] = r3

            o0 = quat_ori[i, 0]
            o1 = quat_ori[i, 1]
            o2 = quat_ori[i, 2]
            o3 = quat_ori[i, 3]
            q0 = r0 * o0 - r1 * o1 - r2 * o2 - r3 * o3
            q1 = r1 * o0 + r0 * o1 + r3 * o2 - r2 * o3
            q2 = r2 * o0 - r3 * o1 + r0 * o2 + r1 * o3
            q3 = r3 * o0 + r2 * o1 - r1 * o2 + r0 * o3
            quat_ori[i, 0] = q0
            quat_ori[i, 1] = q1
            quat_ori[i, 2] = q2
            quat_ori[i, 3] = q3

            orientation_xyz[i, 0] = 1.0 - 2.0 * (q2 * q2 + q3 * q3)
            orientation_xyz[i, 1] = 2.0 * (q1 * q2 - q0 * q3)
            orientation_xyz[i, 2] = 2.0 * (q0 * q2 + q1 * q3)


class CellBody:

    def __init__(self, CellNumber, SampleNumber, SampleInterval):
        self.CellNumber = CellNumber
        self.Records = BodyRecords(CellNumber, self.LigandNumber, SampleNumber, SampleInterval) # class to record positions and cell state

        self.Position = np.ones((CellNumber, 3))
        self.RandomDiffusion = np.zeros((CellNumber, 3))
        self.QuaternionOrientation = np.zeros((CellNumber, 4)) #qr,qi,qj,qk
        self.QuaternionOrientation[:, 0] = 1
        self.QuaternionRotation = np.zeros((CellNumber, 4))
        self.Speed = np.zeros(CellNumber)
        self.OrientationXYZ = np.zeros((CellNumber, 3)) #vector describing a single step of movement
        self.OrientationXYZ[:, 0] = 1
        self.Collision = np.zeros(CellNumber, dtype=bool)

        # Cell body state
        self.MotorG = np.zeros(CellNumber)
        if not hasattr(self, 'MotorEnergyDelta'):
            self.MotorEnergyDelta = np.zeros(CellNumber)
        self.MotorState = np.zeros(CellNumber, dtype=bool) # 0 for ccw,1 for cw grow array when more Motors are implemented
        self.MotorHasSwitched = np.zeros(CellNumber, dtype=bool)
        self.InterruptedRun = np.zeros(CellNumber, dtype=bool)
        self.LigandConsumed = np.zeros((CellNumber, self.LigandNumber))
        self.LigandConsumedIntegrated = np.zeros((CellNumber, self.LigandNumber))

        # Cell Morphology
        self.CellSize = np.ones(CellNumber)
        self.CellPoleAge = np.zeros((CellNumber, 2))
        self.MotorNumber = np.ones(CellNumber)

        # Precomputed constants and scratch buffers
        self._motor_e_quarter = float(self.MotorEnergy / 4.0)
        self._motor_e_diff_half = np.ascontiguousarray((self.MotorEnergy - self.MotorEnergyDelta) / 2.0, dtype=np.float64)
        self._lig_cons_rate_f64 = np.ascontiguousarray(self.LigandConsumptionRate, dtype=np.float64)
        self._lig_km_f64 = np.ascontiguousarray(self.LigandMichaelisConstant, dtype=np.float64)
        self._lig_sec_rate_f64 = np.ascontiguousarray(self.LigandSecretionRate, dtype=np.float64)
        self._conv_lig_size_f64 = np.ascontiguousarray(self.ConversionLigandSize, dtype=np.float64)
        self._rot_diff_f64 = np.ascontiguousarray(self.RotationalDiffusion, dtype=np.float64)
        self._rot_fr_f64 = np.ascontiguousarray(self.RotationMotorSwitchFR, dtype=np.float64)
        self._rot_rf_f64 = np.ascontiguousarray(self.RotationMotorSwitchRF, dtype=np.float64)

        self._morph_buf = np.empty((CellNumber, self.LigandNumber), dtype=np.float64)
        self._size_delta = np.empty(CellNumber, dtype=np.float64)
        self._motor_buf = np.empty(CellNumber, dtype=np.float64)
        self._pos_delta = np.empty((CellNumber, 3), dtype=np.float64)

    def update(self, CellMind, SimulationTimeStep):
        if _HAS_NUMBA:
            _body_step_kernel(
                CellMind.LigandConcentration,
                CellMind.CheYp,
                self.LigandConsumed,
                self.LigandConsumedIntegrated,
                self.CellPoleAge,
                self.CellSize,
                self.MotorG,
                self.MotorState,
                self.MotorHasSwitched,
                self.InterruptedRun,
                self.Speed,
                self.Position,
                self.RandomDiffusion,
                self.QuaternionRotation,
                self.QuaternionOrientation,
                self.OrientationXYZ,
                self.Collision,
                self._lig_cons_rate_f64,
                self._lig_km_f64,
                self._lig_sec_rate_f64,
                self._conv_lig_size_f64,
                self._rot_diff_f64,
                self._rot_fr_f64,
                self._rot_rf_f64,
                float(SimulationTimeStep),
                self._motor_e_quarter,
                self._motor_e_diff_half,
                float(self.MotorCheYBindingConstant),
                float(self.MotorSwitchingRate),
                float(self.SpeedMaximum),
                float(self.SpeedMinimum),
            )
        else:
            self.update_cell_morphology(CellMind, SimulationTimeStep)
            self.update_motor_state(CellMind, SimulationTimeStep)
            self.update_swimming_state()
            self.update_position(SimulationTimeStep)
            self.update_body_orientation(SimulationTimeStep)

    def update_position(self, SimulationTimeStep):
        np.multiply(self.OrientationXYZ, self.Speed[:, None], out=self._pos_delta)
        self._pos_delta *= SimulationTimeStep
        self.Position += self._pos_delta

    def randomize_orientation(self):
        u = rng.random((self.CellNumber, 3))
        sqrt_1_u0 = np.sqrt(1 - u[:, 0])
        sqrt_u0 = np.sqrt(u[:, 0])
        two_pi_u1 = 2 * np.pi * u[:, 1]
        two_pi_u2 = 2 * np.pi * u[:, 2]
        self.QuaternionRotation[:, 0] = sqrt_1_u0 * np.sin(two_pi_u1)
        self.QuaternionRotation[:, 1] = sqrt_1_u0 * np.cos(two_pi_u1)
        self.QuaternionRotation[:, 2] = sqrt_u0 * np.sin(two_pi_u2)
        self.QuaternionRotation[:, 3] = sqrt_u0 * np.cos(two_pi_u2)
        self.update_quaternion()
        self.update_orientation()

    def update_quaternion(self):
        r = self.QuaternionRotation
        o = self.QuaternionOrientation
        r0, r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2], r[:, 3]
        o0, o1, o2, o3 = o[:, 0], o[:, 1], o[:, 2], o[:, 3]
        q0 = r0 * o0 - r1 * o1 - r2 * o2 - r3 * o3
        q1 = r1 * o0 + r0 * o1 + r3 * o2 - r2 * o3
        q2 = r2 * o0 - r3 * o1 + r0 * o2 + r1 * o3
        q3 = r3 * o0 + r2 * o1 - r1 * o2 + r0 * o3
        o[:, 0] = q0
        o[:, 1] = q1
        o[:, 2] = q2
        o[:, 3] = q3

    def update_orientation(self):
        o = self.QuaternionOrientation
        o0, o1, o2, o3 = o[:, 0], o[:, 1], o[:, 2], o[:, 3]
        xyz = self.OrientationXYZ
        xyz[:, 0] = 1 - 2 * (o2 * o2 + o3 * o3)
        xyz[:, 1] = 2 * (o1 * o2 - o0 * o3)
        xyz[:, 2] = 2 * (o0 * o2 + o1 * o3)

    def update_cell_morphology(self, CellMind, SimulationTimeStep):
        np.divide(self.LigandMichaelisConstant[None, :], CellMind.LigandConcentration, out=self._morph_buf)
        self._morph_buf += 1.0
        np.reciprocal(self._morph_buf, out=self._morph_buf)
        self._morph_buf *= self.LigandConsumptionRate[None, :]
        self._morph_buf -= self.LigandSecretionRate[None, :]
        self._morph_buf *= SimulationTimeStep
        self.LigandConsumed[:] = self._morph_buf
        self.LigandConsumedIntegrated += self.LigandConsumed
        self.CellPoleAge += SimulationTimeStep
        np.matmul(self.LigandConsumed, self.ConversionLigandSize, out=self._size_delta)
        self.CellSize += self._size_delta

    def record(self, Clock):
        it = self.Records.Iterator
        self.Records.Time[it] = Clock
        self.Records.MotorG[:, it] = self.MotorG
        self.Records.Position[:, :, it] = self.Position
        self.Records.Speed[:, it] = self.Speed
        self.Records.OrientationXYZ[:, :, it] = self.OrientationXYZ
        self.Records.InterruptedRun[:, it] = self.InterruptedRun
        self.InterruptedRun.fill(False)
        self.Records.LigandConsumed[:, :, it] = self.LigandConsumed
        self.Records.LigandConsumedIntegrated[:, :, it] = self.LigandConsumedIntegrated
        self.Records.CellSize[:, it] = self.CellSize
        self.Records.CellPoleAge[:, :, it] = self.CellPoleAge
        self.Records.Iterator = it + 1

    def update_motor_state(self, CellMind, SimulationTimeStep):
        np.divide(self.MotorCheYBindingConstant, CellMind.CheYp, out=self._motor_buf)
        self._motor_buf += 1.0
        np.reciprocal(self._motor_buf, out=self._motor_buf)
        self._motor_buf *= self._motor_e_diff_half
        np.subtract(self._motor_e_quarter, self._motor_buf, out=self.MotorG)

        signed_g = np.where(self.MotorState, self.MotorG, -self.MotorG)
        np.exp(signed_g, out=self._motor_buf)
        self._motor_buf *= -SimulationTimeStep * self.MotorSwitchingRate
        np.exp(self._motor_buf, out=self._motor_buf)

        motor_random = rng.random(self.CellNumber)
        np.greater_equal(motor_random, self._motor_buf, out=self.MotorHasSwitched)
        np.logical_xor(self.MotorState, self.MotorHasSwitched, out=self.MotorState)

    def update_swimming_state(self):
        # maybe add flagella bundle dynamics
        self.Speed[:] = np.where(self.MotorState, -self.SpeedMaximum, self.SpeedMaximum)
        if self.MotorHasSwitched.any():
            self.Speed[self.MotorHasSwitched] = self.SpeedMinimum
            np.logical_or(self.InterruptedRun, self.MotorHasSwitched, out=self.InterruptedRun)

    def update_body_orientation(self, SimulationTimeStep):
        half_dt = 0.5 * SimulationTimeStep
        self.RandomDiffusion[:] = half_dt * self.RotationalDiffusion
        if self.MotorHasSwitched.any():
            sw_fr = self.MotorHasSwitched & self.MotorState
            if sw_fr.any():
                self.RandomDiffusion[sw_fr] += half_dt * self.RotationMotorSwitchFR
            sw_rf = self.MotorHasSwitched & (~self.MotorState)
            if sw_rf.any():
                self.RandomDiffusion[sw_rf] += half_dt * self.RotationMotorSwitchRF
        if self.Collision.any():
            self.RandomDiffusion[self.Collision] += half_dt * self.RotationMotorSwitchRF

        self.QuaternionRotation[:, 1:] = (rng.random((self.CellNumber, 3)) - 0.5) * np.sqrt(self.RandomDiffusion * 12.0) # 12 is necessary to correct for the uniform distribution approximation to get variance of 1
        self.QuaternionRotation[:, 0] = np.sqrt(1.0 - self.RandomDiffusion.sum(axis=1))
        q_norm = np.sqrt(np.einsum('ij,ij->i', self.QuaternionRotation, self.QuaternionRotation))
        self.QuaternionRotation /= q_norm[:, None]
        self.update_quaternion()
        self.update_orientation()

    def override_parameters(self, Override):
        for item in vars(Override):
            assert hasattr(self, item)
            val = getattr(Override, item)
            existing = getattr(self, item)
            if isinstance(existing, np.ndarray) and not isinstance(val, np.ndarray):
                val = np.asarray(val, dtype=existing.dtype)
            setattr(self, item, val)


class BodyRecords:

    def __init__(self, CellNumber, LigandNumber, SampleNumber, SampleInterval):
        self.SampleInterval = SampleInterval
        self.Time = np.zeros(SampleNumber)
        self.MotorG = np.zeros((CellNumber, SampleNumber))
        self.Position = np.zeros((CellNumber, 3, SampleNumber))
        self.Speed = np.zeros((CellNumber, SampleNumber))
        self.OrientationXYZ = np.zeros((CellNumber, 3, SampleNumber))
        self.InterruptedRun = np.zeros((CellNumber, SampleNumber), dtype=bool)
        self.LigandConsumed = np.zeros((CellNumber, LigandNumber, SampleNumber))
        self.LigandConsumedIntegrated = np.zeros((CellNumber, LigandNumber, SampleNumber))
        self.CellSize = np.zeros((CellNumber, SampleNumber))
        self.CellPoleAge = np.zeros((CellNumber, 2, SampleNumber))
        self.MotorNumber = np.zeros((CellNumber, SampleNumber))
        self.Iterator = 0

    def reset(self, SampleNumber):
        CellNumber = self.Position.shape[0]
        LigandNumber = self.LigandConsumed.shape[1]
        self.Time = np.zeros(SampleNumber)
        self.MotorG = np.zeros((CellNumber, SampleNumber))
        self.Position = np.zeros((CellNumber, 3, SampleNumber))
        self.Speed = np.zeros((CellNumber, SampleNumber))
        self.OrientationXYZ = np.zeros((CellNumber, 3, SampleNumber))
        self.InterruptedRun = np.zeros((CellNumber, SampleNumber), dtype=bool)
        self.LigandConsumed = np.zeros((CellNumber, LigandNumber, SampleNumber))
        self.LigandConsumedIntegrated = np.zeros((CellNumber, LigandNumber, SampleNumber))
        self.CellSize = np.zeros((CellNumber, SampleNumber))
        self.CellPoleAge = np.zeros((CellNumber, 2, SampleNumber))
        self.MotorNumber = np.zeros((CellNumber, SampleNumber))
        self.Iterator = 0


class EcoliBody(CellBody):

    def __init__(self, CellNumber, SampleNumber, SampleInterval, Override=None):

        ## cell parameters
        self.Name = 'Escherichia coli'
        self.RotationalDiffusion = np.ones(3) * 0.062
        self.RotationMotorSwitchFR = np.zeros(3)
        self.RotationMotorSwitchRF = np.ones(3) * 6.2

        ## Motor
        self.SpeedMaximum = 25 #cell speed um/s
        self.SpeedMinimum = 0.25 #cell speed um/s
        self.MotorSwitchingRate = 1.3
        self.MotorEnergy = 40
        # self.MotorAdaptationRate = 1
        self.MotorCheYBindingConstant = 3.06
        self.MotorEnergyDelta = np.zeros(CellNumber)
        self.MotorAverageNumber = 3  #number of flagellar Motors
        self.MotorRelativeCost = 0.01

        # self.MotorBiasEquilibrium = 0.3
        # self.MotorGEquilibrium = np.log(1 / self.MotorBiasEquilibrium - 1) / 2

        ## Ligand consumption and secretion
        self.LigandNumber = 2
        self.LigandConsumptionRate = np.array([1, 0])
        self.LigandMichaelisConstant = np.array([1e3, 1e3])
        self.LigandSecretionRate = np.array([0, 0.1])

        # cell growth and aging
        self.CellPoleMaximumAge = 60*60*1 #seconds
        self.CellMaximunSize = 2 #um3

        self.ConversionLigandSize = np.array([2e-3, 2e-3])
        # self.MotorSynthesisRate = self.MotorAverageNumber / self.LigandConsumptionRate

        if not(Override is None):
            print('Overriding parameters in CellBody!')
            self.override_parameters(Override)

        super(EcoliBody, self).__init__(CellNumber, SampleNumber, SampleInterval)

        self.CellPoleAge = rng.random((CellNumber, 2)) * self.CellPoleMaximumAge
        self.CellSize = 1 + rng.random(CellNumber)
        # self.MotorNumber = rng.poisson(self.MotorAverageNumber,CellNumber)
