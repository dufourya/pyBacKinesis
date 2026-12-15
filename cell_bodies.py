"""
Library of classes defining behavioral attributes for cell agent for simulations.
The main CellBody class must contain the following methods:
'update' defines how the cell bodies behave at each time step.
'record' defines which paramters are recorded.
Subclasses of CellBody must be define to specify the parameters of different types of cell agents.
"""

"""External libaries"""
import numpy as np

rng = np.random.default_rng()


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

        # Precomputed constants and scratch buffers to avoid per-step allocations
        self._motor_e_quarter = self.MotorEnergy / 4.0
        self._motor_e_diff_half = (self.MotorEnergy - self.MotorEnergyDelta) / 2.0
        self._morph_buf = np.empty((CellNumber, self.LigandNumber), dtype=np.float64)
        self._size_delta = np.empty(CellNumber, dtype=np.float64)
        self._motor_buf = np.empty(CellNumber, dtype=np.float64)
        self._pos_delta = np.empty((CellNumber, 3), dtype=np.float64)

    def update(self, CellMind, SimulationTimeStep):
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
            setattr(self, item, getattr(Override, item))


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
