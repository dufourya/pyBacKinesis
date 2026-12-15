"""
Library of classes defining the signaling pathway of cell agent for simulations.
The main CellMind class must contain the following methods:
'update' defines how the dynamics of the signaling pathway changes at each time step.
'record' defines which paramters are recorded.
Subclasses of CellMind must be define to specify the parameters of different types of cell agents.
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
  """Reset module and Numba RNGs with a deterministic seed."""
  global rng
  rng = np.random.default_rng(seed)
  if _HAS_NUMBA:
    _numba_seed_kernel(int(seed))


if _HAS_NUMBA:
  @njit
  def _numba_seed_kernel(seed):
    np.random.seed(seed)


if _HAS_NUMBA:
  @njit(cache=True)
  def _mind_step_kernel(
    lig_conc,
    meth,
    meth_adapted,
    reset_meth,
    cluster_fe,
    cluster_act,
    cluster_total_act,
    che_yp,
    che_y,
    meth_rate,
    demeth_rate,
    inv_k_inact,
    inv_k_act,
    adapt_coeff,
    meth_eq,
    fe_offset,
    fe_slope,
    demeth_act_minus_one,
    dt,
    has_noise,
    noise_scale,
    meth_min,
    meth_max,
  ):
    n_cells = lig_conc.shape[0]
    n_rec = meth.shape[1]
    n_lig = inv_k_inact.shape[1]
    for i in range(n_cells):
      total_free_energy = 0.0
      for r in range(n_rec):
        lig = lig_conc[i, r]
        sum_log = 0.0
        for l in range(n_lig):
          sum_log += math.log((1.0 + lig * inv_k_inact[r, l]) / (1.0 + lig * inv_k_act[r, l]))
        m_ad = meth_eq[r] - adapt_coeff[r] * sum_log
        meth_adapted[i, r] = m_ad
        if reset_meth[i, r]:
          meth[i, r] = m_ad
          reset_meth[i, r] = False
        fe = fe_offset[r] + fe_slope[r] * (meth[i, r] - m_ad)
        cluster_fe[i, r] = fe
        total_free_energy += fe
        cluster_act[i, r] = 1.0 / (1.0 + math.exp(fe))

      total_act = 1.0 / (1.0 + math.exp(total_free_energy))
      cluster_total_act[i] = total_act
      che_yp[i] = che_y[i] * total_act
      demeth_factor = total_act * demeth_act_minus_one + 1.0
      for r in range(n_rec):
        act = cluster_act[i, r]
        m = meth[i, r] + dt * (meth_rate[i, r] * (1.0 - act) - act * demeth_rate[i, r] * demeth_factor)
        if has_noise:
          m += noise_scale * (np.random.random() - 0.5)
        if m < meth_min:
          m = meth_min
        elif m > meth_max:
          m = meth_max
        meth[i, r] = m


class CellMind:
  def __init__(self, CellNumber, SampleNumber, SampleInterval):
    self.CellNumber = CellNumber
    self.Records = MindRecords(CellNumber, self.ReceptorNumber, SampleNumber, SampleInterval)

    # Normalize scalar overrides to per-cell arrays so downstream evolution/plotting always work
    if np.ndim(self.CheY) == 0:
      self.CheY = np.full(CellNumber, float(self.CheY), dtype=np.float64)
    if np.ndim(self.ReceptorMethylationRate) == 0:
      self.ReceptorMethylationRate = np.full(
        (CellNumber, self.ReceptorNumber), float(self.ReceptorMethylationRate), dtype=np.float64
      )
      self.ReceptorDemethylationRate = self.ReceptorMethylationRate * (1 - self.ClusterRelativeActivityEquilibrium[None, :]) / (
        self.ClusterRelativeActivityEquilibrium[None, :] * (self.ClusterRelativeActivityEquilibrium[None, :] * (self.DemethylationActivationFactor - 1) + 1)
      )

    # initialize cell state
    self.LigandConcentration = np.zeros((CellNumber, self.ReceptorNumber))
    self.Methylation = np.zeros((CellNumber, self.ReceptorNumber))
    self.MethylationAdapted = np.zeros((CellNumber, self.ReceptorNumber))
    self.ResetReceptorMethylation = np.ones((CellNumber, self.ReceptorNumber), dtype=bool)
    self.ClusterFreeEnergy = np.zeros((CellNumber, self.ReceptorNumber))
    self.ClusterRelativeActivity = np.zeros((CellNumber, self.ReceptorNumber))
    self.ClusterTotalRelativeActivity = np.zeros(CellNumber)
    self.CheYp = np.zeros(CellNumber)

    # Precomputed constants and scratch buffers
    self._inv_k_inact_2d = np.ascontiguousarray(1.0 / self.ReceptorInactiveBindingConst, dtype=np.float64)
    self._inv_k_act_2d = np.ascontiguousarray(1.0 / self.ReceptorActiveBindingConst, dtype=np.float64)
    self._adapt_coeff_1d = np.ascontiguousarray(
      (self.ReceptorCooperativity / self.ReceptorEnergyActive) * self.ReceptorProportions, dtype=np.float64
    )
    self._meth_eq_1d = np.ascontiguousarray(self.ReceptorMethylationEquilibrium, dtype=np.float64)
    self._fe_offset_1d = np.ascontiguousarray(
      self.ReceptorProportions * (self.ReceptorEnergyInactive + self.ReceptorEnergyActive * self.ReceptorMethylationEquilibrium),
      dtype=np.float64,
    )
    self._fe_slope_1d = np.ascontiguousarray(self.ReceptorProportions * self.ReceptorEnergyActive, dtype=np.float64)
    self._demeth_act_minus_one = float(self.DemethylationActivationFactor - 1.0)

    self._inv_K_inactive = self._inv_k_inact_2d[None, :, :]
    self._inv_K_active = self._inv_k_act_2d[None, :, :]
    self._adaptation_coeff = self._adapt_coeff_1d[None, :]
    self._methylation_eq = self._meth_eq_1d[None, :]
    self._free_energy_offset = self._fe_offset_1d[None, :]
    self._free_energy_slope = self._fe_slope_1d[None, :]
    ligand_num = self.ReceptorInactiveBindingConst.shape[1]
    self._ratio_buf = np.empty((CellNumber, self.ReceptorNumber, ligand_num), dtype=np.float64)
    self._denom_buf = np.empty((CellNumber, self.ReceptorNumber, ligand_num), dtype=np.float64)
    self._sum_log_buf = np.empty((CellNumber, self.ReceptorNumber), dtype=np.float64)
    self._meth_buf = np.empty((CellNumber, self.ReceptorNumber), dtype=np.float64)
    self._demeth_buf = np.empty((CellNumber, self.ReceptorNumber), dtype=np.float64)
    self._demeth_factor_buf = np.empty(CellNumber, dtype=np.float64)

  def update(self, CellBody, World, SimulationTimeStep):
    self.update_world_signal(CellBody, World)
    if _HAS_NUMBA:
      has_noise = self.MethylationNoiseSigma is not None
      noise_scale = float(SimulationTimeStep * self.MethylationNoiseSigma) if has_noise else 0.0
      _mind_step_kernel(
        self.LigandConcentration,
        self.Methylation,
        self.MethylationAdapted,
        self.ResetReceptorMethylation,
        self.ClusterFreeEnergy,
        self.ClusterRelativeActivity,
        self.ClusterTotalRelativeActivity,
        self.CheYp,
        self.CheY,
        self.ReceptorMethylationRate,
        self.ReceptorDemethylationRate,
        self._inv_k_inact_2d,
        self._inv_k_act_2d,
        self._adapt_coeff_1d,
        self._meth_eq_1d,
        self._fe_offset_1d,
        self._fe_slope_1d,
        self._demeth_act_minus_one,
        float(SimulationTimeStep),
        has_noise,
        noise_scale,
        float(self.ReceptorMethylationMin),
        float(self.ReceptorMethylationMax),
      )
    else:
      self.update_signaling_activity()
      self.update_receptor_methylation(SimulationTimeStep)

  def record(self, Clock):
    it = self.Records.Iterator
    self.Records.Time[it] = Clock
    self.Records.LigandConcentration[:, :, it] = self.LigandConcentration
    self.Records.MethylationState[:, :, it] = self.Methylation
    self.Records.MethylationAdapted[:, :, it] = self.MethylationAdapted
    self.Records.ClusterRelativeActivity[:, :, it] = self.ClusterRelativeActivity
    self.Records.ClusterTotalRelativeActivity[:, it] = self.ClusterTotalRelativeActivity
    self.Records.ReceptorMethylationRate[:, :, it] = self.ReceptorMethylationRate
    self.Records.CheY[:, it] = self.CheY
    self.Records.Iterator = it + 1

  def update_world_signal(self, CellBody, World):
    self.LigandConcentration = World.get_ligand_concentration(CellBody)

  def update_signaling_activity(self):
    lig = self.LigandConcentration[:, :, None]
    np.multiply(lig, self._inv_k_inact_2d[None, :, :], out=self._ratio_buf)
    self._ratio_buf += 1.0
    np.multiply(lig, self._inv_k_act_2d[None, :, :], out=self._denom_buf)
    self._denom_buf += 1.0
    self._ratio_buf /= self._denom_buf
    np.log(self._ratio_buf, out=self._ratio_buf)
    np.sum(self._ratio_buf, axis=2, out=self._sum_log_buf)
    np.multiply(self._sum_log_buf, self._adapt_coeff_1d[None, :], out=self.MethylationAdapted)
    np.subtract(self._meth_eq_1d[None, :], self.MethylationAdapted, out=self.MethylationAdapted)

    # reset methylation state if required
    if self.ResetReceptorMethylation.any():
      self.Methylation[self.ResetReceptorMethylation] = self.MethylationAdapted[self.ResetReceptorMethylation]
      self.ResetReceptorMethylation.fill(False)

    np.subtract(self.Methylation, self.MethylationAdapted, out=self.ClusterFreeEnergy)
    self.ClusterFreeEnergy *= self._fe_slope_1d[None, :]
    self.ClusterFreeEnergy += self._fe_offset_1d[None, :]

    np.exp(self.ClusterFreeEnergy, out=self.ClusterRelativeActivity)
    self.ClusterRelativeActivity += 1.0
    np.reciprocal(self.ClusterRelativeActivity, out=self.ClusterRelativeActivity)

    np.sum(self.ClusterFreeEnergy, axis=1, out=self.ClusterTotalRelativeActivity)
    np.exp(self.ClusterTotalRelativeActivity, out=self.ClusterTotalRelativeActivity)
    self.ClusterTotalRelativeActivity += 1.0
    np.reciprocal(self.ClusterTotalRelativeActivity, out=self.ClusterTotalRelativeActivity)

    np.multiply(self.CheY, self.ClusterTotalRelativeActivity, out=self.CheYp)

  def update_receptor_methylation(self, SimulationTimeStep):
    # update receptor Methylation adaptation
    np.subtract(1.0, self.ClusterRelativeActivity, out=self._meth_buf)
    self._meth_buf *= self.ReceptorMethylationRate

    np.multiply(self.ClusterTotalRelativeActivity, self._demeth_act_minus_one, out=self._demeth_factor_buf)
    self._demeth_factor_buf += 1.0
    np.multiply(self.ClusterRelativeActivity, self.ReceptorDemethylationRate, out=self._demeth_buf)
    self._demeth_buf *= self._demeth_factor_buf[:, None]

    self._meth_buf -= self._demeth_buf
    self._meth_buf *= SimulationTimeStep
    self.Methylation += self._meth_buf

    # add Methylation noise
    if self.MethylationNoiseSigma is not None:
      self._meth_buf[:] = rng.random((self.CellNumber, self.ReceptorNumber))
      self._meth_buf -= 0.5
      self._meth_buf *= SimulationTimeStep * self.MethylationNoiseSigma
      self.Methylation += self._meth_buf

    np.clip(self.Methylation, self.ReceptorMethylationMin, self.ReceptorMethylationMax, out=self.Methylation)

  def override_parameters(self, Override):
    for item in vars(Override):
      assert hasattr(self, item)
      val = getattr(Override, item)
      existing = getattr(self, item)
      if isinstance(existing, np.ndarray) and not isinstance(val, np.ndarray):
        val = np.asarray(val, dtype=existing.dtype)
      setattr(self, item, val)


class MindRecords:

  def __init__(self, CellNumber, ReceptorNumber, SampleNumber, SampleInterval):
    self.SampleInterval = SampleInterval
    self.Time = np.zeros(SampleNumber)
    self.LigandConcentration = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.MethylationState = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.MethylationAdapted = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.ClusterRelativeActivity = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.ClusterTotalRelativeActivity = np.zeros((CellNumber, SampleNumber))
    self.ReceptorMethylationRate = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.CheY = np.zeros((CellNumber, SampleNumber))
    self.Iterator = 0

  def reset(self, SampleNumber):
    CellNumber = self.LigandConcentration.shape[0]
    ReceptorNumber = self.LigandConcentration.shape[1]
    self.Time = np.zeros(SampleNumber)
    self.LigandConcentration = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.MethylationState = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.MethylationAdapted = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.ClusterRelativeActivity = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.ClusterTotalRelativeActivity = np.zeros((CellNumber, SampleNumber))
    self.ReceptorMethylationRate = np.zeros((CellNumber, ReceptorNumber, SampleNumber))
    self.CheY = np.zeros((CellNumber, SampleNumber))
    self.Iterator = 0


class EcoliMind(CellMind):
  def __init__(self, CellNumber, SampleNumber, SampleInterval, Override=None):

    self.Name = 'Escherichia coli'

    # Biochemical constants
    self.ReceptorNumber = 2
    self.ReceptorProportions = np.array([1, 1])
    self.ReceptorProportions = self.ReceptorProportions / np.sum(self.ReceptorProportions)
    self.ReceptorEnergyInactive = np.ones(self.ReceptorNumber) * 6 #kbT
    self.ReceptorEnergyActive   = np.ones(self.ReceptorNumber) * -1 #kbT
    self.ReceptorInactiveBindingConst = np.array([[1e1, 1e3], [1e3, 1e1]]) #uM
    self.ReceptorActiveBindingConst   = np.array([[1e4, 1e6], [1e6, 1e4]]) #uM
    self.ClusterRelativeActivityEquilibrium = np.array([0.37, 0.37])

    self.ReceptorCooperativity = 6
    self.ReceptorMethylationMin = 0   #minimum value allowed in Methylation
    self.ReceptorMethylationMax = 48  #maximum value allowed in Methylation
    self.ReceptorMethylationRate = np.power(10, -2 + 2 * rng.random((CellNumber, self.ReceptorNumber)))
    # self.ReceptorMethylationRate = 0.1

    self.DemethylationActivationFactor = 70
    self.MethylationNoiseSigma = None

    self.CheY = rng.random(CellNumber) + 5.5 #uM

    if not(Override is None):
      print('Overriding parameters in CellMind!')
      self.override_parameters(Override)

    # calculated demethylation rate to set receptor resting activity
    self.ReceptorMethylationEquilibrium = (np.log(1 / self.ClusterRelativeActivityEquilibrium - 1) - self.ReceptorEnergyInactive) / self.ReceptorEnergyActive
    self.ReceptorDemethylationRate = self.ReceptorMethylationRate * (1 - self.ClusterRelativeActivityEquilibrium[None,:]) / \
      (self.ClusterRelativeActivityEquilibrium[None,:] * (self.ClusterRelativeActivityEquilibrium[None,:] * (self.DemethylationActivationFactor - 1) + 1))

    # intialize cells
    super(EcoliMind, self).__init__(CellNumber, SampleNumber, SampleInterval)
